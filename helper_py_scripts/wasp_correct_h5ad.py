#!/usr/bin/env python3
"""WASP counts of a processed h5ad: its raw counts minus the UMIs that WASP
removed (rule wasp_correct_h5ad; 'modules: wasp: h5ad').

For each row of the input table (lib/wasp_h5ad.py: h5ad, before_bam,
after_bam[, name, aligner, obs:<column>]) of this h5ad:

1. The reads WASP removed: the before bam and the after bam are read side
   by side, by position (both coordinate-sorted). A read of the after bam
   that isn't in the before bam stops the job: the before bam isn't the one
   WASP read (e.g. another split of the donor). So does a cell of the row
   with reads in the before bam (MIN_UNSEEN_READS or more) and none in the
   after bam: WASP didn't read it.
2. The UMIs that lost all their reads: a removed read's UMI (cell barcode,
   UMI, gene) is gone only if no read of it is left in the after bam (a
   second pass over the after bam). Reads that count are those the aligner
   counts: MAPQ 255, primary, a cell of the row, a UMI and one gene; with
   cellranger / cellranger-arc also the xf tag (bit 1, confidently mapped to
   a feature, not bit 2), and only UMIs it counted (a read with bit 8).
   The gene (--gene_source): the bam's tag ('tag': --gene_tag, GX), or the
   one gene of the GTF whose span (first to last exon) the read overlaps on
   its strand ('gtf': --gtf, --gtf_strand), as STARsolo counts GeneFull.
   STARsolo's GX is of Gene (exons), so the UMIs of intronic reads of
   GeneFull counts are only subtracted with 'gtf'. Both bams get their genes
   the same way.
3. Those UMIs are subtracted from the raw counts ('--counts_layer': a layer,
   raw or X) of the h5ad's cells (floored at 0). The original counts stay
   as they are.

Output: the h5ad with
  layers['wasp_counts']       the raw counts minus the removed UMIs (the h5ad's
                              genes; with --counts_layer raw, raw's genes that
                              are in var)
  obs['wasp_removed_umis']    UMIs subtracted from the cell
  obs['wasp_corrected']       whether a row of the table had the cell
  uns['wasp_correction']      the settings and the stats of each row
and the stats (one row per table row, --stats) and the removed UMIs (cell,
gene, UMIs; every gene of the counts, --removed).

Check (--check_cells per row, at random): the UMIs of those cells counted
from the before bam, against the h5ad's raw counts. A correlation under
--min_check_r stops the job (e.g. counts that aren't raw, other genes,
GX of Gene for GeneFull counts: --gene_source gtf); the ratio of the totals
is reported.

  python3 helper_py_scripts/wasp_correct_h5ad.py --table wasp_h5ad.tsv \\
      --h5ad P1_processed.h5ad --aligner STARsolo -o P1.wasp.h5ad \\
      --gene_source gtf --gtf genes.gtf \\
      --stats P1.wasp_h5ad_stats.tsv --removed P1.removed_umis.tsv.gz --threads 4

Needs pysam, anndata, numpy, scipy (envs/pysam.yaml).
"""

import argparse
import bisect
import csv
import gzip
import os
import random
import re
import sys
import time
from collections import Counter
from multiprocessing import Pool

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from lib.wasp_h5ad import read_table, ALIGNERS, DEFAULTS  # noqa: E402

BARCODE_RUN = re.compile(r'[ACGTN]{6,}')
GENE_VERSION = re.compile(r'\.\d+$')
# unmapped, secondary, supplementary
SKIP_FLAGS = 0x4 | 0x100 | 0x800
# A cell with at least this many reads in the before bam and none in the
# after bam stops the job (WASP wasn't run on it)
MIN_UNSEEN_READS = 10
GENE_SOURCES = ('tag', 'gtf')
GTF_STRANDS = ('forward', 'reverse', 'unstranded')
GTF_GENE_ID = re.compile(r'gene_id "([^"]+)"')


def log(message: str):
    print(f"[{time.strftime('%H:%M:%S')}] {message}", file=sys.stderr, flush=True)


def barcode_core(barcode: str):
    """The barcode's sequence: its longest run of A, C, G, T, N (so 'AAAC..-1',
    'P1_AAAC..-1' and 'AAAC..' match), or None."""
    runs = BARCODE_RUN.findall(str(barcode))
    return max(runs, key=len) if runs else None


def gene_index(ids) -> dict:
    """{gene id: column}, also without a version suffix (ENSG..5 -> ENSG..)
    when that's unique."""
    index, stripped = {}, {}
    for i, g in enumerate(ids):
        g = str(g)
        index.setdefault(g, i)
        stripped.setdefault(GENE_VERSION.sub('', g), []).append(i)
    for g, cols in stripped.items():
        if len(cols) == 1:
            index.setdefault(g, cols[0])
    return index


def read_gene_spans(path: str) -> dict:
    """{contig: (starts, ends, running max of ends, strands, gene ids)} of a
    GTF, sorted by start: each gene from its first to its last exon (0-based,
    end exclusive), as STAR builds its GeneFull loci; a GTF without exon
    lines: its gene lines."""
    spans = {'exon': {}, 'gene': {}}
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9 or p[2] not in spans:
                continue
            m = GTF_GENE_ID.search(p[8])
            if not m:
                continue
            key = (p[0], m.group(1))
            start, end = int(p[3]) - 1, int(p[4])
            got = spans[p[2]].get(key)
            if got is None:
                spans[p[2]][key] = [start, end, p[6]]
            else:
                got[0], got[1] = min(got[0], start), max(got[1], end)
    genes = spans['exon'] or spans['gene']
    if not genes:
        raise ValueError(f"{path}: no exon or gene lines with a gene_id")
    by_contig: dict = {}
    for (contig, gene), (start, end, strand) in genes.items():
        by_contig.setdefault(contig, []).append((start, end, strand, gene))
    out = {}
    for contig, rows in by_contig.items():
        rows.sort()
        emax, m = [], -1
        for r in rows:
            m = max(m, r[1])
            emax.append(m)
        out[contig] = ([r[0] for r in rows], [r[1] for r in rows], emax,
                       [r[2] for r in rows], [r[3] for r in rows])
    return out


class GeneSpans:
    """The one gene whose span a read overlaps (any base from its first to
    its last aligned base) on the read's strand ('forward'; 'reverse': the
    other one; 'unstranded': either), as STARsolo assigns GeneFull."""

    def __init__(self, spans: dict, strand: str, contigs):
        self.spans = spans
        self.strand = strand
        # the bam's contig names -> the GTF's ('chr1' <-> '1')
        self.contig = {}
        for c in contigs:
            for alt in (c, f"chr{c}", c[3:] if c.startswith('chr') else None,
                        'chrM' if c == 'MT' else None, 'MT' if c == 'chrM' else None):
                if alt and alt in spans:
                    self.contig[c] = alt
                    break
        if not self.contig:
            raise ValueError(f"none of the bam's contigs ({', '.join(list(contigs)[:3])}, ...) "
                             f"are in the GTF ({', '.join(list(spans)[:3])}, ...)")

    def gene(self, read):
        contig = self.contig.get(read.reference_name)
        if contig is None:
            return None
        starts, ends, emax, strands, ids = self.spans[contig]
        rs, re_ = read.reference_start, read.reference_end
        if self.strand == 'unstranded':
            want = None
        else:
            want = '-' if read.is_reverse == (self.strand == 'forward') else '+'
        found = None
        i = bisect.bisect_left(starts, re_) - 1
        while i >= 0 and emax[i] > rs:
            if ends[i] > rs and (want is None or strands[i] == want):
                if found is not None and found != ids[i]:
                    return None
                found = ids[i]
            i -= 1
        return found


class ReadKey:
    """(cell, gene, UMI, counted) of the reads that count, as the aligner
    counts them."""

    def __init__(self, aligner: str, gene_tag: str, cells: dict, genes: dict,
                 spans: GeneSpans = None):
        self.tenx = aligner in ('cellranger', 'cellranger_arc')
        self.gene_tag = gene_tag
        self.spans = spans          # genes from the GTF, or None: gene_tag
        self.cells = cells          # barcode core -> obs index
        self.genes = genes          # gene id -> column
        self.cb_cell: dict = {}     # CB tag -> obs index or None
        self.no_gene = 0            # reads of a cell with a gene not in the h5ad

    def cell(self, read):
        try:
            cb = read.get_tag('CB')
        except KeyError:
            return None
        if cb not in self.cb_cell:
            self.cb_cell[cb] = self.cells.get(barcode_core(cb))
        return self.cb_cell[cb]

    def gene_id(self, read):
        if self.spans is not None:
            return self.spans.gene(read)
        try:
            gx = read.get_tag(self.gene_tag)
        except KeyError:
            return None
        return None if not gx or gx == '-' or ';' in gx else gx

    def key(self, read, need=None, want=None):
        """need: only these cells; want: only these (cell, UMI)."""
        if read.flag & SKIP_FLAGS or read.mapping_quality != 255:
            return None
        cell = self.cell(read)
        if cell is None or (need is not None and cell not in need):
            return None
        try:
            umi = read.get_tag('UB')
        except KeyError:
            return None
        if not umi or umi == '-' or (want is not None and (cell, umi) not in want):
            return None
        counted = True
        if self.tenx:
            try:
                xf = read.get_tag('xf')
            except KeyError:
                return None
            if not xf & 1 or xf & 2:
                return None
            counted = bool(xf & 8)
        gx = self.gene_id(read)
        if gx is None:
            return None
        gene = self.genes.get(gx)
        if gene is None:
            gene = self.genes.get(GENE_VERSION.sub('', gx))
        if gene is None:
            self.no_gene += 1
            return None
        return cell, gene, umi, counted


def _groups(bam, tid_map=None, what=''):
    """(tid, start), [reads] of a coordinate-sorted bam, up to its unmapped
    reads; tid_map: this bam's tid -> the before bam's."""
    gkey, group = None, []
    for r in bam:
        tid = r.reference_id
        if tid < 0:
            break
        if tid_map is not None:
            tid = tid_map[tid]
            if tid is None:
                raise ValueError(f"{what}: reads on {r.reference_name}, which the before "
                                 "bam's header doesn't have")
        key = (tid, r.reference_start)
        if key != gkey:
            if gkey is not None and key < gkey:
                raise ValueError(f"{what}: not coordinate-sorted (or its contigs are in "
                                 "another order than the before bam's)")
            if group:
                yield gkey, group
            gkey, group = key, []
        group.append(r)
    if group:
        yield gkey, group


def removed_umis(task: dict) -> dict:
    """One row of the table: the UMIs WASP removed (and the check's counts)."""
    import pysam
    before, after = task['before_bam'], task['after_bam']
    check = task['check']
    # Zeros written as 0, not left empty (a donor WASP removed nothing of)
    stats = Counter({k: 0 for k in ('before_reads', 'reads_of_cells', 'removed_reads',
                                    'removed_counted_reads', 'after_only_reads')})
    kept_reads, gone_reads = Counter(), Counter()  # per cell of the row
    lost = {}            # (cell, gene, umi) -> counted, of the removed reads
    check_umis = set()   # (cell, gene, umi) of the check's cells, before bam
    t0 = time.time()
    with pysam.AlignmentFile(before, 'rb') as b, pysam.AlignmentFile(after, 'rb') as a:
        spans = None
        if task['spans'] is not None:
            spans = GeneSpans(task['spans'], task['gtf_strand'], b.references)
        keys = ReadKey(task['aligner'], task['gene_tag'], task['cells'], task['genes'], spans)
        ref_tid = {name: i for i, name in enumerate(b.references)}
        tid_map = [ref_tid.get(name) for name in a.references]
        gb = _groups(b, None, f"before bam {before}")
        ga = _groups(a, tid_map, f"after bam {after}")
        nb, na = next(gb, None), next(ga, None)
        while nb is not None:
            kb, reads = nb
            while na is not None and na[0] < kb:
                stats['after_only_reads'] += len(na[1])
                na = next(ga, None)
            left = Counter()
            if na is not None and na[0] == kb:
                left = Counter((r.query_name, r.flag) for r in na[1])
                na = next(ga, None)
            for r in reads:
                stats['before_reads'] += 1
                k = (r.query_name, r.flag)
                if left[k] > 0:
                    left[k] -= 1
                    cell = keys.cell(r)
                    if cell is not None:
                        stats['reads_of_cells'] += 1
                        kept_reads[cell] += 1
                    if check:
                        got = keys.key(r, need=check)
                        if got and got[3]:
                            check_umis.add(got[:3])
                    continue
                stats['removed_reads'] += 1
                cell = keys.cell(r)
                if cell is not None:
                    stats['reads_of_cells'] += 1
                    gone_reads[cell] += 1
                got = keys.key(r)
                if got is None:
                    continue
                stats['removed_counted_reads'] += 1
                umi = got[:3]
                lost[umi] = lost.get(umi, False) or got[3]
                if check and got[0] in check and got[3]:
                    check_umis.add(umi)
            stats['after_only_reads'] += sum(v for v in left.values() if v > 0)
            nb = next(gb, None)
        while na is not None:
            stats['after_only_reads'] += len(na[1])
            na = next(ga, None)
    if stats['after_only_reads']:
        raise ValueError(
            f"line {task['line']}: {stats['after_only_reads']} reads of {after} aren't in "
            f"{before}: that isn't the bam WASP read (another split of the donor, another "
            "donor or pool?). Give the bam of the WASP samples table's row")
    # WASP removes a few reads of a cell, never all of them: a cell with many
    # reads and none left wasn't in the bam WASP read
    unseen = [c for c, n in gone_reads.items() if n >= MIN_UNSEEN_READS and not kept_reads[c]]
    stats['cells_not_in_wasp'] = len(unseen)
    if unseen:
        barcode = next(b for b, c in task['cells'].items() if c == unseen[0])
        raise ValueError(
            f"line {task['line']}: {len(unseen)} cells of the row have reads in {before} "
            f"(>= {MIN_UNSEEN_READS} each) but none in {after}, e.g. {barcode}: "
            "WASP didn't read them. The before bam isn't the one WASP read (another split "
            "or demultiplexing version?), or the row's cells (obs: values) aren't the bam's")
    log(f"line {task['line']}: {stats['before_reads']:,} reads, {stats['removed_reads']:,} "
        f"removed by WASP ({stats['removed_counted_reads']:,} counted), "
        f"{time.time() - t0:.0f} s")

    # UMIs with a read left in the after bam stay
    stats['candidate_umis'] = len(lost)
    if lost:
        need = {c for c, _, _ in lost}
        want = {(c, u) for c, _, u in lost}
        kept = set()
        with pysam.AlignmentFile(after, 'rb') as a:
            for r in a:
                if r.reference_id < 0:
                    break
                got = keys.key(r, need=need, want=want)
                if got is not None and got[:3] in lost:
                    kept.add(got[:3])
        stats['surviving_umis'] = len(kept)
        gone = Counter((c, g) for (c, g, u), counted in lost.items()
                       if counted and (c, g, u) not in kept)
    else:
        stats['surviving_umis'] = 0
        gone = Counter()
    stats['removed_umis'] = sum(gone.values())
    stats['reads_gene_not_in_h5ad'] = keys.no_gene
    log(f"line {task['line']}: {stats['removed_umis']:,} UMIs removed "
        f"({stats['surviving_umis']:,} kept by reads WASP left), {time.time() - t0:.0f} s")
    return {'line': task['line'], 'stats': dict(stats), 'removed': dict(gone),
            'check': dict(Counter((c, g) for c, g, _ in check_umis))}


def counts_matrix(adata, layer: str):
    """(raw counts, their gene names, column of each var gene) of 'layer'."""
    import numpy as np
    if layer == 'raw':
        if adata.raw is None:
            sys.exit("--counts_layer raw: the h5ad has no raw")
        var = adata.raw.var
        cols = adata.raw.var_names.get_indexer(adata.var_names)
        if (cols < 0).any():
            sys.exit(f"--counts_layer raw: {(cols < 0).sum()} genes of var aren't in raw.var")
        return adata.raw.X, var, cols
    if layer == 'X':
        return adata.X, adata.var, np.arange(adata.n_vars)
    if layer not in adata.layers:
        sys.exit(f"--counts_layer {layer}: no such layer (layers: "
                 f"{', '.join(adata.layers.keys()) or 'none'}; or raw, X)")
    return adata.layers[layer], adata.var, np.arange(adata.n_vars)


def check_columns(var):
    """Columns of the check: the Gene Expression features when var has
    feature_types (cellranger-arc's h5ads also have the Peaks), else all."""
    import numpy as np
    if 'feature_types' in var.columns:
        gex = (var['feature_types'].astype(str) == 'Gene Expression').to_numpy()
        if gex.any():
            return np.flatnonzero(gex)
    return np.arange(len(var))


def gene_ids(var, column):
    if column:
        if column not in var.columns:
            sys.exit(f"--gene_id_column {column}: no such var column "
                     f"({', '.join(var.columns)})")
        return list(var[column].astype(str))
    for c in ('gene_ids', 'gene_id', 'gene_ID', 'ensembl_id'):
        if c in var.columns:
            return list(var[c].astype(str))
    return list(var.index.astype(str))


def row_cells(adata, row: dict, table: str):
    """Mask of the row's cells (its obs: values)."""
    import numpy as np
    mask = np.ones(adata.n_obs, dtype=bool)
    for col, value in row['obs'].items():
        if col not in adata.obs.columns:
            sys.exit(f"{table} line {row['line']}: obs:{col}, but the h5ad has no obs column "
                     f"{col}")
        mask &= (adata.obs[col].astype(str) == value).to_numpy()
    return mask


def pearson(x, y):
    import numpy as np
    if len(x) < 2 or np.std(x) == 0 or np.std(y) == 0:
        return float('nan')
    return float(np.corrcoef(x, y)[0, 1])


STAT_COLUMNS = [
    'line', 'before_bam', 'after_bam', 'cells', 'before_reads', 'reads_of_cells',
    'removed_reads', 'removed_counted_reads', 'candidate_umis', 'surviving_umis',
    'removed_umis', 'subtracted_umis', 'floored_umis', 'cells_changed',
    'reads_gene_not_in_h5ad', 'cells_not_in_wasp', 'check_cells', 'check_bam_umis', 'check_h5ad_umis',
    'check_ratio', 'check_r',
]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', required=True, help="input table (lib/wasp_h5ad.py)")
    ap.add_argument('--h5ad', help="the h5ad (as in the table's h5ad column); default: "
                                   "the table's only h5ad")
    ap.add_argument('--aligner', choices=ALIGNERS,
                    help="for rows with no aligner column / value")
    ap.add_argument('--counts_layer', default=DEFAULTS['counts_layer'],
                    help="raw counts: a layer, raw (adata.raw) or X (default %(default)s)")
    ap.add_argument('--gene_id_column', help="var column with the bam's gene IDs (GX); "
                    "default: gene_ids, gene_id, gene_ID or ensembl_id, else the var names")
    ap.add_argument('--barcode_column', help="obs column with the cell barcodes; default: "
                                             "obs names (matched on the barcode's sequence)")
    ap.add_argument('--gene_source', choices=GENE_SOURCES, default='tag',
                    help="the reads' genes: the bam's --gene_tag, or the GTF's gene spans "
                         "(--gtf; STARsolo GeneFull counts) (default %(default)s)")
    ap.add_argument('--gene_tag', default=DEFAULTS['gene_tag'],
                    help="bam tag of the gene ID, --gene_source tag (default %(default)s)")
    ap.add_argument('--gtf', help="--gene_source gtf: the GTF of the alignment (plain or .gz)")
    ap.add_argument('--gtf_strand', choices=GTF_STRANDS, default=DEFAULTS['gtf_strand'],
                    help="--gene_source gtf: the read's strand against the gene's, as "
                         "STARsolo's --soloStrand (default %(default)s)")
    ap.add_argument('--check_cells', type=int, default=DEFAULTS['check_cells'],
                    help="cells per row for the check; 0: none (default %(default)s)")
    ap.add_argument('--min_check_r', type=float, default=DEFAULTS['min_check_r'],
                    help="smallest correlation of the check; 0: report only (default %(default)s)")
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--threads', type=int, default=1, help="rows read at a time")
    ap.add_argument('-o', '--out', required=True, help="output h5ad")
    ap.add_argument('--stats', help="stats per row (tsv)")
    ap.add_argument('--removed', help="removed UMIs per cell and gene (tsv, .gz: gzipped)")
    args = ap.parse_args()

    import anndata
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    try:
        table = read_table(args.table)
    except ValueError as e:
        sys.exit(str(e))
    if args.h5ad:
        same = [n for n, e in table.items() if e['h5ad'] == args.h5ad
                or os.path.realpath(e['h5ad']) == os.path.realpath(args.h5ad)]
        if not same:
            sys.exit(f"{args.table}: no row of {args.h5ad}")
        name = same[0]
    elif len(table) == 1:
        name = next(iter(table))
    else:
        sys.exit(f"{args.table} has {len(table)} h5ads: give --h5ad")
    entry = table[name]
    aligner = entry['aligner'] or args.aligner
    if not aligner:
        sys.exit(f"No aligner for {entry['h5ad']}: give --aligner, or an aligner column")
    rows = entry['rows']
    spans = None
    if args.gene_source == 'gtf':
        if not args.gtf:
            sys.exit("--gene_source gtf needs --gtf")
        if not os.path.exists(args.gtf):
            sys.exit(f"--gtf {args.gtf}: no such file")
        try:
            spans = read_gene_spans(args.gtf)
        except ValueError as e:
            sys.exit(str(e))
        log(f"{args.gtf}: {sum(len(s[0]) for s in spans.values()):,} genes, "
            f"{len(spans)} contigs")
    missing = [f"line {r['line']}: {r[k]}" for r in rows for k in ('before_bam', 'after_bam')
               if not os.path.exists(r[k])]
    if missing:
        sys.exit("Missing bams:\n  " + "\n  ".join(missing))

    log(f"reading {entry['h5ad']}")
    adata = anndata.read_h5ad(entry['h5ad'])
    counts, cvar, var_cols = counts_matrix(adata, args.counts_layer)
    genes = gene_index(gene_ids(cvar, args.gene_id_column))
    check_cols = check_columns(cvar)
    sample = counts.data[:1000] if sp.issparse(counts) else np.asarray(counts).ravel()[:1000]
    if len(sample) and not np.allclose(sample, np.round(sample)):
        log(f"WARNING: --counts_layer {args.counts_layer} isn't whole numbers: not raw counts?")
    if args.barcode_column:
        if args.barcode_column not in adata.obs.columns:
            sys.exit(f"--barcode_column {args.barcode_column}: no such obs column")
        barcodes = adata.obs[args.barcode_column].astype(str).to_numpy()
    else:
        barcodes = adata.obs_names.astype(str).to_numpy()

    rng = random.Random(args.seed)
    owner = np.full(adata.n_obs, -1)
    tasks = []
    for i, row in enumerate(rows):
        mask = row_cells(adata, row, args.table)
        idx = np.flatnonzero(mask)
        if not len(idx):
            log(f"WARNING: line {row['line']}: no cells of the h5ad have "
                + (", ".join(f"{k}={v}" for k, v in row['obs'].items()) or "any value")
                + ": skipped")
            continue
        clash = idx[owner[idx] >= 0]
        if len(clash):
            other = rows[owner[clash[0]]]['line']
            sys.exit(f"{args.table}: lines {other} and {row['line']} both have "
                     f"{len(clash)} cells (e.g. {adata.obs_names[clash[0]]})")
        owner[idx] = i
        cells = {}
        for j in idx:
            core = barcode_core(barcodes[j])
            if core is None:
                sys.exit(f"line {row['line']}: no barcode sequence in '{barcodes[j]}' "
                         "(--barcode_column?)")
            if core in cells:
                sys.exit(f"line {row['line']}: cells {adata.obs_names[cells[core]]} and "
                         f"{adata.obs_names[j]} have the same barcode {core}: give each "
                         "library its own row (obs: columns)")
            cells[core] = int(j)
        check = set(rng.sample(sorted(cells.values()), min(args.check_cells, len(cells))))
        tasks.append({'row': i, 'line': row['line'], 'before_bam': row['before_bam'],
                      'after_bam': row['after_bam'], 'aligner': aligner,
                      'gene_tag': args.gene_tag, 'spans': spans,
                      'gtf_strand': args.gtf_strand, 'cells': cells, 'genes': genes,
                      'check': check, 'n_cells': len(cells)})
    if not tasks:
        sys.exit(f"No cells of {entry['h5ad']} in any row of {args.table}")
    log(f"{len(tasks)} bam pairs, {sum(t['n_cells'] for t in tasks):,} of "
        f"{adata.n_obs:,} cells, aligner {aligner}, counts {args.counts_layer}")

    try:
        if args.threads > 1 and len(tasks) > 1:
            with Pool(min(args.threads, len(tasks))) as pool:
                results = pool.map(removed_umis, tasks, chunksize=1)
        else:
            results = [removed_umis(t) for t in tasks]
    except ValueError as e:
        sys.exit(str(e))

    # Removed UMIs as a matrix like the counts
    n_genes = counts.shape[1]
    r_i, r_j, r_v = [], [], []
    for res in results:
        for (c, g), n in res['removed'].items():
            r_i.append(c)
            r_j.append(g)
            r_v.append(n)
    removed = sp.csr_matrix((np.asarray(r_v, dtype=np.float32), (r_i, r_j)),
                            shape=(adata.n_obs, n_genes))
    base = sp.csr_matrix(counts, dtype=np.float32)
    corrected = base - removed
    floored = corrected.copy()
    floored.data = np.minimum(floored.data, 0)
    corrected.data = np.maximum(corrected.data, 0)
    corrected.eliminate_zeros()
    subtracted = np.asarray((base - corrected).sum(axis=1)).ravel()
    floored_rows = -np.asarray(floored.sum(axis=1)).ravel()

    # Stats and the check
    stats_rows, failed = [], []
    for task, res in zip(tasks, results):
        s = dict(res['stats'])
        idx = np.flatnonzero(owner == task['row'])
        s.update({'line': task['line'], 'before_bam': task['before_bam'],
                  'after_bam': task['after_bam'], 'cells': task['n_cells'],
                  'subtracted_umis': int(round(subtracted[idx].sum())),
                  'floored_umis': int(round(floored_rows[idx].sum())),
                  'cells_changed': int((subtracted[idx] > 0).sum()),
                  'check_cells': len(task['check'])})
        if task['check']:
            ck = sorted(task['check'])
            pos = {c: k for k, c in enumerate(ck)}
            bam = np.zeros((len(ck), n_genes))
            for (c, g), n in res['check'].items():
                bam[pos[c], g] = n
            # Only the features reads can have (not cellranger-arc's Peaks)
            bam = bam[:, check_cols]
            h5 = base[ck][:, check_cols].toarray()
            s['check_bam_umis'] = int(bam.sum())
            s['check_h5ad_umis'] = int(round(h5.sum()))
            s['check_ratio'] = round(bam.sum() / h5.sum(), 4) if h5.sum() else float('nan')
            r = pearson(bam.ravel(), h5.ravel())
            s['check_r'] = round(r, 4)
            if not s['check_bam_umis']:
                failed.append(f"line {task['line']}: no UMIs of the check's cells in "
                              f"{task['before_bam']} (barcodes or gene IDs don't match the "
                              "h5ad's: --barcode_column, --gene_id_column?)")
            elif args.min_check_r and not r >= args.min_check_r:
                failed.append(f"line {task['line']}: the check's correlation is {r:.3f} "
                              f"(< {args.min_check_r}; bam/h5ad UMIs {s['check_ratio']}): "
                              "are the counts raw, and the reads' genes those of the "
                              "counts (gene_source, gtf, gtf_strand)?")
            log(f"line {task['line']}: check of {len(ck)} cells: r {r:.3f}, bam/h5ad UMIs "
                f"{s['check_ratio']}")
            if s['check_bam_umis'] and not 0.8 <= s['check_ratio'] <= 1.2:
                log(f"WARNING: line {task['line']}: the bam has {s['check_ratio']} times the "
                    "h5ad's UMIs for the check's cells: the reads' genes aren't quite those "
                    "of the counts (e.g. STARsolo GeneFull counts with --gene_source tag: "
                    "the UMIs of intronic reads aren't subtracted)")
        stats_rows.append(s)
    stats = pd.DataFrame([{c: s.get(c, '') for c in STAT_COLUMNS} for s in stats_rows])
    if args.stats:
        os.makedirs(os.path.dirname(os.path.abspath(args.stats)), exist_ok=True)
        stats.to_csv(args.stats, sep='\t', index=False)
    if failed:
        sys.exit("The check failed (no h5ad written; --min_check_r 0 skips it):\n  "
                 + "\n  ".join(failed))

    if args.removed:
        os.makedirs(os.path.dirname(os.path.abspath(args.removed)), exist_ok=True)
        ids = gene_ids(cvar, args.gene_id_column)
        rc = removed.tocoo()
        opener = gzip.open if args.removed.endswith('.gz') else open
        with opener(args.removed, 'wt', newline='') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n')
            w.writerow(['cell', 'gene_id', 'removed_umis'])
            for c, g, n in sorted(zip(rc.row, rc.col, rc.data)):
                w.writerow([adata.obs_names[c], ids[g], int(n)])

    layer = corrected[:, var_cols]
    adata.layers['wasp_counts'] = layer.astype(counts.dtype)
    adata.obs['wasp_removed_umis'] = subtracted.astype(np.float32)
    adata.obs['wasp_corrected'] = owner >= 0
    adata.uns['wasp_correction'] = {
        'table': os.path.abspath(args.table), 'aligner': aligner,
        'counts_layer': args.counts_layer, 'gene_source': args.gene_source,
        'gene_tag': args.gene_tag if args.gene_source == 'tag' else '',
        'gtf': os.path.abspath(args.gtf) if spans is not None else '',
        'gtf_strand': args.gtf_strand if spans is not None else '',
        'stats': stats.astype(str),
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    tmp = f"{args.out}.tmp.h5ad"
    adata.write_h5ad(tmp)
    os.replace(tmp, args.out)
    log(f"{args.out}: {int(subtracted.sum()):,} UMIs subtracted from "
        f"{int((subtracted > 0).sum()):,} cells")


if __name__ == '__main__':
    main()
