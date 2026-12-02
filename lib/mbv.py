#!/usr/bin/env python3
"""QTLtools-mbv on bams that are already there ('workflow: start:
identify_swaps', rules/identify_swaps.smk).

No alignment, demultiplexing or split: each bam of the samples table
('modules: identify_swaps: samples') is checked as it is against the
genotypes of 'ref_vcf', e.g. the bams of cellranger, cellranger-arc or
STARsolo runs of one donor each, or per-donor bams split earlier.
Columns:

  pool      pool (no '/')
  bam       the bam (coordinate-sorted, indexed)
  donor     optional: the donor (no '/'). Empty (or no column): the pool
            (one donor per bam)
  modality  optional: cDNA or ATAC (any case). Empty (or no column): cDNA
  bai       optional; default <bam>.bai

Tab-separated, or comma-separated for .csv. ATAC rows take the options of
'mbv_extra_opt_atac' instead of 'mbv_extra_opt' (extra_opt). A row's output is
<mbv_out_dir><fold_struct><mbv_suffix>, with the row's pool, donor and
modality in 'fold_struct'; two rows can't share one.
"""

import csv
import os

from .modality import normalize_modality


_TABLES: dict = {}


def mbv_config(config) -> dict:
    return (config.get('modules') or {}).get('identify_swaps') or {}


def starts_at_mbv(config) -> bool:
    workflow = config.get('workflow')
    return isinstance(workflow, dict) and workflow.get('start') == 'identify_swaps'


def extra_opt(config, modality) -> str:
    """QTLtools-mbv's extra options for a bam of 'modality': 'mbv_extra_opt'
    for cDNA, 'mbv_extra_opt_atac' for ATAC; '' for none. They differ in
    the mapping quality filter: STAR gives uniquely mapped reads 255, and
    bwa-mem (cellranger-arc's ATAC bams) 60 at most, so the cDNA default
    (150) would drop every ATAC read."""
    c = mbv_config(config)
    atac = normalize_modality(modality or 'cDNA') == 'ATAC'
    return c.get('mbv_extra_opt_atac' if atac else 'mbv_extra_opt') or ''


def read_samples_table(path: str, fold_struct: str) -> dict:
    """{output name: {'pool', 'donor', 'modality', 'bam', 'bai'}} of a
    samples table; the output name is 'fold_struct' filled with the row's
    pool, donor and modality."""
    key = (path, fold_struct)
    if key in _TABLES:
        return _TABLES[key]
    what = f"MBV samples table {path}"
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f, delimiter=',' if path.endswith('.csv') else '\t'))
    header = list(rows[0].keys()) if rows else []
    missing = [c for c in ('pool', 'bam') if c not in header]
    if not rows or missing:
        raise ValueError(
            f"{what}: needs a header with the columns pool, bam (optionally "
            "donor, modality, bai), and one row per bam"
            + (f"; missing: {', '.join(missing)}" if rows else ""))
    table, errors = {}, []
    for n, row in enumerate(rows, start=2):
        get = lambda c: (row.get(c) or '').strip()
        pool, bam = get('pool'), get('bam')
        donor = get('donor') or pool
        if not pool or not bam:
            errors.append(f"line {n}: empty pool or bam")
            continue
        if '/' in pool or '/' in donor:
            errors.append(f"line {n}: pool and donor can't contain '/' ({pool}, {donor})")
            continue
        try:
            modality = normalize_modality(get('modality') or 'cDNA')
        except ValueError as e:
            errors.append(f"line {n}: {e}")
            continue
        name = fold_struct.format(pool=pool, donor=donor, modality=modality)
        if name in table:
            errors.append(
                f"line {n}: {pool} {donor} {modality} has the output of an earlier "
                f"row ({name}): one row per pool, donor and modality")
            continue
        table[name] = {'pool': pool, 'donor': donor, 'modality': modality,
                       'bam': bam, 'bai': get('bai') or f"{bam}.bai"}
    if errors:
        raise ValueError(f"{what}:\n  " + "\n  ".join(errors))
    _TABLES[key] = table
    return table


def samples_table(config) -> dict:
    """The run's samples table (see read_samples_table)."""
    c = mbv_config(config)
    if not c.get('samples'):
        raise ValueError(
            "'workflow: start: identify_swaps' needs a samples table: set "
            "'modules: identify_swaps: samples'")
    return read_samples_table(c['samples'], c['fold_struct'])


def missing_bams(table: dict) -> list:
    """'<pool> <donor> <modality>: no bam|bai <path>' of the rows whose files aren't there."""
    out = []
    for row in table.values():
        for k in ('bam', 'bai'):
            if not os.path.isfile(row[k]):
                out.append(f"{row['pool']} {row['donor']} {row['modality']}: no {k} {row[k]}")
    return out


def sample_bam(config, wildcards) -> str:
    """The bam of an output's row. Found by the output's name, as
    'fold_struct' filled with the wildcards: a pool or donor with the
    separator of 'fold_struct' (e.g. '_') may be cut elsewhere than in the
    table, but gives the same name."""
    c = mbv_config(config)
    name = c['fold_struct'].format(**dict(wildcards.items()))
    table = samples_table(config)
    if name not in table:
        raise ValueError(f"No row of the MBV samples table {c['samples']} gives {name}")
    return table[name]['bam']
