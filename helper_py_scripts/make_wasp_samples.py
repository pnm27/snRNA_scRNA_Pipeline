#!/usr/bin/env python3
"""Write a WASP samples table (modules: wasp: samples) from per-donor bams,
or (--mbv) an MBV samples table (modules: identify_swaps: samples).

Each modality gets a path pattern with {pool} and {donor}; every bam that
matches it becomes a row (pool, donor, modality, bam), e.g. the outputs of
split_bams:

  python3 helper_py_scripts/make_wasp_samples.py \\
      --cDNA 'projdir/STARsolo_split_filt_bams/final/Sample_{pool}-cDNA/{donor}.bam' \\
      --ATAC 'projdir/STARsolo_split_filt_bams/final/ATAC/Sample_{pool}-cDNA/{donor}.bam' \\
      -o wasp_samples.tsv

A bam with no index (<bam>.bai) is skipped with a warning. Donors found in
only one modality are reported (they get WASP of that modality only).

A pattern without {donor} is of libraries that aren't multiplexed (one
donor each): the donor is the pool. E.g. STARsolo's bams, or cellranger's
or cellranger-arc's:

  python3 helper_py_scripts/make_wasp_samples.py \\
      --cDNA 'projdir/STARsolo/Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam' \\
      -o wasp_samples.tsv
  python3 helper_py_scripts/make_wasp_samples.py \\
      --cDNA '/path/to/{pool}/outs/gex_possorted_bam.bam' \\
      --ATAC '/path/to/{pool}/outs/atac_possorted_bam.bam' -o wasp_samples.tsv

The donor's genotype ID is then the pool's name, unless the run's sample
names table (modules: wasp: sample_names) gives the pool's vcfID.

--mbv writes the table of a 'workflow: start: identify_swaps' run (default
mbv_samples.tsv): the bams QTLtools-mbv checks as they are. Without
{donor} its table has no donor column (the donor is the pool), e.g. the
bams of cellranger-arc runs of one donor each:

  python3 helper_py_scripts/make_wasp_samples.py --mbv \\
      --cDNA '/path/to/{pool}/outs/gex_possorted_bam.bam' \\
      --ATAC '/path/to/{pool}/outs/atac_possorted_bam.bam'

A wildcard can be in a pattern more than once (the same value each time),
e.g. 'Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam'.

--unfinished writes the rows of a WASP samples table whose donor bam isn't
WASP-filtered yet in --wasp_dir (default wasp_samples.unfinished.tsv), to
finish a run that stopped part-way as a batch of its own, without redoing
its finished donors (rerunning the table itself redoes them when a later
batch has run into the wasp_dir since):

  python3 helper_py_scripts/make_wasp_samples.py --unfinished wasp_samples.batch1.tsv \\
      --wasp_dir projdir/wasp_bams/ -o wasp_samples.batch1_rest.tsv

A row is finished when its donor's stats file is there
(<wasp_dir><modality>/<pool>/stats/<final_donor>.wasp_stats.tsv, the last
file a donor's WASP writes). --names: the run's sample names table
('modules: wasp: sample_names'), if it has one. A row with no modality is
cDNA when the table has a bam column; else (a run that split the bams) it
is every modality that has a folder in --wasp_dir. Needs the pipeline's
python packages (lib/wasp.py reads the table).
"""
import argparse
import csv
import glob
import os
import re
import sys


def find_bams(pattern: str, need_donor: bool = True) -> dict:
    """{(pool, donor): bam} of the files matching 'pattern'; donor '' when
    the pattern has no {donor} (need_donor False: one donor per pool)."""
    for key in ('{pool}', '{donor}') if need_donor else ('{pool}',):
        if key not in pattern:
            sys.exit(f"Pattern {pattern} needs {key}")
    parts = re.split(r'(\{pool\}|\{donor\})', pattern)
    regex, seen = '', set()
    for p in parts:
        if p in ('{pool}', '{donor}'):
            name = p[1:-1]
            # A wildcard given again has the same value
            regex += f'(?P={name})' if name in seen else f'(?P<{name}>[^/]+)'
            seen.add(name)
        else:
            regex += re.escape(p)
    gpattern = pattern.replace('{pool}', '*').replace('{donor}', '*')
    found = {}
    for path in sorted(glob.glob(gpattern)):
        m = re.fullmatch(regex, path)
        if m:
            found[(m['pool'], m['donor'] if 'donor' in seen else '')] = path
    return found


def stats_file(wasp_dir: str, modality: str, pool: str, final_donor: str) -> str:
    """A donor's WASP stats file (lib/wasp.py: donor_paths)."""
    return os.path.join(wasp_dir, modality, pool, 'stats', f"{final_donor}.wasp_stats.tsv")


def unfinished_rows(table_path: str, wasp_dir: str, names=None) -> tuple:
    """(header, rows) of the samples table's rows whose donor has no stats
    file in 'wasp_dir' for one of the row's modalities, and the number of
    rows of the table."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from lib.wasp import read_samples_table, MODALITIES
    with open(table_path, newline='') as f:
        reader = csv.DictReader(f, delimiter=',' if table_path.endswith('.csv') else '\t')
        rows, header = list(reader), reader.fieldnames or []
    need_bam = 'bam' in header
    try:
        table = read_samples_table(table_path, need_bam=need_bam, names=names)
    except ValueError as e:
        sys.exit(str(e))
    # A table row per row of the file, in its order (rows listed twice are an error)
    if len(table) != len(rows):
        sys.exit(f"{table_path}: {len(rows)} rows but {len(table)} donor bams")
    present = [m for m in MODALITIES if os.path.isdir(os.path.join(wasp_dir, m))]
    left = []
    for row, ((pool, _, modality), entry) in zip(rows, table.items()):
        modalities = [modality] if modality else (present or ['cDNA'])
        if not all(os.path.exists(stats_file(wasp_dir, m, pool, entry['final_donor']))
                   for m in modalities):
            left.append(row)
    return header, left, len(rows)


def write_unfinished(args):
    if not args.wasp_dir:
        sys.exit("--unfinished needs --wasp_dir")
    if not os.path.isdir(args.wasp_dir):
        sys.exit(f"--wasp_dir {args.wasp_dir} isn't a folder")
    out = args.out or 'wasp_samples.unfinished.tsv'
    if os.path.abspath(out) == os.path.abspath(args.unfinished):
        sys.exit("-o is the table itself: give another name")
    header, left, total = unfinished_rows(args.unfinished, args.wasp_dir, args.names)
    with open(out, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=header, lineterminator='\n',
                                delimiter=',' if out.endswith('.csv') else '\t')
        writer.writeheader()
        writer.writerows(left)
    print(f"{out}: {len(left)} of {total} rows left ({total - len(left)} finished in "
          f"{args.wasp_dir})", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--cDNA', help="pattern of the cDNA bams, with {pool} and (if the "
                                   "pool has several donors) {donor}")
    ap.add_argument('--ATAC', help="pattern of the ATAC bams, with {pool} and (if the "
                                   "pool has several donors) {donor}")
    ap.add_argument('--mbv', action='store_true',
                    help="write an MBV samples table (start: identify_swaps)")
    ap.add_argument('-o', '--out', help="default: wasp_samples.tsv, mbv_samples.tsv with --mbv, or "
                                           "wasp_samples.unfinished.tsv with --unfinished")
    ap.add_argument('--absolute', action='store_true', help="write absolute bam paths")
    ap.add_argument('--unfinished', metavar='TABLE',
                    help="write the rows of this WASP samples table that aren't "
                         "WASP-filtered yet in --wasp_dir")
    ap.add_argument('--wasp_dir', help="with --unfinished: the run's 'modules: wasp: wasp_dir'")
    ap.add_argument('--names', help="with --unfinished: the run's sample names table, if any")
    args = ap.parse_args()
    if args.unfinished:
        if args.cDNA or args.ATAC or args.mbv:
            sys.exit("--unfinished reads a table: no --cDNA, --ATAC or --mbv with it")
        return write_unfinished(args)
    args.out = args.out or ('mbv_samples.tsv' if args.mbv else 'wasp_samples.tsv')
    patterns = {m: p for m, p in (('cDNA', args.cDNA), ('ATAC', args.ATAC)) if p}
    if not patterns:
        sys.exit("Give --cDNA and/or --ATAC")

    rows, per_modality = [], {}
    for modality, pattern in patterns.items():
        bams = find_bams(pattern, need_donor=False)
        if not bams:
            sys.exit(f"No {modality} bams match {pattern}")
        if '{donor}' not in pattern and not args.mbv:
            # Not multiplexed: the WASP table needs a donor, the pool
            print(f"--{modality}: no {{donor}}: one donor per pool, named after the pool "
                  "(its genotype ID too, unless the sample names table gives its vcfID)",
                  file=sys.stderr)
            bams = {(pool, pool): bam for (pool, _), bam in bams.items()}
        per_modality[modality] = set()
        for (pool, donor), bam in sorted(bams.items()):
            if not os.path.exists(f"{bam}.bai"):
                print(f"WARNING: no index {bam}.bai: skipped", file=sys.stderr)
                continue
            per_modality[modality].add((pool, donor))
            rows.append((pool, donor, modality,
                         os.path.abspath(bam) if args.absolute else bam))

    if len(per_modality) == 2:
        for m, other in (('cDNA', 'ATAC'), ('ATAC', 'cDNA')):
            only = sorted(per_modality[m] - per_modality[other])
            if only:
                print(f"WARNING: {m} bam but no {other} bam: "
                      + ", ".join(f"{p} {d}".strip() for p, d in only), file=sys.stderr)

    rows.sort(key=lambda r: (r[0], r[1], r[2] != 'cDNA'))
    # No {donor} in any pattern (--mbv): no donor column (the donor is the pool)
    donors = any(r[1] for r in rows)
    with open(args.out, 'w') as f:
        f.write("pool\tdonor\tmodality\tbam\n" if donors else "pool\tmodality\tbam\n")
        for r in rows:
            f.write("\t".join(r if donors else (r[0],) + r[2:]) + "\n")
    print(f"{args.out}: {len(rows)} bams, "
          f"{len({(r[0], r[1] or r[0]) for r in rows})} donors, "
          f"{len({r[0] for r in rows})} pools", file=sys.stderr)


if __name__ == '__main__':
    main()
