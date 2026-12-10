#!/usr/bin/env python3
"""Write the input table of the WASP counts of h5ads ('modules: wasp: h5ad:
table'; lib/wasp_h5ad.py) for the usual cases, from path patterns with
{pool} and, for pools of several donors, {donor}.

--before is the bam WASP read: you name it, nothing is guessed. Check it's
the one in the WASP samples table ('bam' column) of the run, e.g. when a
dataset was split more than once.

Libraries that aren't multiplexed (one donor each), from the aligner's bams
(WASP named the donor after the pool):

  python3 helper_py_scripts/make_wasp_h5ad_table.py \\
      --h5ad 'processed/{pool}.h5ad' \\
      --before 'projdir/STARsolo/Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam' \\
      --wasp_dir projdir/wasp_bams/ -o wasp_h5ad.tsv

Pools, from the donors' split bams (the h5ad's obs column of the donors;
its values must be the {donor} of the bams):

  python3 helper_py_scripts/make_wasp_h5ad_table.py \\
      --h5ad 'processed/{pool}_final.h5ad' \\
      --before 'projdir/STARsolo_split_filt_bams/final/Sample_{pool}-cDNA/{donor}.bam' \\
      --wasp_dir projdir/wasp_bams/ --donor_column Donor -o wasp_h5ad.tsv

One h5ad of many pools: --h5ad without {pool}, and --pool_column (the obs
column whose values are the {pool} of the bams). --after (a pattern with
{pool}[, {donor}]) instead of --wasp_dir when the WASP bams are elsewhere or
named otherwise, e.g. by the donors after swap correction (WASP's
final_donor): then the after bam of a donor isn't <donor>.after_wasp.bam,
and its row is left out (a warning); write those rows by hand.

Rows are written only when the h5ad, the before bam and the after bam are
there; the others are listed. The table is checked as the rule reads it.
"""

import argparse
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from make_wasp_samples import find_bams  # noqa: E402
from lib.wasp_h5ad import read_table, ALIGNERS  # noqa: E402


def fill(pattern: str, pool: str, donor: str) -> str:
    return pattern.replace('{pool}', pool).replace('{donor}', donor)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--h5ad', required=True,
                    help="processed h5ad(s): a pattern with {pool}, or one h5ad of every pool")
    ap.add_argument('--before', required=True,
                    help="pattern of the bams WASP read, with {pool} and (pools of several "
                         "donors) {donor}")
    ap.add_argument('--after', help="pattern of the bams WASP wrote ({pool}[, {donor}]); "
                                    "default: <wasp_dir>cDNA/{pool}/{donor}.after_wasp.bam")
    ap.add_argument('--wasp_dir', help="the WASP run's 'modules: wasp: wasp_dir'")
    ap.add_argument('--donor_column', help="obs column of the donors (with {donor})")
    ap.add_argument('--pool_column', help="obs column of the pools (an h5ad of several pools)")
    ap.add_argument('--aligner', choices=ALIGNERS,
                    help="write an aligner column (default: none; the config's)")
    ap.add_argument('--absolute', action='store_true', help="write absolute paths")
    ap.add_argument('-o', '--out', default='wasp_h5ad.tsv')
    args = ap.parse_args()

    donors = '{donor}' in args.before
    if donors and not args.donor_column:
        sys.exit("--before has {donor}: give --donor_column (the h5ad's obs column of the "
                 "donors)")
    if not donors and args.donor_column:
        sys.exit("--donor_column, but --before has no {donor} (one donor per pool)")
    if args.after:
        after = args.after
        if '{pool}' not in after or (donors and '{donor}' not in after):
            sys.exit("--after needs {pool}" + (" and {donor}" if donors else ""))
    elif args.wasp_dir:
        after = os.path.join(args.wasp_dir, 'cDNA', '{pool}', '{donor}.after_wasp.bam')
    else:
        sys.exit("Give --wasp_dir or --after")
    pooled_h5ad = '{pool}' in args.h5ad
    if pooled_h5ad and args.pool_column:
        sys.exit("--pool_column is for one h5ad of several pools: --h5ad has {pool}")
    if '{donor}' in args.h5ad:
        sys.exit("--h5ad can't have {donor}: an h5ad per pool, or one of every pool")

    bams = find_bams(args.before, need_donor=False)
    if not bams:
        sys.exit(f"No bams match {args.before}")
    pools = sorted({p for p, _ in bams})
    if not pooled_h5ad and len(pools) > 1 and not args.pool_column:
        sys.exit(f"One h5ad, {len(pools)} pools: give --pool_column (the h5ad's obs column "
                 "of the pools), so each pool's cells get its bams")

    path = os.path.abspath if args.absolute else (lambda p: p)
    header = ['name', 'h5ad', 'before_bam', 'after_bam'] if pooled_h5ad else \
        ['h5ad', 'before_bam', 'after_bam']
    if args.aligner:
        header.append('aligner')
    if args.pool_column:
        header.append(f"obs:{args.pool_column}")
    if donors:
        header.append(f"obs:{args.donor_column}")

    rows, skipped = [], []
    for (pool, donor), before in sorted(bams.items()):
        what = f"{pool} {donor}".strip()
        h5ad = fill(args.h5ad, pool, donor)
        # WASP names a donor of a library that isn't multiplexed after its pool
        after_bam = fill(after, pool, donor or pool)
        if not os.path.exists(h5ad):
            skipped.append(f"{what}: no h5ad {h5ad}")
            continue
        if not os.path.exists(after_bam):
            skipped.append(f"{what}: no WASP bam {after_bam}")
            continue
        row = {'h5ad': path(h5ad), 'before_bam': path(before), 'after_bam': path(after_bam)}
        if pooled_h5ad:
            row['name'] = pool
        if args.aligner:
            row['aligner'] = args.aligner
        if args.pool_column:
            row[f"obs:{args.pool_column}"] = pool
        if donors:
            row[f"obs:{args.donor_column}"] = donor
        rows.append(row)

    # After bams of the WASP dir that no row has (other donor names?)
    used = {os.path.abspath(r['after_bam']) for r in rows}
    if not args.after:
        others = [b for b in glob.glob(os.path.join(args.wasp_dir, 'cDNA', '*', '*.after_wasp.bam'))
                  if os.path.abspath(b) not in used
                  and os.path.basename(os.path.dirname(b)) in pools]
        if others:
            skipped.append(f"{len(others)} WASP bams of these pools match no before bam, e.g. "
                           f"{sorted(others)[0]} (donors renamed by the swap correction?)")
    for s in skipped:
        print(f"WARNING: {s}", file=sys.stderr)
    if not rows:
        sys.exit("No rows: nothing written")

    with open(args.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator='\n',
                           delimiter=',' if args.out.endswith('.csv') else '\t')
        w.writeheader()
        w.writerows(rows)
    try:
        table = read_table(args.out)
    except ValueError as e:
        sys.exit(f"The table doesn't pass the rule's check:\n{e}")
    print(f"{args.out}: {len(rows)} rows, {len(table)} h5ads ({len(skipped)} warnings)",
          file=sys.stderr)


if __name__ == '__main__':
    main()
