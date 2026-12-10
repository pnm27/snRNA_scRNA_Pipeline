"""WASP counts of processed h5ads ('modules: wasp: h5ad'; rules/wasp/h5ad.smk,
helper_py_scripts/wasp_correct_h5ad.py).

The input table names, for every h5ad, the bam WASP read ('before_bam') and
the bam WASP wrote ('after_bam') of each group of its cells. Nothing is
guessed: the right before bam depends on the run (the aligner's bam of a
library that isn't multiplexed, or the split bam of a donor, of whichever
split the WASP run read). helper_py_scripts/make_wasp_h5ad_table.py writes
it for the usual cases. Columns (tab-separated, or .csv):

  h5ad          the processed h5ad (with raw counts: 'counts_layer')
  before_bam    the bam WASP read (coordinate-sorted), e.g. the aligner's
                bam, or a donor's split bam
  after_bam     the bam WASP wrote (<wasp_dir>cDNA/<pool>/<donor>.after_wasp.bam)
  name          optional: names the outputs (<out_dir><name>.wasp.h5ad);
                empty or no column: the h5ad's file name without .h5ad. One
                name per h5ad, and one h5ad per name
  aligner       optional: STARsolo, cellranger or cellranger_arc (how the
                bams mark the reads that count); empty or no column:
                'modules: wasp: h5ad: aligner', else the run's aligner. One
                per h5ad
  obs:<column>  optional, any number: the row's cells are those whose obs
                <column> is this value (e.g. obs:Donor for a pool's donors,
                obs:pool too for an h5ad of several pools); empty: any. No
                obs: column: every cell of the h5ad (one row per h5ad)

Only stdlib here: the rule's conda env (envs/pysam.yaml) imports it too.
"""

import csv
import os
import re

ALIGNERS = ('STARsolo', 'cellranger', 'cellranger_arc')
REQUIRED = ('h5ad', 'before_bam', 'after_bam')
OPTIONAL = ('name', 'aligner')
OBS_PREFIX = 'obs:'
NAME_OK = re.compile(r'[^/\s]+')

# 'modules: wasp: h5ad' (schema/config.schema.yaml has the same defaults)
DEFAULTS = {
    'table': None,
    'out_dir': 'projdir/wasp_h5ad/',
    'aligner': None,
    'counts_layer': 'counts',
    'gene_id_column': None,
    'barcode_column': None,
    'gene_tag': 'GX',
    'check_cells': 100,
    'min_check_r': 0.9,
}

_TABLES: dict = {}


def h5ad_config(config) -> dict:
    """'modules: wasp: h5ad' with its defaults."""
    wasp = ((config.get('modules') or {}).get('wasp') or {})
    return {**DEFAULTS, **{k: v for k, v in (wasp.get('h5ad') or {}).items()}}


def default_name(h5ad: str) -> str:
    base = os.path.basename(h5ad)
    return base[:-len('.h5ad')] if base.endswith('.h5ad') else base


def read_table(path: str) -> dict:
    """{name: {'h5ad', 'aligner' (or ''), 'rows': [{'line', 'before_bam',
    'after_bam', 'obs': {column: value}}]}} of the input table, in its order.
    ValueError lists every problem."""
    with open(path, newline='') as f:
        reader = csv.DictReader(f, delimiter=',' if path.endswith('.csv') else '\t')
        header = [h.strip() for h in (reader.fieldnames or [])]
        reader.fieldnames = header
        rows = list(reader)
    problems = []
    missing = [c for c in REQUIRED if c not in header]
    if missing:
        raise ValueError(f"{path}: no column {', '.join(missing)} (needs {', '.join(REQUIRED)}; "
                         f"optional {', '.join(OPTIONAL)} and {OBS_PREFIX}<obs column>)")
    unknown = [c for c in header if c not in REQUIRED + OPTIONAL and not c.startswith(OBS_PREFIX)]
    if unknown:
        problems.append(f"unknown column(s) {', '.join(unknown)}: obs columns that select "
                        f"cells are written {OBS_PREFIX}<column>")
    if any(c == OBS_PREFIX for c in header):
        problems.append(f"a column named only '{OBS_PREFIX}': give the obs column after it")
    obs_cols = [c for c in header if c.startswith(OBS_PREFIX) and c != OBS_PREFIX]

    table, name_of, seen = {}, {}, {}
    for n, row in enumerate(rows, start=2):
        get = lambda c: (row.get(c) or '').strip()
        if not any(get(c) for c in header):
            continue  # blank line
        empty = [c for c in REQUIRED if not get(c)]
        if empty:
            problems.append(f"line {n}: empty {', '.join(empty)}")
            continue
        h5ad = get('h5ad')
        name = get('name') or default_name(h5ad)
        aligner = get('aligner')
        if not NAME_OK.fullmatch(name):
            problems.append(f"line {n}: name '{name}' can't have '/' or whitespace")
        if aligner and aligner not in ALIGNERS:
            problems.append(f"line {n}: aligner {aligner} isn't one of {', '.join(ALIGNERS)}")
        if name_of.setdefault(h5ad, name) != name:
            problems.append(f"line {n}: {h5ad} is named {name_of[h5ad]} on an earlier line "
                            f"and {name} here: one name per h5ad")
            continue
        entry = table.setdefault(name, {'h5ad': h5ad, 'aligner': aligner, 'rows': []})
        if entry['h5ad'] != h5ad:
            problems.append(f"line {n}: name {name} is also {entry['h5ad']}: give the h5ads "
                            "different names (column name)")
            continue
        if entry['aligner'] != aligner:
            problems.append(f"line {n}: aligner '{aligner}' but '{entry['aligner']}' on an "
                            f"earlier line of {h5ad}: one per h5ad")
        obs = {c[len(OBS_PREFIX):]: get(c) for c in obs_cols if get(c)}
        key = (name, tuple(sorted(obs.items())))
        if key in seen:
            problems.append(f"line {n}: the same cells of {h5ad} as line {seen[key]}"
                            + (f" ({', '.join(f'{k}={v}' for k, v in obs.items())})" if obs
                               else " (every cell: no obs: value)"))
            continue
        seen[key] = n
        entry['rows'].append({'line': n, 'before_bam': get('before_bam'),
                              'after_bam': get('after_bam'), 'obs': obs})
    for name, entry in table.items():
        if len(entry['rows']) > 1 and any(not r['obs'] for r in entry['rows']):
            problems.append(f"{entry['h5ad']}: several rows, one of them with no obs: value "
                            "(that one takes every cell)")
    if problems:
        raise ValueError(f"{path}:\n  " + "\n  ".join(problems))
    if not table:
        raise ValueError(f"{path}: no rows")
    return table


def h5ad_table(config) -> dict:
    """The run's input table (read once)."""
    path = h5ad_config(config)['table']
    if not path:
        raise ValueError("The target wasp_h5ad needs 'modules: wasp: h5ad: table' (columns "
                         "h5ad, before_bam, after_bam[, name, aligner, obs:<column>]; "
                         "helper_py_scripts/make_wasp_h5ad_table.py writes it)")
    if path not in _TABLES:
        _TABLES[path] = read_table(path)
    return _TABLES[path]


def out_dir(config) -> str:
    d = h5ad_config(config)['out_dir']
    return d if d.endswith('/') else d + '/'


def out_paths(config, name: str = '{name}') -> dict:
    """The outputs of one h5ad."""
    d = out_dir(config)
    return {
        'h5ad': f"{d}{name}.wasp.h5ad",
        'stats': f"{d}stats/{name}.wasp_h5ad_stats.tsv",
        'removed': f"{d}stats/{name}.removed_umis.tsv.gz",
    }


def log_path(config, name: str = '{name}') -> str:
    return f"{out_dir(config)}logs/{name}.log"


def targets(config) -> list:
    return [out_paths(config, name)['h5ad'] for name in h5ad_table(config)]


def entry(config, name: str) -> dict:
    table = h5ad_table(config)
    if name not in table:
        raise ValueError(f"No h5ad named {name} in {h5ad_config(config)['table']}")
    return table[name]


def default_aligner(config) -> str:
    """'modules: wasp: h5ad: aligner', else the run's aligner."""
    return h5ad_config(config)['aligner'] or (config.get('workflow') or {}).get('aligner') or ''
