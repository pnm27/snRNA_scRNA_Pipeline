"""migrate_config.py: old -> new config layout (needs ruamel.yaml,
pandas and snakemake; run with pytest).

old_layout/ has the example config and the dry-run scenarios in the old
layout; migrated, they must match the files the pipeline uses now. The
new keys are checked against the old keys' meaning (OLD_* below, as the
pipeline read them before the restructure)."""

import ast, copy, glob, io, os, sys
import pytest
import yaml

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(REPO, "helper_py_scripts"))
sys.path.insert(0, REPO)
from migrate_config import MOVES, UNUSED, migrate_text, yaml_rt
from lib.aligner import get_aligner
from lib.config_models import demux_tools, is_multi_vcf
from lib.utils import is_genotyped

OLD = os.path.join(os.path.dirname(__file__), "old_layout")
# Defaults of 'split_by: external', as the schema has them
EXTERNAL_DEFAULTS = {
    k: v.get('default') for k, v in yaml.safe_load(open(os.path.join(
        REPO, "schema", "config.schema.yaml")))['properties']['modules']['properties']
        ['split_bams']['properties']['split_by']['properties']['external']['properties'].items()
}
EXAMPLE = os.path.join(REPO, "new_config.example.yaml")
# The WASP stage's keys, added to whole configs with the example's values
WASP_NEW_KEYS = {
    'references.tools.wasp': 'wasp/2021-04',
    'references.tools.wasp_star': None,
    'modules.wasp': yaml.safe_load(open(EXAMPLE))['modules']['wasp'],
    # (with ATAC WASP: split bams of each modality)
    'modules.split_bams.modalities': ['cDNA'],
}
OLD_EXAMPLE = os.path.join(OLD, "new_config.example.yaml")
OLD_SCENARIOS = sorted(glob.glob(os.path.join(OLD, "scenarios", "*.yaml")))
# Old keys whose meaning moved to new keys (checked by check_derived)
DERIVED = {'last_step', 'demux_type', 'demux_run_type', 'hto_demux_type'}


# How the pipeline read the old keys ---------------------------------------
OLD_SPECIAL_STEPS = {
    "starsolo_kb_solo":            ["align"],
    "starsolo_cellsnp":            ["cellsnp", "picard"],
    "starsolo_demux":              ["demux", "picard"],
    "starsolo_gt_demux_multi_vcf": ["demux"],
    "all_multi_vcf":               ["align", "demux"],
    "cellranger_cellsnp":          ["cellsnp"],
    "cellranger_demux":            ["demux"],
    "multiome_alignment":          ["align"],
    "multiome_gt_demux":           ["demux"],
}


def old_stages(step):
    step = step.lower()
    if step in OLD_SPECIAL_STEPS:
        return OLD_SPECIAL_STEPS[step]
    stages = ["align"]
    if any(s in step for s in ["gt_demux", "split_bams", "identify_swaps"]):
        stages.append("demux")
    if any(s in step for s in ["split_bams", "identify_swaps"]):
        stages.append("split_bams")
    if "identify_swaps" in step:
        stages.append("identify_swaps")
    return stages


def old_aligner(step):
    step = step.lower()
    for prefix, aligner in [('starsolo', 'starsolo'), ('cellranger', 'cellranger'),
                            ('multiome', 'cellranger_arc')]:
        if step.startswith(prefix):
            return aligner
    return 'starsolo'


OLD_TOOLS = {None: ['none'], 'solo': ['solo'], 'add_solo': ['solo'], 'vireo': ['vireo'],
             'add_vireo': ['vireo'], 'both': ['solo', 'vireo']}


def until_stages(until):
    """rules/produce_targets.smk's UNTIL_STAGES (the .smk can't be imported)."""
    src = open(os.path.join(REPO, "rules", "produce_targets.smk")).read()
    keep = [n for n in ast.parse(src).body
            if isinstance(n, ast.Assign) and n.targets[0].id == 'UNTIL_STAGES']
    ns = {}
    exec(compile(ast.Module(keep, []), "produce_targets.smk", "exec"), ns)
    return ns['UNTIL_STAGES'][until]


def load(path):
    with open(path) as f:
        return f.read()


def migrated(text):
    """The migrated config, as snakemake (PyYAML) reads it."""
    return yaml.safe_load(migrate_text(text))


def pop_path(d, path):
    *parents, key = path.split('.')
    node = d
    for p in parents:
        if p not in node:
            return KeyError
        node = node[p]
    return node.pop(key, KeyError)


def back(new):
    """The old keys moved by MOVES, taken back out of the new layout; the
    derived keys are left in 'new'."""
    old = {}
    # Folder structures first: they are inside the moved blocks
    for key in sorted(MOVES, key=lambda k: not k.startswith('fold_struct')):
        value = pop_path(new, MOVES[key])
        if value is not KeyError:
            old[key] = value
    return old


def merge(base, over):
    """snakemake's merge of --configfile's (nested dicts are merged)."""
    out = copy.deepcopy(base)
    for k, v in over.items():
        out[k] = merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def check_derived(old, new):
    """The new keys mean, to the pipeline, what the old ones did."""
    exp, wf = new.get('experiment', {}), new.get('workflow', {})
    if 'last_step' in old:
        step = old['last_step']
        assert get_aligner(new) == old_aligner(step)
        # 'until' always runs the alignment (Picard's metrics are part of it)
        before = set(old_stages(step)) - {'picard'}
        after = set(until_stages(wf['until']))
        assert before <= after and after - before <= {'align'}
        assert is_multi_vcf(new) == step.lower().endswith('multi_vcf')
        # Old configs ran from the fastqs
        assert wf['start'] == 'align'
    if 'demux_type' in old:
        demux_type = old['demux_type']
        demux_type = None if str(demux_type).lower() in ('none', 'null') else demux_type
        assert demux_tools(new) == OLD_TOOLS[demux_type and demux_type.lower()]
        assert (exp['demultiplexing']['add_to_previous'] is not None) == str(demux_type).startswith('add_')
    if 'demux_run_type' in old:
        assert is_genotyped(new) == (old['demux_run_type'] != 'wo_gt')
    if 'hto_demux_type' in old:
        hto = exp['hto']
        assert hto['enabled'] == (old['hto_demux_type'] is not None)
        if hto['enabled']:
            assert hto['multiplexing'] == old['hto_demux_type'].lower()


# New keys written out for old configs (not moved from old keys)
NEW_KEYS = ['modules.split_bams.split_by.external']
SWAP_NEW_KEYS = ['status_column', 'versions']


def check_round_trip(text):
    old = yaml.safe_load(text)
    new = migrated(text)
    check_derived(old, new)
    for path in NEW_KEYS:
        value = pop_path(new, path)
        sb = old.get('split_bams_pipeline') or {}
        # Only in a whole split bams block, with its defaults
        assert (value is not KeyError) == ('inp_split_bams_dir' in sb)
        if value is not KeyError:
            assert value == EXTERNAL_DEFAULTS
    # Only in whole configs (with a whole split bams block)
    whole = 'inp_split_bams_dir' in (old.get('split_bams_pipeline') or {})
    for path, default in WASP_NEW_KEYS.items():
        value = pop_path(new, path)
        assert (value is not KeyError) == whole
        if value is not KeyError:
            assert value == default
    # Keys added to a whole swap correction block, as null
    swap = (old.get('demultiplex') or {}).get('swap_correction')
    whole_swap = isinstance(swap, dict) and 'donor_to' in swap
    for key in SWAP_NEW_KEYS:
        value = pop_path(new, f'modules.demultiplex.swap_correction.{key}')
        assert value is (None if whole_swap else KeyError)
    # The samples table of 'start: identify_swaps', in a whole MBV block
    value = pop_path(new, 'modules.identify_swaps.samples')
    whole_mbv = 'mbv_inp' in (old.get('identify_swaps') or {})
    assert value is (None if whole_mbv else KeyError)
    value = pop_path(new, 'modules.identify_swaps.mbv_extra_opt_atac')
    assert value == ('--filter-mapping-quality 30' if whole_mbv else KeyError)
    expected = {k: v for k, v in old.items() if k not in DERIVED | UNUSED}
    # A block holding only folder structures is empty once they are out
    moved = {k: v for k, v in back(new).items() if v != {} or k in expected}
    assert moved == expected
    # Nothing left but the derived keys
    for path in ['workflow.aligner', 'workflow.start', 'workflow.until', 'experiment.hto.enabled',
                 'experiment.hto.multiplexing', 'experiment.demultiplexing.method',
                 'experiment.demultiplexing.add_to_previous',
                 'experiment.demultiplexing.genotype.enabled',
                 'experiment.demultiplexing.genotype.multi_vcf']:
        pop_path(new, path)

    def empty(d):
        return all(isinstance(v, dict) and empty(v) for v in d.values())
    assert empty(new), new


def test_example():
    check_round_trip(load(OLD_EXAMPLE))
    assert migrated(load(OLD_EXAMPLE)) == yaml.safe_load(load(EXAMPLE))


@pytest.mark.parametrize("scenario", OLD_SCENARIOS, ids=os.path.basename)
def test_scenario(scenario):
    check_round_trip(load(scenario))
    now = os.path.join(REPO, "tests", "dryrun", "scenarios", os.path.basename(scenario))
    assert migrated(load(scenario)) == yaml.safe_load(load(now))


def test_header_comments():
    text = load(OLD_SCENARIOS[0])
    header = [l for l in text.splitlines() if l.startswith('#')]
    assert migrate_text(text).splitlines()[:len(header)] == header


def test_example_valid():
    """The new example config passes the schema."""
    from snakemake.utils import validate
    validate(yaml.safe_load(load(EXAMPLE)), os.path.join(REPO, "schema", "config.schema.yaml"))


@pytest.mark.parametrize("scenario", OLD_SCENARIOS, ids=os.path.basename)
def test_scenario_merged(scenario):
    """Migrating the example and a scenario apart and merging them (as the
    dry runs do) is the same as migrating them merged."""
    ex, sc = load(OLD_EXAMPLE), load(scenario)
    together = merge(yaml.safe_load(ex), yaml.safe_load(sc) or {})
    check_round_trip(yaml.safe_dump(together, sort_keys=False))
    assert merge(migrated(ex), migrated(sc)) == migrated(
        yaml.safe_dump(together, sort_keys=False))


@pytest.mark.parametrize("step", [
    'STARsolo_kb_solo', 'STARsolo_cellsnp', 'STARsolo_demux', 'STARsolo_gt_demux',
    'STARsolo_split_bams_gt_demux', 'STARsolo_identify_swaps', 'STARsolo_gt_demux_multi_vcf',
    'all_multi_vcf', 'cellranger_count', 'cellranger_cellsnp', 'cellranger_demux',
    'cellranger_split_bams', 'multiome_alignment', 'multiome_gt_demux',
    'multiome_split_bams_gt_demux',
])
def test_last_step(step):
    text = f"last_step: {step}\n"
    check_derived(yaml.safe_load(text), migrated(text))


def test_last_step_wasp():
    """A last_step naming wasp is the WASP stage, after split_bams."""
    from migrate_config import until
    assert until('STARsolo_split_bams_wasp') == 'wasp'
    assert until_stages('wasp')[-2:] == ['split_bams', 'wasp']


def test_comments_and_anchors():
    out = migrate_text(load(OLD_EXAMPLE))
    assert "whitelist: *3v3" in out
    assert "&gencode38o150" in out          # anchors no alias uses are kept
    assert "    # sjdboverhang: 89\n" in out  # comments follow their keys' indent
    assert "picard_metrics: all  # can be null, all, rnaseq or gc" in out


@pytest.mark.parametrize("text, error", [
    ("workflow:\n  aligner: STARsolo\nlast_step: STARsolo\n", "Mixes the old and new layouts"),
    ("last_step: STARsolo_demux\nnot_a_key: 1\n", "Unrecognised keys: not_a_key"),
    ("last_step: kallisto\n", "Unrecognised last_step"),
    ("demux_type: hashsolo\n", "Unrecognised demux_type"),
    ("a:\n  k: 1\n  k: 2\n", "Duplicate key"),
])
def test_errors(text, error):
    with pytest.raises(ValueError, match=error):
        migrate_text(text)


# Configs already in the new layout ----------------------------------------
def test_new_layout_up_to_date():
    """The example has every key: left as is."""
    text = open(EXAMPLE).read()
    assert migrate_text(text) == text
    assert migrate_text("workflow:\n  aligner: STARsolo\n") == "workflow:\n  aligner: STARsolo\n"


def test_new_layout_update():
    """A config converted before the WASP stage gets its keys, with the
    comments, anchors and other values as they were."""
    full = yaml.safe_load(open(EXAMPLE))
    text = open(EXAMPLE).read()
    y = yaml_rt()
    cfg = y.load(text)
    del cfg['references']['tools']['wasp']
    del cfg['references']['tools']['wasp_star']
    del cfg['modules']['wasp']
    del cfg['modules']['split_bams']['split_by']['external']
    out = io.StringIO()
    y.dump(cfg, out)
    before = out.getvalue()
    after = migrate_text(before)
    new = yaml.safe_load(after)
    for path, value in WASP_NEW_KEYS.items():
        node = new
        for p in path.split('.'):
            node = node[p]
        assert node == value, path
    assert new['modules']['split_bams']['split_by']['external'] == EXTERNAL_DEFAULTS
    assert new == full
    # The comment lines after the tools (the next section's header) stay
    # after the added key
    tools = after.split('\n  tools:\n', 1)[1]
    assert tools.index('    wasp: wasp/2021-04') < tools.index('\n# ')
    assert migrate_text(after) == after


def test_new_layout_update_sample_names():
    """A WASP block from before 'sample_names' gets it after 'samples',
    and the text is otherwise as it was."""
    text = open(EXAMPLE).read()
    line = next(l for l in text.splitlines(keepends=True)
                if l.lstrip().startswith('sample_names:'))
    before = text.replace(line, '')
    after = migrate_text(before)
    assert after == text
    assert migrate_text(after) == after


def test_new_layout_update_mbv_samples():
    """An MBV block from before 'start: identify_swaps' gets 'samples'
    after 'fold_struct' and the ATAC options after the cDNA ones, and the text is otherwise as it was."""
    text = open(EXAMPLE).read()
    before = text
    for start in ('    samples: null  # start: identify_swaps', '    mbv_extra_opt_atac:'):
        line = next(l for l in text.splitlines(keepends=True) if l.startswith(start))
        before = before.replace(line, '')
    after = migrate_text(before)
    assert after == text
    assert migrate_text(after) == after


def test_new_layout_update_atac():
    """A config from before ATAC WASP: 'remap' and 'paired_end' move under
    'modules: wasp: rna' with their comments, 'atac' and 'split_bams:
    modalities' are added, and the rest of the text is as it was."""
    text = open(EXAMPLE).read()
    start = text.index("    rna:  #")
    end = text.index("    wasp_dir:", start)
    old_block = (
        "    remap:\n"
        "      genome: null  # STAR index; null: the aligner's reference (start: wasp: required)\n"
        "      gtf: null  # plain or .gz (unzipped for STAR, then removed); null: STARsolo's genome_pick gtf when the genome is the aligner's\n"
        "      extra_params: null\n"
        "    paired_end: false  # true for paired-end GEX reads; 10x 3': false\n")
    before = text[:start] + old_block + text[end:]
    line = next(l for l in before.splitlines(keepends=True)
                if l.lstrip().startswith('modalities:'))
    before = before.replace(line, '')
    after = migrate_text(before)
    assert after == text
    assert migrate_text(after) == after


def test_new_layout_update_min_barcode_fraction():
    """An external labels block from before 'min_barcode_fraction' gets it."""
    y = yaml_rt()
    cfg = y.load(open(EXAMPLE).read())
    del cfg['modules']['split_bams']['split_by']['external']['min_barcode_fraction']
    out = io.StringIO()
    y.dump(cfg, out)
    after = migrate_text(out.getvalue())
    new = yaml.safe_load(after)
    assert new['modules']['split_bams']['split_by']['external']['min_barcode_fraction'] == 0.02
    assert migrate_text(after) == after


def test_wasp_comments():
    """The WASP block's notes: the stats run at wasp_dir, the module's needs."""
    text = migrate_text(load(OLD_EXAMPLE))
    assert "wasp_dir: projdir/wasp_bams/  # outputs; stats of all batches: " \
           "snakemake wasp_stats --configfile <config>" in text
    assert "wasp: wasp/2021-04  # env module of WASP (sets WASP_HOME; its python has " \
           "pysam, PyTables)" in text


def test_new_layout_update_wasp_h5ad():
    """A WASP block from before the WASP counts of h5ads gets 'h5ad' after
    'work_dir', as in the example, and the text is otherwise as it was."""
    text = open(EXAMPLE).read()
    lines = text.splitlines(keepends=True)
    start = next(i for i, l in enumerate(lines) if l.startswith('    h5ad:'))
    end = start + 1
    while lines[end].startswith('      '):
        end += 1
    before = ''.join(lines[:start] + lines[end:])
    after = migrate_text(before)
    assert after == text
    assert migrate_text(after) == after
