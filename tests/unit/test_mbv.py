"""QTLtools-mbv on existing bams ('workflow: start: identify_swaps'): the
samples table (lib/mbv.py) and its config (schema,
schema/identify_swaps_defaults.yaml). Needs jsonschema and pyyaml."""

import copy, os, sys
from types import SimpleNamespace
import pytest
import yaml

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, REPO)
from lib import mbv
from lib.config_check import config_problems
from lib.config_defaults import fill_defaults, merge
from lib.io import get_bam_inputs

SCHEMA = yaml.safe_load(open(os.path.join(REPO, "schema", "config.schema.yaml")))
FOLD = "{pool}_{donor}_{modality}"

MINIMAL = {
    'workflow': {'start': 'identify_swaps', 'until': 'identify_swaps'},
    'modules': {'identify_swaps': {'samples': 'mbv_samples.tsv', 'ref_vcf': 'gt.vcf.gz'}},
}


def table(tmp_path, text, name="samples.tsv"):
    mbv._TABLES.clear()
    p = tmp_path / name
    p.write_text(text)
    return str(p)


# Samples table ---------------------------------------------------------------

def test_defaults_of_optional_columns(tmp_path):
    """No donor: the pool; no modality: cDNA; no bai: <bam>.bai."""
    t = mbv.read_samples_table(table(tmp_path, "pool\tbam\nP1\ta/P1.bam\n"), FOLD)
    assert t == {'P1_P1_cDNA': {'pool': 'P1', 'donor': 'P1', 'modality': 'cDNA',
                                'bam': 'a/P1.bam', 'bai': 'a/P1.bam.bai'}}


def test_multiome_rows_and_csv(tmp_path):
    path = table(tmp_path, "pool,donor,modality,bam,bai\n"
                           "P1,D1,cdna,gex.bam,\nP1,D1,ATAC,atac.bam,atac.bai\n", "s.csv")
    t = mbv.read_samples_table(path, FOLD)
    assert sorted(t) == ['P1_D1_ATAC', 'P1_D1_cDNA']
    assert t['P1_D1_ATAC']['bai'] == 'atac.bai' and t['P1_D1_cDNA']['bai'] == 'gex.bam.bai'


@pytest.mark.parametrize("text, error", [
    ("pool\tdonor\nP1\tD1\n", "missing: bam"),
    ("pool\tbam\n", "one row per bam"),
    ("pool\tbam\nP1\t\n", "line 2: empty pool or bam"),
    ("pool\tdonor\tbam\nP1\ta/b\tx.bam\n", "can't contain '/'"),
    ("pool\tmodality\tbam\nP1\tHTO\tx.bam\n", "Unknown modality 'HTO'"),
    ("pool\tbam\nP1\tx.bam\nP1\ty.bam\n", "line 3: P1 P1 cDNA has the output of an earlier row"),
    # Two rows whose names are the same file
    ("pool\tdonor\tbam\nA_B\tC\tx.bam\nA\tB_C\ty.bam\n", "has the output of an earlier row"),
])
def test_table_errors(tmp_path, text, error):
    with pytest.raises(ValueError, match=error):
        mbv.read_samples_table(table(tmp_path, text), FOLD)


def test_missing_bams(tmp_path):
    (tmp_path / "P1.bam").write_text("")
    path = table(tmp_path, f"pool\tbam\nP1\t{tmp_path}/P1.bam\nP2\t{tmp_path}/P2.bam\n")
    assert mbv.missing_bams(mbv.read_samples_table(path, FOLD)) == [
        f"P1 P1 cDNA: no bai {tmp_path}/P1.bam.bai",
        f"P2 P2 cDNA: no bam {tmp_path}/P2.bam",
        f"P2 P2 cDNA: no bai {tmp_path}/P2.bam.bai",
    ]


def test_bam_found_by_output_name(tmp_path):
    """A pool with the '_' of fold_struct: however the rule's wildcards cut
    the output's name, its row is found."""
    path = table(tmp_path, "pool\tdonor\tbam\nP_1\tD_2\tx.bam\nP2\tD1\ty.bam\n")
    config = merge(MINIMAL, {'modules': {'identify_swaps': {'samples': path, 'fold_struct': FOLD}}})
    for pool, donor in (('P_1', 'D_2'), ('P', '1_D_2'), ('P_1_D', '2')):
        wc = SimpleNamespace(items=lambda p=pool, d=donor: [('pool', p), ('donor', d), ('modality', 'cDNA')])
        assert get_bam_inputs(wc, config) == 'x.bam'
    wc = SimpleNamespace(items=lambda: [('pool', 'P3'), ('donor', 'D1'), ('modality', 'cDNA')])
    with pytest.raises(ValueError, match="No row of the MBV samples table"):
        get_bam_inputs(wc, config)


def test_extra_opt_per_modality():
    """ATAC bams have their own options (bwa's MAPQ is 60 at most)."""
    config = fill_defaults(copy.deepcopy(MINIMAL))
    assert mbv.extra_opt(config, 'cDNA') == mbv.extra_opt(config, None) == "--filter-mapping-quality 150"
    assert mbv.extra_opt(config, 'ATAC') == "--filter-mapping-quality 30"
    none = merge(config, {'modules': {'identify_swaps': {
        'mbv_extra_opt': None, 'mbv_extra_opt_atac': None}}})
    assert mbv.extra_opt(none, 'cDNA') == mbv.extra_opt(none, 'atac') == ''
    # A config from before the ATAC options: the schema's default
    assert SCHEMA['properties']['modules']['properties']['identify_swaps']['properties'][
        'mbv_extra_opt_atac']['default'] == "--filter-mapping-quality 30"


# Config ----------------------------------------------------------------------

def test_minimal_config_is_valid():
    config = fill_defaults(copy.deepcopy(MINIMAL))
    assert config_problems(config, SCHEMA) == ([], [])
    assert config['experiment']['demultiplexing']['method'] is None
    assert config['modules']['identify_swaps']['mbv_out_dir'] == 'projdir/qtltools_mbv/'
    assert mbv.starts_at_mbv(config)


@pytest.mark.parametrize("over", [
    {'workflow': {'until': 'split_bams'}},
    {'modules': {'identify_swaps': {'samples': None}}},
])
def test_needs_until_and_samples(over):
    config = fill_defaults(merge(MINIMAL, over))
    errors, _ = config_problems(config, SCHEMA)
    assert any("start: identify_swaps runs QTLtools-mbv" in e for e in errors)


def test_no_samples_table():
    with pytest.raises(ValueError, match="modules: identify_swaps: samples"):
        mbv.samples_table({'modules': {'identify_swaps': {'samples': None}}})
