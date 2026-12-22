"""build_file: the genome build's files come from the aligner's reference."""
import pathlib
import sys

import pytest
import yaml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from lib.aligner import build_file  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]


def cfg(aligner, star_pick=None, arc_ref=None, cr_ref=None):
    return {'workflow': {'aligner': aligner},
            'modules': {'STARsolo': {'genome_pick': star_pick or {}},
                        'cellranger_arc': {'ref': arc_ref or {}},
                        'cellranger': {'ref': cr_ref or {}}}}


STAR = {'genome': 'star38', 'gene_info_file': 'info38.txt', 'fasta': 'fa38', 'flat_ref': 'flat38'}
ARC44 = {'genome': 'arc44', 'gene_info_file': 'info44.csv', 'fasta': 'fa44', 'flat_ref': 'flat44'}


@pytest.mark.parametrize('key', ['gene_info_file', 'fasta', 'flat_ref'])
def test_starsolo_uses_genome_pick(key):
    assert build_file(cfg('STARsolo', STAR, ARC44), key) == STAR[key]


@pytest.mark.parametrize('key', ['gene_info_file', 'fasta', 'flat_ref'])
def test_cellranger_arc_uses_its_ref(key):
    assert build_file(cfg('cellranger_arc', STAR, ARC44), key) == ARC44[key]


def test_cellranger_uses_its_ref():
    assert build_file(cfg('cellranger', STAR, cr_ref=ARC44), 'gene_info_file') == 'info44.csv'


def test_ref_without_build_falls_back_to_genome_pick():
    assert build_file(cfg('cellranger_arc', STAR, {'genome': 'arc44'}), 'fasta') == 'fa38'


def test_missing_everywhere_names_the_ref():
    with pytest.raises(ValueError, match="modules: cellranger_arc: ref"):
        build_file(cfg('cellranger_arc', {}, {'genome': 'arc44'}), 'flat_ref')


def test_example_config_arc_refs_carry_their_build():
    refs = yaml.safe_load((ROOT / 'new_config.example.yaml').read_text())['references']
    builds = refs['genome_builds']
    arc = refs['cellranger_arc_genome_dir']
    for name, build in (('gencode44', 'gencode44'), ('gencode38', 'gencode38')):
        for key in ('gene_info_file', 'fasta', 'flat_ref', 'gtf'):
            assert arc[name][key] == builds[build][key]
