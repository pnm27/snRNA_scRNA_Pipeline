"""make_wasp_samples.py: a WASP samples table from per-donor bams (run
with pytest)."""

import os, subprocess, sys
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "helper_py_scripts", "make_wasp_samples.py")
sys.path.insert(0, os.path.join(REPO, "helper_py_scripts"))
sys.path.insert(0, REPO)
from make_wasp_samples import find_bams
from lib.wasp import read_samples_table
from lib import mbv

SPLIT = "split/final"
CDNA = SPLIT + "/Sample_{pool}-cDNA/{donor}.bam"
ATAC = SPLIT + "/ATAC/Sample_{pool}-cDNA/{donor}.bam"


def touch_bams(root, paths, index=True):
    for p in paths:
        full = root / p
        full.parent.mkdir(parents=True, exist_ok=True)
        full.touch()
        if index:
            (root / f"{p}.bai").touch()


def run(root, *args):
    return subprocess.run([sys.executable, SCRIPT, *args], cwd=root,
                          capture_output=True, text=True)


@pytest.fixture
def bams(tmp_path):
    touch_bams(tmp_path, [CDNA.format(pool=p, donor=d) for p, d in
                          (("P1", "D1"), ("P1", "D2"), ("P2", "D3"))])
    touch_bams(tmp_path, [ATAC.format(pool=p, donor=d) for p, d in
                          (("P1", "D1"), ("P1", "D2"), ("P2", "D4"))])
    return tmp_path


def test_find_bams(bams, monkeypatch):
    monkeypatch.chdir(bams)
    found = find_bams(CDNA)
    assert sorted(found) == [("P1", "D1"), ("P1", "D2"), ("P2", "D3")]
    # the cDNA pattern doesn't take the ATAC bams ('/' isn't in a wildcard)
    assert all("/ATAC/" not in b for b in found.values())


def test_pattern_needs_pool_and_donor(bams):
    out = run(bams, "--cDNA", SPLIT + "/{donor}.bam")
    assert out.returncode != 0 and "needs {pool}" in out.stderr


def test_table(bams):
    out = run(bams, "--cDNA", CDNA, "--ATAC", ATAC, "-o", "wasp_samples.tsv")
    assert out.returncode == 0, out.stderr
    lines = (bams / "wasp_samples.tsv").read_text().splitlines()
    assert lines[0] == "pool\tdonor\tmodality\tbam"
    assert lines[1:3] == [f"P1\tD1\tcDNA\t{CDNA.format(pool='P1', donor='D1')}",
                          f"P1\tD1\tATAC\t{ATAC.format(pool='P1', donor='D1')}"]
    assert "cDNA bam but no ATAC bam: P2 D3" in out.stderr
    assert "ATAC bam but no cDNA bam: P2 D4" in out.stderr
    # the pipeline reads it (start: wasp)
    table = read_samples_table(str(bams / "wasp_samples.tsv"), need_bam=True)
    assert set(table) == {("P1", "D1", "cDNA"), ("P1", "D2", "cDNA"), ("P2", "D3", "cDNA"),
                          ("P1", "D1", "ATAC"), ("P1", "D2", "ATAC"), ("P2", "D4", "ATAC")}


def test_no_index_skipped(bams):
    touch_bams(bams, [CDNA.format(pool="P2", donor="D5")], index=False)
    out = run(bams, "--cDNA", CDNA, "--ATAC", ATAC, "-o", "t.tsv")
    assert "no index" in out.stderr and "D5" not in (bams / "t.tsv").read_text()
    # skipped bams aren't in the one-modality warnings
    assert "P2 D5" not in out.stderr


def test_absolute(bams):
    run(bams, "--cDNA", CDNA, "-o", "t.tsv", "--absolute")
    rows = (bams / "t.tsv").read_text().splitlines()[1:]
    assert len(rows) == 3 and all(os.path.isabs(r.split("\t")[3]) for r in rows)


def test_no_match(bams):
    out = run(bams, "--ATAC", "nowhere/{pool}/{donor}.bam")
    assert out.returncode != 0 and "No ATAC bams match" in out.stderr


# --mbv: the samples table of 'workflow: start: identify_swaps' -----------------
ARC_GEX = "arc/{pool}/outs/gex_possorted_bam.bam"
ARC_ATAC = "arc/{pool}/outs/atac_possorted_bam.bam"


def test_mbv_table_without_donor(tmp_path):
    """Bams of cellranger-arc runs of one donor each: no {donor}, so no
    donor column, and the pipeline takes the pool as the donor."""
    touch_bams(tmp_path, [ARC_GEX.format(pool=p) for p in ("S1", "S2")])
    touch_bams(tmp_path, [ARC_ATAC.format(pool="S1")])
    out = run(tmp_path, "--mbv", "--cDNA", ARC_GEX, "--ATAC", ARC_ATAC)
    assert out.returncode == 0, out.stderr
    lines = (tmp_path / "mbv_samples.tsv").read_text().splitlines()
    assert lines == ["pool\tmodality\tbam",
                     f"S1\tcDNA\t{ARC_GEX.format(pool='S1')}",
                     f"S1\tATAC\t{ARC_ATAC.format(pool='S1')}",
                     f"S2\tcDNA\t{ARC_GEX.format(pool='S2')}"]
    assert "cDNA bam but no ATAC bam: S2" in out.stderr
    assert "3 bams, 2 donors, 2 pools" in out.stderr
    mbv._TABLES.clear()
    table = mbv.read_samples_table(str(tmp_path / "mbv_samples.tsv"), "{pool}_{donor}_{modality}")
    assert sorted(table) == ["S1_S1_ATAC", "S1_S1_cDNA", "S2_S2_cDNA"]


def test_mbv_table_with_donor(bams):
    """Per-donor bams: as the WASP table, which the MBV stage reads too."""
    out = run(bams, "--mbv", "--cDNA", CDNA, "-o", "m.tsv")
    assert out.returncode == 0, out.stderr
    assert (bams / "m.tsv").read_text().splitlines()[0] == "pool\tdonor\tmodality\tbam"
    mbv._TABLES.clear()
    table = mbv.read_samples_table(str(bams / "m.tsv"), "{pool}_{donor}_{modality}")
    assert sorted(table) == ["P1_D1_cDNA", "P1_D2_cDNA", "P2_D3_cDNA"]


def test_donor_needed_without_mbv(tmp_path):
    touch_bams(tmp_path, [ARC_GEX.format(pool="S1")])
    out = run(tmp_path, "--cDNA", ARC_GEX)
    assert out.returncode != 0 and "needs {donor}" in out.stderr


def test_repeated_wildcard(tmp_path, monkeypatch):
    """STARsolo's bams have the pool twice in their path."""
    pattern = "bams/Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam"
    touch_bams(tmp_path, [pattern.format(pool="P1"),
                          "bams/Sample_P2-cDNA/P9-cDNA_Aligned.sortedByCoord.out.bam"])
    monkeypatch.chdir(tmp_path)
    assert list(find_bams(pattern, need_donor=False)) == [("P1", "")]
