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


def test_wasp_table_one_donor_per_pool(tmp_path):
    """Libraries that aren't multiplexed (cellranger-arc of one donor each):
    no {donor}, so the donor is the pool, as the WASP table needs a donor."""
    touch_bams(tmp_path, [ARC_GEX.format(pool=p) for p in ("S1", "S2")])
    touch_bams(tmp_path, [ARC_ATAC.format(pool="S1")])
    out = run(tmp_path, "--cDNA", ARC_GEX, "--ATAC", ARC_ATAC)
    assert out.returncode == 0, out.stderr
    lines = (tmp_path / "wasp_samples.tsv").read_text().splitlines()
    assert lines == ["pool\tdonor\tmodality\tbam",
                     f"S1\tS1\tcDNA\t{ARC_GEX.format(pool='S1')}",
                     f"S1\tS1\tATAC\t{ARC_ATAC.format(pool='S1')}",
                     f"S2\tS2\tcDNA\t{ARC_GEX.format(pool='S2')}"]
    assert "--cDNA: no {donor}: one donor per pool" in out.stderr
    assert "cDNA bam but no ATAC bam: S2 S2" in out.stderr
    assert "3 bams, 2 donors, 2 pools" in out.stderr
    # The pipeline reads it; the genotype IDs from the sample names table
    names = tmp_path / "names.tsv"
    names.write_text("pool\tvcfID\nS1\tG1\n")
    table = read_samples_table(str(tmp_path / "wasp_samples.tsv"), need_bam=True,
                               names=str(names))
    assert {k: v["samples"] for k, v in table.items()} == {
        ("S1", "S1", "cDNA"): ["G1"], ("S1", "S1", "ATAC"): ["G1"],
        ("S2", "S2", "cDNA"): ["S2"]}


def test_wasp_table_starsolo_bams(tmp_path):
    """STARsolo's bams of libraries of one donor each (the pool twice)."""
    pattern = "STARsolo/Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam"
    touch_bams(tmp_path, [pattern.format(pool="P1")])
    out = run(tmp_path, "--cDNA", pattern)
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "wasp_samples.tsv").read_text().splitlines()[1] == \
        f"P1\tP1\tcDNA\t{pattern.format(pool='P1')}"


def test_repeated_wildcard(tmp_path, monkeypatch):
    """STARsolo's bams have the pool twice in their path."""
    pattern = "bams/Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam"
    touch_bams(tmp_path, [pattern.format(pool="P1"),
                          "bams/Sample_P2-cDNA/P9-cDNA_Aligned.sortedByCoord.out.bam"])
    monkeypatch.chdir(tmp_path)
    assert list(find_bams(pattern, need_donor=False)) == [("P1", "")]


# --unfinished: the rows of a samples table that aren't WASP-filtered yet --
def touch_stats(root, done):
    for modality, pool, final in done:
        f = root / "wasp_bams" / modality / pool / "stats" / f"{final}.wasp_stats.tsv"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.touch()


def unfinished(root, table, *args):
    out = run(root, "--unfinished", table, "--wasp_dir", "wasp_bams/", "-o", "rest.tsv", *args)
    assert out.returncode == 0, out.stderr
    return (root / "rest.tsv").read_text().splitlines(), out.stderr


def test_unfinished_rows(tmp_path):
    """A row is finished by its own modality's stats file, named by the
    final donor; the rows left are written as they were."""
    (tmp_path / "s.tsv").write_text(
        "pool\tdonor\tmodality\tbam\tfinal_donor\tvcfID\n"
        "P1\tD1\tcDNA\ta.bam\t\tG1\n"
        "P1\tD1\tATAC\tb.bam\t\tG1\n"
        "P1\tD2\tcDNA\tc.bam\tF2\tG2;G2b\n"
        "P1\tD2\tATAC\td.bam\tF2\tG2;G2b\n"
        "P2\tD3\tcDNA\te.bam\t\tG3\n")
    # D2's stats under its donor name aren't its final donor's
    touch_stats(tmp_path, [("cDNA", "P1", "D1"), ("ATAC", "P1", "F2"),
                           ("cDNA", "P1", "D2"), ("cDNA", "P2", "D3")])
    lines, err = unfinished(tmp_path, "s.tsv")
    assert lines == ["pool\tdonor\tmodality\tbam\tfinal_donor\tvcfID",
                     "P1\tD1\tATAC\tb.bam\t\tG1",
                     "P1\tD2\tcDNA\tc.bam\tF2\tG2;G2b"]
    assert "2 of 5 rows left (3 finished" in err
    # the rows left are a samples table
    assert len(read_samples_table(str(tmp_path / "rest.tsv"), need_bam=True)) == 2


def test_unfinished_no_modality(tmp_path):
    """No modality: cDNA with a bam column; without one, every modality
    that has a folder in the wasp_dir."""
    touch_stats(tmp_path, [("cDNA", "P1", "D1"), ("cDNA", "P1", "D2"), ("ATAC", "P1", "D1")])
    (tmp_path / "bam.tsv").write_text("pool\tdonor\tbam\nP1\tD1\ta.bam\nP1\tD2\tb.bam\nP1\tD3\tc.bam\n")
    lines, _ = unfinished(tmp_path, "bam.tsv")
    assert lines[1:] == ["P1\tD3\tc.bam"]
    (tmp_path / "split.tsv").write_text("pool\tdonor\nP1\tD1\nP1\tD2\n")
    lines, _ = unfinished(tmp_path, "split.tsv")
    assert lines[1:] == ["P1\tD2"]   # no ATAC stats


def test_unfinished_names_and_csv(tmp_path):
    """The final donor of the sample names table; a .csv table."""
    (tmp_path / "s.csv").write_text("pool,donor,bam\nP1,D1,a.bam\nP1,D2,b.bam\n")
    (tmp_path / "names.tsv").write_text("pool\tdonor\tfinal_donor\tvcfID\nP1\tD1\tF1\tG1\nP1\tD2\tF2\tG2\n")
    touch_stats(tmp_path, [("cDNA", "P1", "F1"), ("cDNA", "P1", "D2")])
    out = run(tmp_path, "--unfinished", "s.csv", "--wasp_dir", "wasp_bams", "--names", "names.tsv",
              "-o", "rest.csv")
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "rest.csv").read_text().splitlines() == ["pool,donor,bam", "P1,D2,b.bam"]


def test_unfinished_errors(tmp_path):
    (tmp_path / "s.tsv").write_text("pool\tdonor\tbam\nP1\tD1\ta.bam\n")
    out = run(tmp_path, "--unfinished", "s.tsv")
    assert out.returncode != 0 and "needs --wasp_dir" in out.stderr
    out = run(tmp_path, "--unfinished", "s.tsv", "--wasp_dir", "nowhere/")
    assert out.returncode != 0 and "isn't a folder" in out.stderr
    (tmp_path / "wasp_bams").mkdir()
    out = run(tmp_path, "--unfinished", "s.tsv", "--wasp_dir", "wasp_bams", "-o", "s.tsv")
    assert out.returncode != 0 and "the table itself" in out.stderr
    out = run(tmp_path, "--unfinished", "s.tsv", "--wasp_dir", "wasp_bams", "--cDNA", "x/{pool}/{donor}.bam")
    assert out.returncode != 0 and "reads a table" in out.stderr
    (tmp_path / "bad.tsv").write_text("pool\tbam\nP1\ta.bam\n")
    out = run(tmp_path, "--unfinished", "bad.tsv", "--wasp_dir", "wasp_bams")
    assert out.returncode != 0 and "missing: donor" in out.stderr
