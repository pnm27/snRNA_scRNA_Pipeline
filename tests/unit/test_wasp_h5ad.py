"""WASP counts of h5ads: the input table (lib/wasp_h5ad.py), its helper
(make_wasp_h5ad_table.py) and wasp_correct_h5ad.py on small bams (run with
pytest; the last ones need pysam and anndata)."""

import gzip, os, subprocess, sys
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "helper_py_scripts", "wasp_correct_h5ad.py")
TABLE_SCRIPT = os.path.join(REPO, "helper_py_scripts", "make_wasp_h5ad_table.py")
sys.path.insert(0, REPO)
from lib.wasp_h5ad import read_table, h5ad_config, out_paths, DEFAULTS


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return str(path)


def tsv(*rows):
    return "".join("\t".join(r) + "\n" for r in rows)


# ── the input table ──────────────────────────────────────────────────────────

def test_table_one_h5ad_per_pool_and_donor_rows(tmp_path):
    t = write(tmp_path / "t.tsv", tsv(
        ("h5ad", "before_bam", "after_bam", "obs:Donor"),
        ("h/P1.h5ad", "b/D1.bam", "a/D1.after_wasp.bam", "D1"),
        ("h/P1.h5ad", "b/D2.bam", "a/D2.after_wasp.bam", "D2"),
        ("h/P2.h5ad", "b/P2.bam", "a/P2.after_wasp.bam", ""),
    ))
    table = read_table(t)
    assert list(table) == ["P1", "P2"]
    assert [r["obs"] for r in table["P1"]["rows"]] == [{"Donor": "D1"}, {"Donor": "D2"}]
    assert table["P2"]["rows"][0]["obs"] == {}


@pytest.mark.parametrize("rows, message", [
    ([("h5ad", "before_bam")], "no column after_bam"),
    ([("h5ad", "before_bam", "after_bam", "Donor"), ("x.h5ad", "b", "a", "D1")],
     "obs:<column>"),
    ([("h5ad", "before_bam", "after_bam"), ("x.h5ad", "", "a")], "empty before_bam"),
    ([("h5ad", "before_bam", "after_bam", "name"), ("x.h5ad", "b", "a", "N"),
      ("y.h5ad", "b2", "a2", "N")], "different names"),
    ([("h5ad", "before_bam", "after_bam", "obs:D"), ("x.h5ad", "b", "a", "D1"),
      ("x.h5ad", "b2", "a2", "D1")], "the same cells"),
    ([("h5ad", "before_bam", "after_bam", "obs:D"), ("x.h5ad", "b", "a", "D1"),
      ("x.h5ad", "b2", "a2", "")], "takes every cell"),
    ([("h5ad", "before_bam", "after_bam", "aligner"), ("x.h5ad", "b", "a", "kallisto")],
     "isn't one of"),
    ([("h5ad", "before_bam", "after_bam", "aligner", "obs:D"),
      ("x.h5ad", "b", "a", "STARsolo", "D1"), ("x.h5ad", "b2", "a2", "cellranger", "D2")],
     "one per h5ad"),
])
def test_table_problems(tmp_path, rows, message):
    with pytest.raises(ValueError, match=message):
        read_table(write(tmp_path / "t.tsv", tsv(*rows)))


def test_config_defaults_and_paths():
    cfg = {'modules': {'wasp': {'h5ad': {'out_dir': 'out', 'check_cells': 5}}}}
    c = h5ad_config(cfg)
    assert c['check_cells'] == 5 and c['counts_layer'] == DEFAULTS['counts_layer']
    assert out_paths(cfg, 'P1')['h5ad'] == 'out/P1.wasp.h5ad'
    assert h5ad_config({})['table'] is None


# ── make_wasp_h5ad_table.py ──────────────────────────────────────────────────

def run_table(root, *args):
    return subprocess.run([sys.executable, TABLE_SCRIPT, *args], cwd=root,
                          capture_output=True, text=True)


def test_helper_not_multiplexed(tmp_path):
    for p in ("S1", "S2"):
        write(tmp_path / f"h/{p}.h5ad", "")
        write(tmp_path / f"star/{p}/Aligned.bam", "")
    write(tmp_path / "wasp/cDNA/S1/S1.after_wasp.bam", "")  # S2: not WASP-filtered yet
    r = run_table(tmp_path, "--h5ad", "h/{pool}.h5ad", "--before", "star/{pool}/Aligned.bam",
                  "--wasp_dir", "wasp/", "-o", "t.tsv")
    assert r.returncode == 0, r.stderr
    assert "S2: no WASP bam" in r.stderr
    table = read_table(str(tmp_path / "t.tsv"))
    assert list(table) == ["S1"]
    assert table["S1"]["rows"] == [{"line": 2, "before_bam": "star/S1/Aligned.bam",
                                    "after_bam": "wasp/cDNA/S1/S1.after_wasp.bam", "obs": {}}]


def test_helper_pools_split_bams(tmp_path):
    write(tmp_path / "h/P1.h5ad", "")
    for d in ("D1", "D2"):
        write(tmp_path / f"split/P1/{d}.bam", "")
    write(tmp_path / "wasp/cDNA/P1/D1.after_wasp.bam", "")
    write(tmp_path / "wasp/cDNA/P1/D2_renamed.after_wasp.bam", "")
    r = run_table(tmp_path, "--h5ad", "h/{pool}.h5ad", "--before", "split/{pool}/{donor}.bam",
                  "--wasp_dir", "wasp", "--donor_column", "Donor", "--aligner", "STARsolo",
                  "-o", "t.tsv")
    assert r.returncode == 0, r.stderr
    assert "P1 D2: no WASP bam" in r.stderr and "renamed by the swap correction" in r.stderr
    entry = read_table(str(tmp_path / "t.tsv"))["P1"]
    assert entry["aligner"] == "STARsolo"
    assert [r["obs"] for r in entry["rows"]] == [{"Donor": "D1"}]


def test_helper_needs_donor_column_and_pool_column(tmp_path):
    write(tmp_path / "all.h5ad", "")
    for p in ("P1", "P2"):
        write(tmp_path / f"split/{p}/D1.bam", "")
    r = run_table(tmp_path, "--h5ad", "all.h5ad", "--before", "split/{pool}/{donor}.bam",
                  "--wasp_dir", "w")
    assert r.returncode != 0 and "--donor_column" in r.stderr
    r = run_table(tmp_path, "--h5ad", "all.h5ad", "--before", "split/{pool}/{donor}.bam",
                  "--wasp_dir", "w", "--donor_column", "Donor")
    assert r.returncode != 0 and "--pool_column" in r.stderr


# ── wasp_correct_h5ad.py on small bams ───────────────────────────────────────

GENES = ["ENSG01", "ENSG02", "ENSG03"]


def make_bam(path, reads, sort=True):
    """reads: (name, chrom, pos, tags dict[, mapq])."""
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chr2", "LN": 100000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, chrom, pos, tags, *mapq in sorted(reads, key=lambda r: (r[1], r[2])) \
                if sort else reads:
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.reference_id, a.reference_start = name, chrom, pos
            a.query_sequence, a.query_qualities = "A" * 10, pysam.qualitystring_to_array("I" * 10)
            a.cigartuples, a.flag = [(0, 10)], 0
            a.mapping_quality = mapq[0] if mapq else 255
            a.set_tags(list(tags.items()))
            out.write(a)
    return str(path)


def read(name, chrom, pos, cb, ub, gx, xf=None, mapq=255):
    tags = {"CB": cb, "UB": ub, "GX": gx}
    if xf is not None:
        tags["xf"] = xf
    return (name, chrom, pos, tags, mapq)


def make_h5ad(path, obs_names, counts, obs=None, var_names=GENES, feature_types=None):
    anndata = pytest.importorskip("anndata")
    import numpy as np, pandas as pd, scipy.sparse as sp
    m = sp.csr_matrix(np.asarray(counts, dtype=np.float32))
    var = {"gene_ids": var_names}
    if feature_types:
        var["feature_types"] = feature_types
    ad = anndata.AnnData(X=m.copy(), obs=pd.DataFrame(obs or {}, index=obs_names),
                         var=pd.DataFrame(var, index=[f"G{i}" for i in range(len(var_names))]))
    ad.layers["counts"] = m
    ad.write_h5ad(str(path))
    return str(path)


def run_correct(tmp_path, table_rows, *extra):
    pytest.importorskip("pysam")
    pytest.importorskip("anndata")
    t = write(tmp_path / "t.tsv", tsv(*table_rows))
    out = tmp_path / "out" / "x.wasp.h5ad"
    r = subprocess.run([sys.executable, SCRIPT, "--table", t, "-o", str(out),
                        "--stats", str(tmp_path / "out/stats.tsv"),
                        "--removed", str(tmp_path / "out/removed.tsv.gz"), *extra],
                       capture_output=True, text=True)
    return r, out


def starsolo_bams(tmp_path, cb_a="AAAACCCCGGGG", cb_b="TTTTGGGGCCCC", prefix=""):
    """Before: cell A gene 0 UMI u1 (2 reads, WASP removes one), u2 (1 read,
    removed), gene 1 UMI u3 (kept); cell B gene 1 u4 (removed), gene 2 u5
    (kept); a read with no gene (removed). After: the kept reads."""
    kept = [read("r1", 0, 100, cb_a, "u1", "ENSG01"), read("r4", 0, 300, cb_a, "u3", "ENSG02"),
            read("r6", 1, 50, cb_b, "u5", "ENSG03"), read("r8", 1, 70, cb_a, "u3", "ENSG02")]
    gone = [read("r2", 0, 100, cb_a, "u1", "ENSG01"), read("r3", 0, 200, cb_a, "u2", "ENSG01"),
            read("r5", 1, 40, cb_b, "u4", "ENSG02"), read("r7", 1, 60, cb_b, "u9", "-")]
    before = make_bam(tmp_path / f"{prefix}before.bam", kept + gone)
    after = make_bam(tmp_path / f"{prefix}after.bam", kept)
    return before, after


def test_starsolo_individual(tmp_path):
    anndata = pytest.importorskip("anndata")
    pytest.importorskip("pysam")
    import numpy as np
    before, after = starsolo_bams(tmp_path)
    # obs names with the -1 suffix: matched on the sequence
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG-1", "TTTTGGGGCCCC-1"],
                     [[2, 1, 0], [0, 1, 1]])
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, before, after)],
                         "--aligner", "STARsolo")
    assert r.returncode == 0, r.stderr
    ad = anndata.read_h5ad(out)
    np.testing.assert_array_equal(ad.layers["wasp_counts"].toarray(), [[1, 1, 0], [0, 0, 1]])
    np.testing.assert_array_equal(ad.layers["counts"].toarray(), [[2, 1, 0], [0, 1, 1]])
    assert list(ad.obs["wasp_removed_umis"]) == [1, 1]
    assert ad.obs["wasp_corrected"].all()
    stats = ad.uns["wasp_correction"]["stats"]
    assert stats["removed_reads"][0] == "4" and stats["removed_umis"][0] == "2"
    assert stats["check_r"][0] == "1.0"
    with gzip.open(tmp_path / "out/removed.tsv.gz", "rt") as f:
        assert f.read().splitlines()[1:] == ["AAAACCCCGGGG-1\tENSG01\t1",
                                             "TTTTGGGGCCCC-1\tENSG02\t1"]


def test_nothing_removed_writes_zeros(tmp_path):
    """A donor WASP removed nothing of (e.g. its genotype ID not in the
    genotypes): its counts stay, and the stats say 0, not empty."""
    anndata = pytest.importorskip("anndata")
    pytest.importorskip("pysam")
    import csv
    import numpy as np
    before, _ = starsolo_bams(tmp_path)
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG", "TTTTGGGGCCCC"],
                     [[2, 1, 0], [0, 1, 1]])
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, before, before)],
                         "--aligner", "STARsolo")
    assert r.returncode == 0, r.stderr
    np.testing.assert_array_equal(anndata.read_h5ad(out).layers["wasp_counts"].toarray(),
                                  [[2, 1, 0], [0, 1, 1]])
    with open(tmp_path / "out/stats.tsv", newline="") as f:
        row = next(csv.DictReader(f, delimiter="\t"))
    for c in ("removed_reads", "removed_counted_reads", "candidate_umis", "removed_umis",
              "subtracted_umis"):
        assert row[c] == "0", (c, row[c])


def test_pool_rows_by_donor(tmp_path):
    anndata = pytest.importorskip("anndata")
    pytest.importorskip("pysam")
    import numpy as np
    b1, a1 = starsolo_bams(tmp_path, prefix="D1_")
    # donor 2: same barcodes as donor 1 in another library would clash; here other cells
    b2, a2 = starsolo_bams(tmp_path, cb_a="ACACACACACAC", cb_b="GTGTGTGTGTGT", prefix="D2_")
    h5ad = make_h5ad(tmp_path / "x.h5ad",
                     ["P1_AAAACCCCGGGG-1", "P1_TTTTGGGGCCCC-1", "P1_ACACACACACAC-1",
                      "P1_GTGTGTGTGTGT-1", "P1_CCCCCCCCCCCC-1"],
                     [[2, 1, 0], [0, 1, 1], [2, 1, 0], [0, 1, 1], [5, 5, 5]],
                     obs={"Donor": ["D1", "D1", "D2", "D2", "doublet"]})
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam", "obs:Donor"),
                                    (h5ad, b1, a1, "D1"), (h5ad, b2, a2, "D2")],
                         "--aligner", "STARsolo", "--threads", "2")
    assert r.returncode == 0, r.stderr
    ad = anndata.read_h5ad(out)
    np.testing.assert_array_equal(ad.layers["wasp_counts"].toarray(),
                                  [[1, 1, 0], [0, 0, 1], [1, 1, 0], [0, 0, 1], [5, 5, 5]])
    assert list(ad.obs["wasp_corrected"]) == [True] * 4 + [False]


def test_wrong_before_bam_stops(tmp_path):
    before, after = starsolo_bams(tmp_path)
    other = make_bam(tmp_path / "other.bam", [read("r1", 0, 100, "AAAACCCCGGGG", "u1", "ENSG01")])
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG"], [[2, 1, 0]])
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, other, after)],
                         "--aligner", "STARsolo")
    assert r.returncode != 0 and "isn't the bam WASP read" in r.stderr
    assert not out.exists()


def test_check_stops_on_other_counts(tmp_path):
    before, after = starsolo_bams(tmp_path)
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG", "TTTTGGGGCCCC"],
                     [[0, 0, 9], [9, 0, 0]])
    rows = [("h5ad", "before_bam", "after_bam"), (h5ad, before, after)]
    r, out = run_correct(tmp_path, rows, "--aligner", "STARsolo")
    assert r.returncode != 0 and "check's correlation" in r.stderr and not out.exists()
    assert (tmp_path / "out/stats.tsv").exists()
    r, out = run_correct(tmp_path, rows, "--aligner", "STARsolo", "--min_check_r", "0")
    assert r.returncode == 0, r.stderr


def test_check_skips_the_peaks(tmp_path):
    """cellranger-arc h5ads also have the Peaks: the check is of the Gene
    Expression features only (else the ratio is the genes' share)."""
    anndata = pytest.importorskip("anndata")
    pytest.importorskip("pysam")
    before, after = starsolo_bams(tmp_path)
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG-1", "TTTTGGGGCCCC-1"],
                     [[2, 1, 0, 40, 7], [0, 1, 1, 3, 50]],
                     var_names=GENES + ["chr1:100-600", "chr2:10-900"],
                     feature_types=["Gene Expression"] * 3 + ["Peaks"] * 2)
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, before, after)],
                         "--aligner", "STARsolo")
    assert r.returncode == 0, r.stderr
    stats = anndata.read_h5ad(out).uns["wasp_correction"]["stats"]
    assert stats["check_r"][0] == "1.0" and stats["check_ratio"][0] == "1.0"
    assert stats["check_h5ad_umis"][0] == "5"


def test_cellranger_counts_only_counted_umis(tmp_path):
    anndata = pytest.importorskip("anndata")
    pytest.importorskip("pysam")
    import numpy as np
    cb = "AAAACCCCGGGG-1"
    kept = [read("r1", 0, 100, cb, "u1", "ENSG01", xf=25)]
    gone = [read("r2", 0, 200, cb, "u2", "ENSG01", xf=25),  # counted UMI: removed
            read("r3", 0, 210, cb, "u3", "ENSG02", xf=17),  # never counted (no bit 8)
            read("r4", 0, 220, cb, "u4", "ENSG02", xf=0)]   # not confidently mapped
    before = make_bam(tmp_path / "b.bam", kept + gone)
    after = make_bam(tmp_path / "a.bam", kept)
    h5ad = make_h5ad(tmp_path / "x.h5ad", [cb], [[2, 0, 0]])
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam", "aligner"),
                                    (h5ad, before, after, "cellranger_arc")],
                         "--check_cells", "0")
    assert r.returncode == 0, r.stderr
    np.testing.assert_array_equal(anndata.read_h5ad(out).layers["wasp_counts"].toarray(),
                                  [[1, 0, 0]])


def test_raw_counts_and_gene_versions(tmp_path):
    anndata = pytest.importorskip("anndata")
    pytest.importorskip("pysam")
    import numpy as np, pandas as pd, scipy.sparse as sp
    before, after = starsolo_bams(tmp_path)
    full = anndata.AnnData(
        X=sp.csr_matrix(np.array([[2, 1, 0], [0, 1, 1]], dtype=np.float32)),
        obs=pd.DataFrame(index=["AAAACCCCGGGG", "TTTTGGGGCCCC"]),
        var=pd.DataFrame({"gene_ids": ["ENSG01.3", "ENSG02.1", "ENSG03.7"]},
                         index=["A", "B", "C"]))
    full.raw = full
    sub = full[:, ["B", "C"]].copy()  # e.g. after gene filtering; raw keeps all
    sub.X = sp.csr_matrix(np.ones((2, 2), dtype=np.float32) * 0.5)
    sub.write_h5ad(tmp_path / "x.h5ad")
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"),
                                    (str(tmp_path / "x.h5ad"), before, after)],
                         "--aligner", "STARsolo", "--counts_layer", "raw")
    assert r.returncode == 0, r.stderr
    ad = anndata.read_h5ad(out)
    np.testing.assert_array_equal(ad.layers["wasp_counts"].toarray(), [[1, 0], [0, 1]])
    assert list(ad.obs["wasp_removed_umis"]) == [1, 1]  # gene A counted too


def test_cell_wasp_never_read_stops(tmp_path):
    """A before bam with reads of a row's cell that WASP never read (e.g. the
    cell went to this donor in another demultiplexing version) stops the job."""
    pytest.importorskip("anndata")
    before, after = starsolo_bams(tmp_path)
    extra = [read(f"x{i}", 0, 1000 + i, "GGGGAAAATTTT", f"v{i}", "ENSG01") for i in range(10)]
    import pysam
    kept = [r for r in pysam.AlignmentFile(before)]
    wider = make_bam(tmp_path / "wider.bam",
                     [(r.query_name, r.reference_id, r.reference_start, dict(r.get_tags()))
                      for r in kept] + extra)
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG", "TTTTGGGGCCCC", "GGGGAAAATTTT"],
                     [[2, 1, 0], [0, 1, 1], [10, 0, 0]])
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, wider, after)],
                         "--aligner", "STARsolo")
    assert r.returncode != 0 and "WASP didn't read them" in r.stderr and "GGGGAAAATTTT" in r.stderr


def test_other_cells_of_a_wider_bam_are_ignored(tmp_path):
    """Reads of cells that aren't the row's (e.g. the pool's bam as the
    before bam of one donor) don't change anything."""
    anndata = pytest.importorskip("anndata")
    import numpy as np, pysam
    before, after = starsolo_bams(tmp_path)
    other = [read(f"o{i}", 0, 2000 + i, "CATCATCATCAT", f"w{i}", "ENSG02") for i in range(20)]
    wider = make_bam(tmp_path / "pool.bam",
                     [(r.query_name, r.reference_id, r.reference_start, dict(r.get_tags()))
                      for r in pysam.AlignmentFile(before)] + other)
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG", "TTTTGGGGCCCC"], [[2, 1, 0], [0, 1, 1]])
    r, out = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, wider, after)],
                         "--aligner", "STARsolo")
    assert r.returncode == 0, r.stderr
    np.testing.assert_array_equal(anndata.read_h5ad(out).layers["wasp_counts"].toarray(),
                                  [[1, 1, 0], [0, 0, 1]])


# ── genes from the GTF (gene_source gtf) ─────────────────────────────────────

GTF = tsv(
    # ENSG01 (+): exons 51-60 and 401-500, so its span has an intron
    ("1", "x", "exon", "51", "60", ".", "+", ".", 'gene_id "ENSG01.2"; transcript_id "T1";'),
    ("1", "x", "exon", "401", "500", ".", "+", ".", 'gene_id "ENSG01.2"; transcript_id "T1";'),
    # ENSG02 (-) overlaps ENSG01's intron on the other strand
    ("1", "x", "exon", "291", "350", ".", "-", ".", 'gene_id "ENSG02.1"; transcript_id "T2";'),
    ("2", "x", "exon", "41", "200", ".", "+", ".", 'gene_id "ENSG03.5"; transcript_id "T3";'),
)


def gtf_bams(tmp_path):
    """No read has a GX (intronic, as STARsolo's Gene leaves them). Cell A:
    u1 in ENSG01's intron (removed), u2 too (kept), u3 where ENSG01 (+) and
    ENSG02 (-) overlap (removed); cell B: u4 in ENSG03, one read removed and
    one kept."""
    a, b = "AAAACCCCGGGG", "TTTTGGGGCCCC"
    kept = [read("r2", 0, 210, a, "u2", "-"), read("r5", 1, 60, b, "u4", "-")]
    gone = [read("r1", 0, 200, a, "u1", "-"), read("r3", 0, 300, a, "u3", "-"),
            read("r4", 1, 50, b, "u4", "-")]
    return make_bam(tmp_path / "b.bam", kept + gone), make_bam(tmp_path / "a.bam", kept)


@pytest.mark.parametrize("extra, expected", [
    # the read's strand: u3 is ENSG01's
    ((), [[1, 0, 0], [0, 0, 1]]),
    # either strand: u3 is in two genes, so it isn't counted
    (("--gtf_strand", "unstranded"), [[2, 0, 0], [0, 0, 1]]),
])
def test_genes_from_the_gtf(tmp_path, extra, expected):
    anndata = pytest.importorskip("anndata")
    import numpy as np
    before, after = gtf_bams(tmp_path)
    gtf = write(tmp_path / "genes.gtf", GTF)  # contigs 1, 2; the bams' chr1, chr2
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG", "TTTTGGGGCCCC"], [[3, 0, 0], [0, 0, 1]])
    rows = [("h5ad", "before_bam", "after_bam"), (h5ad, before, after)]
    r, out = run_correct(tmp_path, rows, "--aligner", "STARsolo", "--gene_source", "gtf",
                         "--gtf", gtf, *extra)
    assert r.returncode == 0, r.stderr
    ad = anndata.read_h5ad(out)
    np.testing.assert_array_equal(ad.layers["wasp_counts"].toarray(), expected)
    assert ad.uns["wasp_correction"]["gene_source"] == "gtf"
    # the bam's GX (none here): nothing to subtract
    r, out = run_correct(tmp_path, rows, "--aligner", "STARsolo", "--check_cells", "0")
    assert r.returncode == 0, r.stderr
    np.testing.assert_array_equal(anndata.read_h5ad(out).layers["wasp_counts"].toarray(),
                                  [[3, 0, 0], [0, 0, 1]])


def test_gene_source_gtf_needs_a_gtf(tmp_path):
    before, after = gtf_bams(tmp_path)
    h5ad = make_h5ad(tmp_path / "x.h5ad", ["AAAACCCCGGGG"], [[3, 0, 0]])
    r, _ = run_correct(tmp_path, [("h5ad", "before_bam", "after_bam"), (h5ad, before, after)],
                       "--aligner", "STARsolo", "--gene_source", "gtf")
    assert r.returncode != 0 and "needs --gtf" in r.stderr


def test_gene_source_auto_and_default_gtf(tmp_path):
    from lib.wasp_h5ad import gene_source, gtf
    t = write(tmp_path / "t.tsv", tsv(("h5ad", "before_bam", "after_bam", "name", "aligner"),
                                      ("x.h5ad", "b", "a", "X", ""),
                                      ("y.h5ad", "b2", "a2", "Y", "cellranger_arc")))
    cfg = {'workflow': {'aligner': 'STARsolo'},
           'modules': {'STARsolo': {'count_matrix': 'GeneFull',
                                    'genome_pick': {'gtf': 'ref/genes.gtf'}},
                       'cellranger_arc': {'ref': {'genome': 'ref/arc'}},
                       'wasp': {'h5ad': {'table': t}}}}
    assert gene_source(cfg, 'X') == 'gtf' and gtf(cfg, 'X') == 'ref/genes.gtf'
    # cellranger's GX has the intronic reads
    assert gene_source(cfg, 'Y') == 'tag' and gtf(cfg, 'Y') == ''
    cfg['modules']['STARsolo']['count_matrix'] = 'Gene'
    assert gene_source(cfg, 'X') == 'tag'
    cfg['modules']['wasp']['h5ad'].update(gene_source='gtf', gtf='my.gtf')
    assert gtf(cfg, 'X') == 'my.gtf' and gtf(cfg, 'Y') == 'my.gtf'
    cfg['modules']['wasp']['h5ad']['gtf'] = None
    assert gtf(cfg, 'Y') == 'ref/arc/genes/genes.gtf.gz'
