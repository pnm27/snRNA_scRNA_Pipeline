"""update_logs.py with and without the annotations (--common_annotations)
(needs pandas and jsonschema; run with pytest)."""

import json, os, subprocess, sys
import pandas as pd
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "helper_py_scripts", "update_logs.py")
MAP = os.path.join(REPO, "Final_out_MAP_2_7_10a_latest.tsv")
CR_MAP = os.path.join(REPO, "Cellranger_map.tsv")
sys.path.insert(0, os.path.join(REPO, "helper_py_scripts"))
from update_logs import demux_tool_columns

STAR_LOG = """\
                                 Started job on |\tMay 13 19:51:55
                             Started mapping on |\tMay 13 19:55:00
                                    Finished on |\tMay 13 20:00:00
       Mapping speed, Million of reads per hour |\t100.0
                          Number of input reads |\t1000
"""


@pytest.fixture
def proj(tmp_path):
    d = tmp_path / "bams" / "Sample_P1-cDNA"
    d.mkdir(parents=True)
    (d / "P1_Log.final.out").write_text(STAR_LOG)
    return tmp_path


def run(proj, *extra, samples=("P1",)):
    cmd = [sys.executable, SCRIPT, "-b", "bams/", "--bam_struct", "Sample_<sample>*/",
           "-m", MAP, "-o", "out.tsv", "--ss_l", *extra, "--samples", *samples]
    return subprocess.run(cmd, cwd=proj, capture_output=True, text=True)


def table(proj):
    return pd.read_csv(proj / "out.tsv", sep="\t", header=[0, 1, 2])


def test_without_annotations(proj):
    r = run(proj, samples=("P1", "P2"))  # P2 has no files: skipped
    assert r.returncode == 0, r.stderr
    t = table(proj)
    assert t[("LAB", "SAMPLE", "SAMPLE")].tolist() == ["P1"]
    assert t[("STAR", "REG", "RUN_TIME")].tolist() == ["00:08:05"]


def test_demul_dir_without_annotations(proj):
    d = proj / "info" / "Sample_P1-cDNA"
    d.mkdir(parents=True)
    (d / "P1_final_info.tsv").write_text(
        "Observations\tVals\nStarted with cells\t5000\ncells with low mito percent\t4000\n"
        "Doublets #cells_vs\t500\nNegative #cells_vs\t100\n"
        "After vs demultiplexing #cells\tD1: 2000, D2: 1400\n")
    r = run(proj, "-d", "info/", "--dem_struct", "Sample_<sample>*/", "--dem_info", "_final_info.tsv")
    assert r.returncode == 0, r.stderr
    t = table(proj)
    assert t[("STARsolo", "DEMUX", "N_CELLS_START")].tolist() == [5000]
    assert t[("STARsolo", "DEMUX_VS", "DOUBLET_PCT")].tolist() == [0.1]
    assert t[("STARsolo", "DEMUX_VS", "N_DEMUXED_CELLS")].tolist() == [3400]


# cellranger-arc's summary.csv and the final demultiplex info of a multiome
# pool: vireo's stats of each modality are named by it (demul_samples.py)
CR_SUMMARY = (
    "Sample ID,Genome,Pipeline version,Estimated number of cells,"
    "GEX Median genes per cell,ATAC Number of peaks\n"
    "P1,GRCh38,cellranger-arc-2.0.2,1000,1500,90000\n"
)
MULTIOME_INFO = """\
Observations\tVals
Started with cells\t1000
cells with low mito percent\t900
Doublets #cells_vs_atac\t30
Negative #cells_vs_atac\t20
After vs demultiplexing #cells_atac\tD1: 500, D2: 350
Doublets #cells_vs_cdna\t50
Negative #cells_vs_cdna\t10
After vs demultiplexing #cells_cdna\tD1: 480, D2: 360
"""


def test_multiome_cellranger_map(tmp_path):
    (tmp_path / "cr" / "P1").mkdir(parents=True)
    (tmp_path / "cr" / "P1" / "summary.csv").write_text(CR_SUMMARY)
    (tmp_path / "info").mkdir()
    (tmp_path / "info" / "P1_final_info.tsv").write_text(MULTIOME_INFO)
    cmd = [sys.executable, SCRIPT, "-m", CR_MAP, "-o", "out.tsv", "-b", "cr/",
           "--bam_struct", "<sample>/", "--cr_summ", "-d", "info/",
           "--dem_info", "_final_info.tsv", "--samples", "P1"]
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    t = table(tmp_path).iloc[0]
    assert t[("CELLRANGER", "REG", "SAMPLE")] == "P1"
    assert t[("CELLRANGER", "MULTIOME", "N_CELLS_EST")] == 1000
    assert t[("CELLRANGER", "GEX", "MEDIAN_GENES_PER_CELL")] == 1500
    assert t[("CELLRANGER", "ATAC", "N_PEAKS")] == 90000
    for mod, doublets, demuxed, after in (("GEX", 50, 840, "D1: 480, D2: 360"),
                                          ("ATAC", 30, 850, "D1: 500, D2: 350")):
        assert t[("CELLRANGER", f"{mod}_DEMUX", "N_CELLS_START")] == 1000
        assert t[("CELLRANGER", f"{mod}_DEMUX_VS", "N_DOUBLET_CELLS_VS")] == doublets
        assert t[("CELLRANGER", f"{mod}_DEMUX_VS", "DOUBLET_PCT")] == doublets / 1000
        assert t[("CELLRANGER", f"{mod}_DEMUX_VS", "N_DEMUXED_CELLS")] == demuxed
        assert t[("CELLRANGER", f"{mod}_DEMUX_VS", "N_CELLS_AFTER_DEMUX_VS")] == after


@pytest.mark.parametrize("extra", [("--bam_struct", "<sample>/"), ("--bam_struct", "<sample>")],
                         ids=["folder", "folder without '/'"])
def test_cellranger_summary_without_flag(tmp_path, extra):
    """A cellranger map reads summary.csv even without --cr_summ."""
    (tmp_path / "cr" / "P1").mkdir(parents=True)
    (tmp_path / "cr" / "P1" / "summary.csv").write_text(CR_SUMMARY)
    cmd = [sys.executable, SCRIPT, "-m", CR_MAP, "-o", "out.tsv", "-b", "cr/", *extra,
           "--samples", "P1"]
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert table(tmp_path)[("CELLRANGER", "MULTIOME", "N_CELLS_EST")].tolist() == [1000]


def test_no_rows(tmp_path):
    """No pool with any file: an error saying where it looked, no table."""
    (tmp_path / "cr" / "P1").mkdir(parents=True)
    (tmp_path / "cr" / "P1" / "summary.csv").write_text(CR_SUMMARY)
    cmd = [sys.executable, SCRIPT, "-m", CR_MAP, "-o", "out.tsv", "-b", "cr/",
           "--bam_struct", "Sample_<sample>*/", "--samples", "P1"]
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 1 and "nothing was written" in r.stderr
    assert "summary.csv in cr/Sample_P1*/" in r.stderr
    assert not (tmp_path / "out.tsv").exists()


def test_demux_tool_columns():
    cols = [("STARsolo", "DEMUX", "N_CELLS_START"), ("STARsolo", "DEMUX_CS", "N_DOUBLET_CELLS_CS"),
            ("STARsolo", "DEMUX_VS", "N_DOUBLET_CELLS_VS"), ("STARsolo", "DEMUX_VS", "N_NEGATIVE_CELLS_VS"),
            ("CELLRANGER", "GEX_DEMUX", "N_CELLS_START"), ("CELLRANGER", "GEX_DEMUX_VS", "N_DOUBLET_CELLS_VS"),
            ("CELLRANGER", "ATAC_DEMUX_VS", "N_DOUBLET_CELLS_VS")]  # no ATAC_DEMUX basic stats
    assert demux_tool_columns(cols) == [
        ("STARsolo", "DEMUX", "DEMUX_CS", "CS"), ("STARsolo", "DEMUX", "DEMUX_VS", "VS"),
        ("CELLRANGER", "GEX_DEMUX", "GEX_DEMUX_VS", "VS"),
    ]


def test_with_annotations(proj):
    annot = proj / "annot.json"
    annot.write_text(json.dumps({"columns": [
        {"name": "Batch", "source_value": "args.p", "columnInLogs": ["LAB", "SAMPLE", "SAMPLE"]},
        {"name": "Set", "source_value": "args.p",
         "transformations": [{"type": "pythonic", "operation": "lower"}],
         "columnInLogs": ["LAB", "BATCH", "SET"]},
    ]}))
    r = run(proj, "--common_annotations", str(annot), samples=("P1",))
    assert r.returncode == 0, r.stderr
    t = table(proj)
    assert t[("LAB", "SAMPLE", "SAMPLE")].tolist() == ["P1"]
    assert t[("LAB", "BATCH", "SET")].tolist() == ["p1"]


@pytest.mark.parametrize("annot, extra, error", [
    (None, ("--swap_correct", "swap.csv"), "--swap_correct needs --common_annotations"),
    (None, ("--donorName_correct", "names.csv"), "--donorName_correct needs --common_annotations"),
    ({"columns": [{"name": "x"}]}, (), "doesn't match"),
    ({"columns": [{"name": "id", "source_value": "args.p", "lookup_column": "wet_lab.Batch",
                   "value_column": "wet_lab.individualID"}]}, (), "give it with --wet_lab_file"),
    ({"columns": []}, ("--swap_correct", "swap.csv"), "needs 'swap_correction_df'"),
], ids=["swap without annotations", "names without annotations", "invalid annotations",
        "wet lab lookup without the file", "swap without its columns"])
def test_errors(proj, annot, extra, error):
    if annot is not None:
        (proj / "annot.json").write_text(json.dumps(annot))
        extra = ("--common_annotations", "annot.json", *extra)
    r = run(proj, *extra)
    assert r.returncode == 2 and error in r.stderr, r.stderr
