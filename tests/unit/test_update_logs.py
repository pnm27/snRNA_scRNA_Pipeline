"""update_logs.py with and without the annotations (--common_annotations)
(needs pandas and jsonschema; run with pytest)."""

import json, os, subprocess, sys
import pandas as pd
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "helper_py_scripts", "update_logs.py")
MAP = os.path.join(REPO, "Final_out_MAP_2_7_10a_latest.tsv")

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
    (d / "P1_final_info.tsv").write_text("Observations\tVals\nStarted with cells\t5000\n")
    r = run(proj, "-d", "info/", "--dem_struct", "Sample_<sample>*/", "--dem_info", "_final_info.tsv")
    assert r.returncode == 0, r.stderr
    assert table(proj)[("STARsolo", "DEMUX", "N_CELLS_START")].tolist() == [5000]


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
