"""helper_sh_scripts/wasp_donor.sh: each step's output and failures go to its
log (run with pytest). python and samtools are stand-ins on PATH."""

import os, stat, subprocess
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "helper_sh_scripts", "wasp_donor.sh")

# FAIL names the stand-in that fails: samples, contigs, intersect or filter
PYTHON = """#!/usr/bin/env bash
case "$*" in
  *wasp_check_inputs.py*donor-samples*)
    [[ $FAIL == samples ]] && { echo "genotype sample ID(s) G9 not in haps.h5" >&2; exit 1; }; exit 0 ;;
  *wasp_check_inputs.py*)
    echo "D1.bam: 2 chromosome(s) matched by the 'chr' prefix" >&2
    [[ $FAIL == contigs ]] && { echo "no chromosome in common" >&2; exit 1; }; exit 0 ;;
  *find_intersecting_snps.py*)
    echo "KEEP reads:"
    [[ $FAIL == intersect ]] && { echo "Traceback: KeyError" >&2; exit 1; }
    # its files, named after the bam
    out=""; for a in "$@"; do [[ $prev == --output_dir ]] && out=$a; prev=$a; done
    for f in keep.bam to.remap.bam remap.fq1.gz remap.fq2.gz; do echo "$f" > "$out/D1.$f"; done
    exit 0 ;;
  *filter_remapped_reads.py*)
    echo "keep reads: 10"
    [[ $FAIL == filter ]] && { echo "Traceback: IOError" >&2; exit 1; }; exit 0 ;;
  *wasp_allele_counts.py*)
    echo "$*" > "$WASP_HOME/counts_args"
    [[ $FAIL == counts ]] && { echo "Traceback: counts" >&2; exit 1; }; exit 0 ;;
  *wasp_stats.py*)
    echo "$*" > "$WASP_HOME/stats_args"; exit 0 ;;
esac
"""
SAMTOOLS = """#!/usr/bin/env bash
[[ $1 == view ]] && printf '@SQ\\tSN:1\\tLN:10\\n'
[[ $1 == merge && $FAIL == merge ]] && { echo "[merge] truncated file" >&2; exit 1; }
exit 0
"""


@pytest.fixture
def env(tmp_path):
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    for name, text in (("python", PYTHON), ("samtools", SAMTOOLS)):
        (bin_ / name).write_text(text)
        (bin_ / name).chmod(stat.S_IRWXU)
    return dict(os.environ, PATH=f"{bin_}:{os.environ['PATH']}", WASP_HOME=str(tmp_path))


def prepare(tmp_path, env, fail=""):
    return subprocess.run(
        ["bash", SCRIPT, "prepare", "--work", str(tmp_path / "work"), "--bam", "D1.bam",
         "--samples", "G1", "--snp_index", "i.h5", "--snp_tab", "t.h5", "--haps", "h.h5",
         "--log", str(tmp_path / "intersect.log")],
        env=dict(env, FAIL=fail), capture_output=True, text=True)


def finish(tmp_path, env, fail=""):
    (tmp_path / "work").mkdir(exist_ok=True)
    return subprocess.run(
        ["bash", SCRIPT, "finish", "--work", str(tmp_path / "work"), "--bam", "D1.bam",
         "--remapped", "r.bam", "--out", str(tmp_path / "out.bam"), "--threads", "1",
         "--filter_log", str(tmp_path / "filter.log"), "--intersect_log", "i.log",
         "--flagstat_before", str(tmp_path / "fb"), "--flagstat_after", str(tmp_path / "fa"),
         "--pool", "P1", "--donor", "D1", "--sample", "G1", "--modality", "cDNA",
         "--stats", str(tmp_path / "stats.tsv")],
        env=dict(env, FAIL=fail), capture_output=True, text=True)


def test_prepare_fixed_names(tmp_path, env):
    # a leftover of an earlier try is cleared
    (tmp_path / "work" / "remap").mkdir(parents=True)
    out = prepare(tmp_path, env)
    assert out.returncode == 0, out.stderr
    intersect = tmp_path / "work" / "intersect"
    assert sorted(p.name for p in intersect.iterdir()) == [
        "keep.bam", "remap.fq1.gz", "remap.fq2.gz", "to.remap.bam"]
    assert (intersect / "keep.bam").read_text() == "keep.bam\n"
    assert not (tmp_path / "work" / "remap").exists()


def test_prepare_logs(tmp_path, env):
    out = prepare(tmp_path, env)
    assert out.returncode == 0, out.stderr
    log = (tmp_path / "intersect.log").read_text()
    # the contigs check's note and find_intersecting_snps.py's output
    assert "matched by the 'chr' prefix" in log and "KEEP reads:" in log
    assert out.stderr == ""


@pytest.mark.parametrize("fail, message", [
    ("samples", "G9 not in haps.h5"),
    ("contigs", "no chromosome in common"),
    ("intersect", "Traceback: KeyError"),
])
def test_prepare_failure_in_log(tmp_path, env, fail, message):
    out = prepare(tmp_path, env, fail)
    assert out.returncode != 0
    log = (tmp_path / "intersect.log").read_text()
    assert message in log and "wasp_donor.sh prepare: failed (exit 1)" in log
    assert "wasp_donor.sh prepare: failed" in out.stderr and "intersect.log" in out.stderr


@pytest.mark.parametrize("fail, message", [
    ("filter", "Traceback: IOError"),
    ("merge", "[merge] truncated file"),
])
def test_finish_failure_in_log(tmp_path, env, fail, message):
    out = finish(tmp_path, env, fail)
    assert out.returncode != 0
    log = (tmp_path / "filter.log").read_text()
    assert "keep reads: 10" in log and message in log
    assert "wasp_donor.sh finish: failed" in log and "filter.log" in out.stderr
    # the work dir is kept when a step fails
    assert (tmp_path / "work").is_dir()


def test_prepare_keeps_genotype_files(tmp_path, env):
    out = prepare(tmp_path, env)
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "work" / "snp_files.txt").read_text().split() == ["i.h5", "t.h5", "h.h5"]


def with_snp_files(tmp_path):
    (tmp_path / "work").mkdir(exist_ok=True)
    (tmp_path / "work" / "snp_files.txt").write_text("i.h5\nt.h5\nh.h5\n")


def test_finish_counts_alleles(tmp_path, env):
    with_snp_files(tmp_path)
    out = finish(tmp_path, env)
    assert out.returncode == 0, out.stderr
    counts = (tmp_path / "counts_args").read_text()
    work = tmp_path / "work"
    assert "--snp_index i.h5 --snp_tab t.h5 --haps h.h5" in counts
    assert f"--bam before={work}/intersect/to.remap.bam --bam after={work}/remap.keep.bam" in counts
    assert "--skip_duplicates" not in counts
    assert f"--allele_counts {work}/allele_counts.tsv" in (tmp_path / "stats_args").read_text()
    assert not work.exists()


def test_finish_without_allele_counts(tmp_path, env):
    # their script fails: a warning, the rest as before
    with_snp_files(tmp_path)
    out = finish(tmp_path, env, "counts")
    assert out.returncode == 0, out.stderr
    log = (tmp_path / "filter.log").read_text()
    assert "Traceback: counts" in log and "WARNING: wasp_allele_counts.py failed" in log
    assert "--allele_counts" not in (tmp_path / "stats_args").read_text()
    # a prepare of an older script: no genotype files
    out = finish(tmp_path, env)
    assert out.returncode == 0, out.stderr
    assert "no " in (tmp_path / "filter.log").read_text()
    assert "--allele_counts" not in (tmp_path / "stats_args").read_text()
