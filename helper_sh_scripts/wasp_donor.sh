#!/usr/bin/env bash
# The steps of a donor bam's WASP filtering that are the same for every
# modality, each its own job (rules wasp_prepare_* and wasp_finish_*, in
# rules/wasp/common.smk); only the remapping between them differs (its own
# job: STAR, bwa-mem; rules/wasp/rna.smk, atac.smk), so a failed step is
# rerun alone. As github.com/bmvdgeijn/WASP's mapping
# pipeline; its scripts are in $WASP_HOME (the WASP env module), run with
# that module's python, through helper_py_scripts/wasp_run.py (newer numpy).
#
#   prepare  (re)makes <work>; the bam and the genotypes have chromosomes
#            in common; the reads over the donor's SNPs (<work>/intersect/:
#            to.remap.bam, and to remap remap.fq1.gz remap.fq2.gz, or
#            remap.fq.gz) and the others (keep.bam); the genotype files
#            for finish (<work>/snp_files.txt)
#   finish   keeps the remapped reads (--remapped) that map back to the
#            same place, merged with the others, sorted and indexed;
#            optionally without the reads marked as duplicates (0x400);
#            flagstats; the ref and alt alleles of the reads over SNPs
#            before and after WASP's test (wasp_allele_counts.py; if it
#            fails, a warning and the stats are without them); the donor's
#            stats row; removes <work>
#
# Everything a step writes to stderr goes to its log (prepare: --log, the
# find_intersecting_snps.py log; finish: --filter_log, after
# filter_remapped_reads.py's own lines), and a failure names the command
# that failed there and in the job's stderr.
#
# Usage:
#   wasp_donor.sh prepare --work DIR --bam BAM --samples "G1 G2" \
#       --snp_index H5 --snp_tab H5 --haps H5 [--paired] --log LOG
#   wasp_donor.sh finish --work DIR --bam BAM --remapped BAM --out BAM \
#       --threads N --filter_log LOG --intersect_log LOG \
#       --flagstat_before F --flagstat_after F [--flagstat_wasp F] \
#       [--drop_duplicates] [--paired] --pool P --donor D --final_donor F \
#       --sample "G1;G2" \
#       --modality cDNA --stats TSV

set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
: "${WASP_HOME:?WASP_HOME is not set: load the WASP module (references: tools: wasp)}"

cmd=${1:?prepare or finish}
shift
paired=""
drop_duplicates=""
flagstat_wasp=""
threads=1
while [[ $# -gt 0 ]]; do
    case $1 in
        --paired) paired=1; shift ;;
        --drop_duplicates) drop_duplicates=1; shift ;;
        --work) work=$2; shift 2 ;;
        --bam) bam=$2; shift 2 ;;
        --samples) samples=$2; shift 2 ;;
        --snp_index) snp_index=$2; shift 2 ;;
        --snp_tab) snp_tab=$2; shift 2 ;;
        --haps) haps=$2; shift 2 ;;
        --log) log=$2; shift 2 ;;
        --remapped) remapped=$2; shift 2 ;;
        --out) out=$2; shift 2 ;;
        --threads) threads=$2; shift 2 ;;
        --filter_log) filter_log=$2; shift 2 ;;
        --intersect_log) intersect_log=$2; shift 2 ;;
        --flagstat_before) flagstat_before=$2; shift 2 ;;
        --flagstat_after) flagstat_after=$2; shift 2 ;;
        --flagstat_wasp) flagstat_wasp=$2; shift 2 ;;
        --pool) pool=$2; shift 2 ;;
        --donor) donor=$2; shift 2 ;;
        --final_donor) final_donor=$2; shift 2 ;;
        --sample) sample=$2; shift 2 ;;
        --modality) modality=$2; shift 2 ;;
        --stats) stats=$2; shift 2 ;;
        *) echo "wasp_donor.sh: unknown option $1" >&2; exit 1 ;;
    esac
done
work=${work%/}
intersect="${work}/intersect"

# The step's stderr to its log (started empty); the job's stderr (fd 3) gets
# a line on failure
log_to() {
    : > "$1"
    exec 3>&2 2>>"$1"
    step_log=$1
    trap 'rc=$?; msg="wasp_donor.sh ${cmd}: failed (exit ${rc}) at line ${LINENO}: ${BASH_COMMAND}"; echo "${msg}" >&2; echo "${msg} (log: ${step_log})" >&3' ERR
}

case ${cmd} in
prepare)
    log_to "${log}"
    # A new start: nothing left of an earlier try of this donor
    rm -rf "${work}"
    mkdir -p "${intersect}"
    # One genotype sample ID per line (find_intersecting_snps.py's --samples)
    # shellcheck disable=SC2086
    printf '%s\n' ${samples} > "${work}/samples.txt"
    # The genotype files, which finish reads too (its allele counts)
    printf '%s\n' "${snp_index}" "${snp_tab}" "${haps}" > "${work}/snp_files.txt"
    # Its genotype sample IDs are in haps.h5 (a missing one: no SNPs, every
    # read kept), whatever samples table the run's check read
    python "${REPO}/helper_py_scripts/wasp_check_inputs.py" donor-samples \
        --samples "${work}/samples.txt" --haps "${haps}" --bam "${bam}" >&2

    # The bam and the genotypes have chromosomes in common (as WASP matches
    # them: as they are, or with the 'chr' prefix added or stripped)
    samtools view -H "${bam}" \
        | awk -F'\t' '$1 == "@SQ" {for (i = 2; i <= NF; i++) if ($i ~ /^SN:/) print substr($i, 4)}' \
        > "${work}/contigs.txt"
    python "${REPO}/helper_py_scripts/wasp_check_inputs.py" contigs \
        --contigs "${work}/contigs.txt" --snp_tab "${snp_tab}" --bam "${bam}" >&2

    # Reads over the donor's SNPs (to remap) and the others (kept)
    python "${REPO}/helper_py_scripts/wasp_run.py" "${WASP_HOME}/mapping/find_intersecting_snps.py" ${paired:+--is_paired_end} \
        --is_sorted --snp_index "${snp_index}" --snp_tab "${snp_tab}" \
        --haplotype "${haps}" --samples "${work}/samples.txt" \
        --output_dir "${intersect}" "${bam}" >&2
    # Its files are named after the bam (<name>.keep.bam, ...): fixed names,
    # the next jobs' inputs
    name=$(basename "${bam}" .bam)
    for f in "${intersect}/${name}".*; do
        [[ -e ${f} ]] || continue
        mv "${f}" "${intersect}/${f#"${intersect}/${name}."}"
    done
    ;;

finish)
    log_to "${filter_log}"
    # Keep the reads that map back to the same place, with those over no SNP
    python "${REPO}/helper_py_scripts/wasp_run.py" "${WASP_HOME}/mapping/filter_remapped_reads.py" "${intersect}/to.remap.bam" \
        "${remapped}" "${work}/remap.keep.bam" >&2
    # The ref and alt alleles of the reads over SNPs, before and after the
    # test (the genotype files as prepare had them; a prepare of an older
    # script has none: the stats are without them)
    counts_arg=()
    if [[ -s ${work}/snp_files.txt ]]; then
        mapfile -t snp_files < "${work}/snp_files.txt"
        if python "${REPO}/helper_py_scripts/wasp_allele_counts.py" \
            --snp_index "${snp_files[0]}" --snp_tab "${snp_files[1]}" --haps "${snp_files[2]}" \
            --samples "${work}/samples.txt" ${drop_duplicates:+--skip_duplicates} \
            --bam "before=${intersect}/to.remap.bam" --bam "after=${work}/remap.keep.bam" \
            -o "${work}/allele_counts.tsv" >&2; then
            counts_arg=(--allele_counts "${work}/allele_counts.tsv")
        else
            echo "WARNING: wasp_allele_counts.py failed: the stats are without the allele counts" >&2
        fi
    else
        echo "WARNING: no ${work}/snp_files.txt (prepare of an older wasp_donor.sh): the stats are without the allele counts" >&2
    fi
    samtools merge -f -@ "${threads}" "${work}/merged.bam" \
        "${intersect}/keep.bam" "${work}/remap.keep.bam"
    if [[ -n ${drop_duplicates} ]]; then
        # Duplicates as marked by the aligner (cellranger-arc: per cell barcode)
        samtools sort -@ "${threads}" -T "${work}/sort" -o "${work}/sorted.bam" "${work}/merged.bam"
        samtools view -@ "${threads}" -b -F 0x400 -o "${out}" "${work}/sorted.bam"
    else
        samtools sort -@ "${threads}" -T "${work}/sort" -o "${out}" "${work}/merged.bam"
    fi
    samtools index -@ "${threads}" "${out}"

    samtools flagstat -@ "${threads}" "${bam}" > "${flagstat_before}"
    samtools flagstat -@ "${threads}" "${out}" > "${flagstat_after}"
    wasp_arg=()  # (expanded so that an empty array is fine with set -u in bash < 4.4)
    if [[ -n ${flagstat_wasp} ]]; then
        if [[ -n ${drop_duplicates} ]]; then
            samtools flagstat -@ "${threads}" "${work}/sorted.bam" > "${flagstat_wasp}"
        else
            cp "${flagstat_after}" "${flagstat_wasp}"
        fi
        wasp_arg=(--flagstat_wasp "${flagstat_wasp}")
    fi
    python "${REPO}/helper_py_scripts/wasp_stats.py" parse --pool "${pool}" \
        --donor "${donor}" --final_donor "${final_donor:-${donor}}" --modality "${modality}" --sample "${sample}" \
        ${paired:+--paired_end} --intersect_log "${intersect_log}" \
        --filter_log "${filter_log}" --flagstat_before "${flagstat_before}" \
        --flagstat_after "${flagstat_after}" ${wasp_arg[@]+"${wasp_arg[@]}"} \
        ${counts_arg[@]+"${counts_arg[@]}"} -o "${stats}"
    rm -rf "${work}"
    ;;

*)
    echo "wasp_donor.sh: unknown step ${cmd} (prepare or finish)" >&2
    exit 1
    ;;
esac
