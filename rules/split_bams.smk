# import os, uuid
import pandas as pd
from lib.aligner import build_file
from lib.io import (
    split_tool,
    barcode_check_path,
    min_barcode_fraction,
    needs_barcode_check,
    get_bam,
    derived_bam_paths,
    bam_to_split,
    is_external,
    external_labels,
    external_barcode_check,
    get_params_normalize_external,
)
from lib.config_models import demux_run, final_paths, raw_output
from lib.params import (
    get_params_create_inp_splitBams,
    get_mito, 
    subset_to_chr, 
    get_mito_file,
)
from functools import partial
from lib.modality import bam_modalities, is_multiome, split_modalities
from lib.aligner import bam_paths
from lib.utils import run_settings, SPLIT_MODALITY, split_bams_fold


# Donor labels from outside the pipeline ('split_by: input: external'): a
# pooled h5ad or a table with the donor and pool of origin of each cell,
# as one pool, Subj_ID, barcodes table. A checkpoint: the pools to split
# are the ones in this table ('workflow: start: split_bams')
checkpoint normalize_external_labels:
    input:
        lambda _: config['modules']['split_bams']['split_by']['external']['file']

    output:
        external_labels(config)

    params:
        extra=partial(get_params_normalize_external, config=config),
        script="helper_py_scripts/normalize_external_labels.py"

    resources:
        **get_resources("normalize_external_labels")

    log:
        f"{config['modules']['split_bams']['per_donor_split_log_dir']}normalize_external_labels.log"

    shell:
        """
        python3 {params.script} {input} {output} {params.extra} > {log} 2>&1
        """


# Donor classification the bams are split by ('split_by: input'): the
# output of the demultiplexing tool itself ('raw'; multiome: vireo's cDNA
# output, as only cDNA bams are split for now), its h5ad in this run
# ('h5ad'), the final h5ad of the pool, e.g. after the swap correction
# ('final'), or donor labels from outside the pipeline ('external')
checkpoint create_inp_splitBams:
    input:
        branch(
            lambda _: config['modules']['split_bams']['split_by']['input'].lower(),
            cases={
                'raw': lambda _: raw_output(config, split_tool(config)).replace('{modality}', SPLIT_MODALITY),
                'h5ad': lambda _: demux_run(config, split_tool(config), run_settings(config).run_tag).h5ad,
                'final': lambda _: final_paths(config).h5ad,
                'external': lambda _: external_labels(config),
            },
        )

    output:
        (
            f"{config['modules']['split_bams']['inp_split_bams_dir']}"
            f"{config['modules']['split_bams']['fold_struct_hash']}_bc_hash.txt"
        )

    params:
        # DEPRACATED
        # conv=config['modules']['split_bams']['donor_name_converter']['file'],
        # from_col=config['modules']['split_bams']['donor_name_converter']['from_column'],
        # to_col=config['modules']['split_bams']['donor_name_converter']['to_column'],
        # demux_method=config['modules']['split_bams']['split_by']['demux'],
        # inp_ext=config['modules']['split_bams']['split_by']['input'],
        # h5ad_col=config['modules']['split_bams']['split_by']['column'],
        extra = partial(get_params_create_inp_splitBams, config=config),
        script="helper_py_scripts/create_inp_splitBam_consolidated.py"

    resources:
        **get_resources("create_inp_splitBams")

    shell:
        """
        python3 {params.script} {input} {output} {params.extra}

        sleep 30
        """

# The hash file's barcodes must be the bam's CB tags (see
# helper_py_scripts/check_external_barcodes.py): with external donor
# labels, and always for the ATAC bam of multiome (split by the cDNA or
# external labels). One rule per modality ('check_external_barcodes' for
# the cDNA, 'check_barcodes_atac')
for _modality in split_modalities(config):
    if not needs_barcode_check(config, _modality):
        continue

    rule:
        name: "check_external_barcodes" if _modality == SPLIT_MODALITY else f"check_barcodes_{_modality.lower()}"

        input:
            unpack(partial(get_bam, config=config, modality=_modality)),
            hash_file=(
                f"{config['modules']['split_bams']['inp_split_bams_dir']}"
                f"{config['modules']['split_bams']['fold_struct_hash']}_bc_hash.txt"
            )

        output:
            barcode_check_path(config, _modality)

        params:
            n_reads=200000,
            min_fraction=min_barcode_fraction(config),
            script="helper_py_scripts/check_external_barcodes.py"

        resources:
            **get_resources("check_external_barcodes")

        envmodules:
            "samtools"

        shell:
            """
            (samtools view {input.bam} || true) | head -n {params.n_reads} | \
                python3 {params.script} --hash_file {input.hash_file} --out {output} \
                    --min_fraction {params.min_fraction}
            """


# Reads of the hash file's cells, one rule per split modality
# ('bamfilt_by_CB' for the cDNA, 'bamfilt_by_CB_atac'): uniquely mapped
# cDNA reads only (MAPQ 255 of STAR / cellranger); every ATAC read, so
# both mates of a pair stay (a MAPQ filter per read leaves mates without
# their pair, which paired-end WASP discards; the fragments' MAPQ >= 30 is
# for later steps). Next to the bam, or under 'split_bams: temp_dir' with a
# pools table
SPLIT_MIN_MAPQ = {'cDNA': 255, 'ATAC': 0}

for _modality in split_modalities(config):
    _name = "bamfilt_by_CB" if _modality == SPLIT_MODALITY else f"bamfilt_by_CB_{_modality.lower()}"

    rule:
        name: _name

        input:
            unpack(partial(get_bam, config=config, modality=_modality)),
            hash_file=(
                f"{config['modules']['split_bams']['inp_split_bams_dir']}"
                f"{config['modules']['split_bams']['fold_struct_hash']}_bc_hash.txt"
                ),
            barcode_check=partial(external_barcode_check, config=config, modality=_modality),

        output:
            **derived_bam_paths(config, _modality, config['modules']['split_bams']['filt_bam'])

        params:
            temp_bc=(lambda m: lambda wc: (
                f"{config['modules']['split_bams']['sort_temp_dir']}{wc.pool}"
                f"{'' if m == SPLIT_MODALITY else '_' + m}_bc.txt"))(_modality),
            min_mapq=SPLIT_MIN_MAPQ[_modality],
            threads=lambda _, resources: max(resources.cpus_per_task*6, 10)

        resources:
            **get_resources(_name)

        conda: "../envs/pysam.yaml"

        envmodules:
            "samtools"

        shell:
            r"""
            mkdir -p {config[modules][split_bams][sort_temp_dir]}
            cut -f2 <(tail -n +2 {input.hash_file}) > {params.temp_bc}
            samtools view -@ {params.threads} -q {params.min_mapq} -D CB:{params.temp_bc} \
                {input.bam} -bho {output.bam}
            samtools index -@ {params.threads} {output.bam}
            rm {params.temp_bc}
            sleep 10
            """


# One rule per modality with a bam ('filt_chr_bams' for STARsolo runs)
for _modality in bam_modalities(config):
    _name = (
        f"filt_chr_bams_multiome_{_modality.lower()}" if is_multiome(config)
        else "filt_chr_bams"
    )

    rule:
        name: _name

        input:
            unpack(partial(get_bam, config=config, modality=_modality))

        output:
            **derived_bam_paths(config, _modality, config['modules']['split_bams']['short_bam'])

        params:
            sub_chr=partial(subset_to_chr, config=config),
            threads=lambda _, resources: max(resources.cpus_per_task*6, 10)

        resources:
            **get_resources(_name)

        conda: "../envs/pysam.yaml"

        envmodules:
            "samtools"

        shell:
            """
            samtools view -@ {params.threads} {input.bam} {params.sub_chr} -bho {output.bam}
            samtools index -@ {params.threads} {output.bam}
            """


rule create_bed:
    input:
        build_file(config, 'fasta')

    params:
        chr_prefix= lambda _: (
            '' if config['references']['chr_prefix'] is None 
            else config['references']['chr_prefix']
        )

    output:
        config['references']['reg_chr_bed']

    shell:
        r"""
        if [ ! -f "{output}" ] ; then 
            grep -E "^>{params.chr_prefix}[0-9]+|X|Y|MT" "{input}" | \
            awk 'BEGIN{{OFS="\t"}}{{split($3,a,":");gsub(">", "", $1);printf("%s\\t0\\t%s\\n",\$1,a[5]);}}' > "{output}"
        fi
        sleep 10
        """


def get_real_donors(wildcards):
    import pandas as pd
    from itertools import repeat

    ckpt = checkpoints.create_inp_splitBams.get(**wildcards)
    demux_out = ckpt.output[0]
    if not os.path.exists(demux_out):
        # get() only checks the jobs already planned: with external labels
        # the pools (and so this job) are known only after the checkpoint
        # 'normalize_external_labels', so plan it now
        from snakemake.exceptions import IncompleteCheckpointException
        from snakemake.io import checkpoint_target
        raise IncompleteCheckpointException(
            checkpoints.create_inp_splitBams.rule, checkpoint_target(demux_out))
    min_cells_threshold = config['modules']['split_bams']['min_cells_per_donor']

    df = pd.read_csv(demux_out, sep="\t")

    # filter donors with meaningful data
    df = df.groupby('Subj_ID')['barcodes'].count()
    donors = df[df>min_cells_threshold].index.tolist()

    return {'pool': list(repeat(wildcards['pool'], len(donors))) , 'donor': donors}

# ---------------------------------------------------------------------------
# Rule: one job per donor, both gt_check modes; one rule per split modality
# ('split_bams' for the cDNA, 'split_bams_atac'), by the same donor labels
# ---------------------------------------------------------------------------

def split_bam_path(modality: str, ext: str = "bam") -> str:
    """Per-donor bam (or bai: ext 'bam.bai') of 'modality' ({pool}, {donor})."""
    sb = config['modules']['split_bams']
    return f"{sb['split_bams_dir']}{split_bams_fold(config, modality)}{{donor}}.{ext}"


for _modality in split_modalities(config):
    _name = "split_bams" if _modality == SPLIT_MODALITY else f"split_bams_{_modality.lower()}"

    rule:
        name: _name

        input:
            unpack(branch(
                partial(bam_to_split, config=config),
                cases={
                    'whole': partial(get_bam, config=config, modality=_modality),
                    'chr_subset': partial(get_bam, config=config, modality=_modality,
                        suffix=config['modules']['split_bams']['short_bam']),
                    'cell_filtered': partial(get_bam, config=config, modality=_modality,
                        suffix=config['modules']['split_bams']['filt_bam']),
                },
            )),
            barcodes_vs_donor = (
                f"{config['modules']['split_bams']['inp_split_bams_dir']}"
                f"{config['modules']['split_bams']['fold_struct_hash']}_bc_hash.txt"
            ),
            barcode_check = partial(external_barcode_check, config=config, modality=_modality),
        output:
            bam = split_bam_path(_modality),
            bai = split_bam_path(_modality, "bam.bai"),
        params:
            temp_dir      = (
                f"{config['modules']['split_bams']['new_temp_dir']}"
                f"{split_bams_fold(config, _modality)}"
            ),
            gt_check      = config["workflow"]["gt_check"],
            chr_mito      = partial(get_mito, config=config),
            mito_info     = partial(get_mito_file, config=config, modality=_modality),
            filter_bed    = lambda _: (
                None if config["workflow"]["gt_check"]
                else config["references"].get("reg_chr_bed")
            ),
            script        = "helper_sh_scripts/create_per_donor_bams.bash"
        resources:
            **get_resources(_name)
        log:
            (
                f"{config['modules']['split_bams']['per_donor_split_log_dir']}"
                f"{split_bams_fold(config, _modality)}"
                "{donor}.log",
            )
        shell:
            """
            # Build the optional-argument string based on mode.
            # gt_check mode: no BED or mito refinement needed.
            # full-split mode: pass BED and/or mito file if configured.

            EXTRA_ARGS=""

            if [[ "{params.gt_check}" != "True" ]]; then
                if [[ "{params.filter_bed}" != "None" && "{params.filter_bed}" != "False" ]]; then
                    EXTRA_ARGS+=" --bed {params.filter_bed}"
                fi
                if [[ "{params.mito_info}" != "None" && "{params.mito_info}" != "False" ]]; then
                    EXTRA_ARGS+=" --mito_file {params.mito_info} --mito_pref {params.chr_mito}"
                fi
            fi

            bash {params.script} \
                --donor        {wildcards.donor}         \
                --hash_file    {input.barcodes_vs_donor} \
                --temp_dir     {params.temp_dir}         \
                --out_dir      $(dirname {output.bam})   \
                --bam          {input.bam}          \
                ${{EXTRA_ARGS}}                          \
                > {log} 2>&1
            """
