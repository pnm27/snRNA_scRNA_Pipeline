"""
Author: Prashant N M
Affiliation: Mount Sinai School of Medicine, Department of Psychiatry
Aim: Snakemake workflow for scRNAseq and snRNAseq supporting multiplexed pools
Date: <mod_date>
Run: indirectly run through run_snakemake.sh
Latest modification: 
  - Adding multi_module support
Further Plans:
  - generalize aligner
  - add 'message' for each rule
  - add 'log' for each rule
  - add 'report' to the pipeline
"""



import sys
from snakemake.utils import validate
from snakemake.utils import min_version


min_version("8.25.0")

assert sys.version_info >= (3, 10), "This pipeline needs python version >= 3.10!"


configfile: "new_config.yaml"
# A config of existing bams ('workflow: start: split_bams' or 'wasp') needs
# only what differs from the example (schema/split_bams_defaults.yaml,
# schema/wasp_defaults.yaml)
from lib.config_defaults import fill_defaults
fill_defaults(config)
# Every problem in the config (old layout, unknown or duplicate keys, keys
# that don't go together), each with why (docs/source/config_caveats.md)
from lib.config_check import check_config
check_config(
    config, os.path.join(workflow.basedir, "schema/config.schema.yaml"),
    workflow.configfiles,
)
# Also fills in defaults for optional keys
validate(config, "schema/config.schema.yaml")

# Each demultiplexing run gets its own sub-folder ('run_tag'), and so do
# bams split for genotype checks and the final per-donor bams
from lib.utils import apply_run_tag, apply_split_purpose, apply_split_modality
apply_run_tag(config)
apply_split_purpose(config)
# '{modality}' of the split_bams folder structures is the cDNA (its
# demultiplexing is the one the bams are split by)
apply_split_modality(config)


# Wildcards hold a single folder or file name part, so they can't
# match across '/' (rules can narrow these further). vcf_type (multi-VCF
# runs) is one of the vcf columns of 'vcf_info', as in '{pool}_{vcf_type}'
# it would otherwise also match a part of the pool name
import re
from lib.config_models import vcf_types
VCF_TYPE_PATTERN = "|".join(map(re.escape, vcf_types(config))) or r"[^/]+"

wildcard_constraints:
    pool = r"[^/]+",
    donor = r"[^/]+",
    modality = r"cDNA|ATAC|HTO",
    vcf_type = VCF_TYPE_PATTERN,
    gset = r"[^/]+",


# DEPRACATED - USE new_config.yaml 'demux_type'
# class global_vars():
#   ONLY_SOLO = False
#   ONLY_VIREO = False
#   BOTH_DEMUX = False 
#   ADD_SOLO = False # When a demultiplex run with vireoSNP has been done
#   ADD_VIREO = False # When a demultiplex run with calico_solo has been done
#   SPLIT_BY_SOLO = False # When subset pooled bams by output of calico_solo
#   SPLIT_BY_VIREO = True # When subset pooled bams by output of vireo


include: "rules/input_processing.smk"
include: "rules/produce_targets.smk"
include: "rules/resources.smk"
include: "rules/STARsolo.smk"
include: "rules/picard_metrics.smk"
include: "rules/kite.smk"
include: "rules/calico_solo_demux.smk"
include: "rules/genotype_demux.smk"
include: "rules/demultiplex.smk"
include: "rules/split_bams.smk"
include: "rules/identify_swaps.smk"
include: "rules/wasp/common.smk"
include: "rules/wasp/rna.smk"
include: "rules/wasp/atac.smk"
include: "rules/wasp/h5ad.smk"
include: "rules/deeptools.smk"
include: "rules/cellranger.smk"


rule all:
    input:
        produce_targets


# dummy rule: the per-pool targets of the pools in the external donor
# labels ('split_by: input: external'), known once they are read
rule resolve_external_pools:
    input:
        external_pool_targets
    output:
        "resolved/external_pools.done"
    shell:
        "touch {output}"


# dummy rule to accommodate checkpoints output
# Gets triggered when 'workflow: until' is 'split_bams' or
# 'identify_swaps'
rule resolve_pool_targets:
    input:
        produce_targets_dynamic
    output:
        "resolved/{pool}/{modality}.done"
    shell:
        "touch {output}"
        




