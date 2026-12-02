from functools import partial
from lib.io import get_bam_inputs
from lib.mbv import starts_at_mbv, extra_opt

# The bams are this run's per-donor split bams or, with 'workflow: start:
# identify_swaps', the bams of the samples table as they are (lib/mbv.py).
# The table's pools can have a '_': a row is found by its output's name


rule qtltools_mbv:
    input:
        bam=partial(get_bam_inputs, config=config),
        ref_snps=config['modules']['identify_swaps']['ref_vcf']

    output:
        (
            f"{config['modules']['identify_swaps']['mbv_out_dir']}"
            f"{config['modules']['identify_swaps']['fold_struct']}"
            f"{config['modules']['identify_swaps']['mbv_suffix']}"
        )
        

    params:
        # Per modality: 'mbv_extra_opt' (cDNA) or 'mbv_extra_opt_atac'
        extra_params=lambda wc: extra_opt(config, getattr(wc, "modality", None))

    resources:
        **get_resources("qtltools_mbv")

    envmodules:
        "qtltools/1.3"

    # Use one of the below
    wildcard_constraints:
        # donor=r"(?<=cDNA_|ATAC_).+" #WILDCARDS # For multiome
        # donor=r"(?:.*)(?<=\/)([^/_]*)", #WILDCARDS # Match everything except the last '/', donor var should not contain '/' and '_'
        # donor=r"[^.]+",
        pool=r"[^/]+" if starts_at_mbv(config) else r"[^_]+"

    shell:
        """
        QTLtools mbv --bam {input.bam} --out {output} --vcf {input.ref_snps} {params.extra_params}
        """