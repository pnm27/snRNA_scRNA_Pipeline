# WASP counts of processed h5ads ('modules: wasp: h5ad'; lib/wasp_h5ad.py,
# helper_py_scripts/wasp_correct_h5ad.py): the raw counts of each h5ad minus
# the UMIs WASP removed, as layers['wasp_counts'] (the original counts stay).
# cDNA only (sc/snRNA-seq with STARsolo, multiome GEX with cellranger-arc).
#
# A run of its own, after WASP, with the input table ('modules: wasp: h5ad:
# table'; helper_py_scripts/make_wasp_h5ad_table.py writes it for the usual
# cases), which names for every h5ad the bam WASP read and the bam it wrote
# of each group of cells:
#
#   snakemake wasp_h5ad --configfile <config> --use-conda ...
#
# One job per h5ad: <out_dir><name>.wasp.h5ad, stats/<name>.wasp_h5ad_stats.tsv,
# stats/<name>.removed_umis.tsv.gz and logs/<name>.log. The bams aren't
# declared (the WASP bams would tie it to the WASP jobs of the run's samples
# table): the script checks them, and a WASP bam made again needs the
# h5ad's job run again (--forcerun wasp_correct_h5ad).

from lib.wasp_h5ad import (
    h5ad_config, entry as wasp_h5ad_entry, targets as wasp_h5ad_targets,
    out_paths as wasp_h5ad_paths, log_path as wasp_h5ad_log, default_aligner,
    gene_source as wasp_h5ad_gene_source, gtf as wasp_h5ad_gtf,
)

WASP_H5AD = h5ad_config(config)


def _opt(flag, value):
    return f"{flag} {value}" if value not in (None, '') else ""


def _gtf_args(gtf):
    return f"--gtf {gtf} --gtf_strand {WASP_H5AD['gtf_strand']}" if gtf else ""


# Every h5ad of the input table
rule wasp_h5ad:
    input:
        lambda wc: wasp_h5ad_targets(config)


rule wasp_correct_h5ad:
    input:
        table = lambda wc: WASP_H5AD['table'],
        h5ad = lambda wc: ancient(wasp_h5ad_entry(config, wc.name)['h5ad']),
        # genes from the GTF ('gene_source': gtf; auto: STARsolo GeneFull counts)
        gtf = lambda wc: [ancient(g) for g in [wasp_h5ad_gtf(config, wc.name)] if g],

    output:
        **wasp_h5ad_paths(config)

    wildcard_constraints:
        name = r"[^/]+",

    log:
        wasp_h5ad_log(config)

    params:
        aligner = _opt('--aligner', default_aligner(config)),
        counts_layer = WASP_H5AD['counts_layer'],
        gene_id = _opt('--gene_id_column', WASP_H5AD['gene_id_column']),
        barcode = _opt('--barcode_column', WASP_H5AD['barcode_column']),
        gene_source = lambda wc: wasp_h5ad_gene_source(config, wc.name),
        gene_tag = WASP_H5AD['gene_tag'],
        gtf = lambda wc: _gtf_args(wasp_h5ad_gtf(config, wc.name)),
        check_cells = WASP_H5AD['check_cells'],
        min_check_r = WASP_H5AD['min_check_r'],
        # bam pairs read at a time
        threads = lambda wc, resources: resources.cpus_per_task,

    resources:
        **get_resources("wasp_correct_h5ad")

    conda: "../../envs/pysam.yaml"

    shell:
        r"""
        python3 helper_py_scripts/wasp_correct_h5ad.py --table {input.table} \
            --h5ad {input.h5ad} {params.aligner} --counts_layer {params.counts_layer} \
            {params.gene_id} {params.barcode} --gene_source {params.gene_source} \
            --gene_tag {params.gene_tag} {params.gtf} \
            --check_cells {params.check_cells} --min_check_r {params.min_check_r} \
            --threads {params.threads} -o {output.h5ad} --stats {output.stats} \
            --removed {output.removed} 2> {log}
        """
