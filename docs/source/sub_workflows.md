# Overview of the Pipeline
To set up the pipeline for a project:

1. List the pools to run (see {ref}`how <sub_workflows:Wildcard Processing>`).
2. Pick what the run does: `workflow: aligner`, `start` and `until` (see {ref}`Selectable Modules <sub_workflows:Selectable Modules>`).
3. Set the folder structures (`fold_struct*`) and output dirs of the stages that run, in their `modules:` block.
4. Check the parameters of the programs to be run (`new_config.yaml`; `new_config.example.yaml` has every key).
5. Do a dry run (`snakemake -n`) and check its jobs and paths.

# Wildcard Processing
The `{pool}` wildcard takes its values from one list file, which depends on where the run starts:

| `workflow: start` | Pools (and donors) come from |
|---|---|
| `align` | the [fastq list](optional_inputs.md#fastq-list) (`experiment: inputs: select_fastqs`): a text file with one pool per line, as `<pool>-cDNA` or `<pool>` |
| `split_bams` | the pools of the [external labels](optional_inputs.md#external-donor-labels), the [pools table](optional_inputs.md#pools-table-bamstsv) or the [swap correction file](optional_inputs.md#swap-correction-file) |
| `identify_swaps` | the rows of the [MBV samples table](optional_inputs.md#mbv-samples-table-mbv_samplestsv) |
| `wasp` | the rows of the [WASP samples table](optional_inputs.md#wasp-samples-table-wasp_samplestsv) |

The `{donor}` wildcard of the per-donor stages is known only once a pool's cells have their donors (checkpoint `create_inp_splitBams`), or from the samples tables. `{modality}` is `cDNA`, and also `ATAC` for multiome and `HTO` for the hashing libraries.

A YAML file or a directory as `select_fastqs` (several wildcards) is still being reworked (see TODO).

```{eval-rst}
.. _selectable-modules:
```

# Selectable Modules
What a run does is set by three keys of `workflow` in the config:

- `aligner`: `STARsolo`, `cellranger` (cellranger count) or `cellranger_arc` (cellranger-arc count, multiome).
- `start`: the first stage to run.
- `until`: the last stage to run.

The stages have a fixed order, and a run does the ones from `start` to `until` (see [Stages](#stages) for what each does):

```text
align → cellsnp → demux → split_bams → identify_swaps
                                     → wasp
```

`identify_swaps` and `wasp` both follow `split_bams`; neither runs the other.

## `start`

| `start` | Begins with | Reads |
|---|---|---|
| `align` | the [fastqs](optional_inputs.md#fastq-files) | the [fastq list](optional_inputs.md#fastq-list) (`experiment: inputs: select_fastqs`) |
| `split_bams` | pooled bams that are already there | [donor labels from outside the pipeline](optional_inputs.md#external-donor-labels) (`split_by: input: external`) or the [swap correction file](optional_inputs.md#swap-correction-file) (`split_by: input: final`); the bams in the aligner's folders, or a [pools table](optional_inputs.md#pools-table-bamstsv) |
| `identify_swaps` | bams that are already there, checked as they are (one donor each) | the [MBV samples table](optional_inputs.md#mbv-samples-table-mbv_samplestsv) (`modules: identify_swaps: samples`) |
| `wasp` | per-donor bams that are already there | the [WASP samples table](optional_inputs.md#wasp-samples-table-wasp_samplestsv) (`modules: wasp: samples`) |

What each stage needs is in [Inputs of each stage](#inputs-of-each-stage). With a `start` other than `align`, no fastq list is read and keys left out of the config take the values of `new_config.example.yaml`, with the defaults of that start on top (`schema/split_bams_defaults.yaml`, `identify_swaps_defaults.yaml`, `wasp_defaults.yaml`).

## `start` and `until` together

| `start` | `until` | Stages run |
|---|---|---|
| `align` | `align` | alignment (or Picard's metrics) |
| `align` | `cellsnp` | alignment, cellSNP's pileup |
| `align` | `demux` | alignment, demultiplexing |
| `align` | `split_bams` | alignment, demultiplexing, per-donor bams |
| `align` | `identify_swaps` | alignment, demultiplexing, per-donor bams, QTLtools-mbv |
| `align` | `wasp` | alignment, demultiplexing, per-donor bams, WASP |
| `split_bams` | `split_bams` | per-donor bams |
| `split_bams` | `identify_swaps` | per-donor bams, QTLtools-mbv |
| `split_bams` | `wasp` | per-donor bams, WASP |
| `identify_swaps` | `identify_swaps` | QTLtools-mbv |
| `wasp` | `wasp` | WASP |

Any other pair stops the run at the config check, with the reason.

- **Alignment as a target.** From `start: align`, the alignment is always a target: the indexed bam, or Picard's metrics when `workflow: picard_metrics` is set (STARsolo only).
- **Demultiplexing.** `until` `split_bams`, `identify_swaps` and `wasp` from `start: align` need `experiment: demultiplexing: method` (`solo`, `vireo` or `both`). With external labels (`split_by: input: external`) the donors come from the labels and the demultiplexing is skipped. With `start: split_bams` and `split_by: input: final`, only the final h5ad of each pool is made before the split.
- **Genotype check or final bams.** `workflow: gt_check: yes` splits bams for the genotype check (the whole bam, or one chromosome); `no` splits the cell-filtered bams. `until: wasp` needs `no`.
- **Multiome.** With `aligner: cellranger_arc`, bams are split by the cDNA labels; `split_bams: modalities: [cDNA, ATAC]` splits the ATAC bams too. After a split, QTLtools-mbv reads the cDNA bams only; `start: identify_swaps` takes either modality.
- **Multi-VCF runs** (one vireo run per vcf column of `vcf_info`) set `experiment: demultiplexing: genotype: multi_vcf: true`, and go up to `until: demux`.

`helper_py_scripts/migrate_config.py` converts configs with the earlier `last_step` (e.g. `STARsolo_gt_demux_identify_swaps` → `aligner: STARsolo`, `until: identify_swaps`).

## Stages

| Stage | What it does | Outputs | Rules (`rules/`) | Config (`modules:`) |
|---|---|---|---|---|
| `align` | Aligns each pool's fastqs with the `aligner` and indexes the bam. STARsolo runs can add Picard's GC-bias and RNA-seq metrics (`workflow: picard_metrics`). | one bam and count matrix per pool (two bams for multiome: gex and ATAC) | `STARsolo.smk`, `cellranger.smk`, `picard_metrics.smk` | `STARsolo`, `cellranger`, `cellranger_arc`, `picard` |
| `cellsnp` | cellSNP's pileup of each pool's cells over the SNPs of the VCF. With `until: cellsnp` it's the last step; `demux` with vireo runs it too. | cellSNP's folder per pool | `genotype_demux.smk` | `gt_demux` |
| `demux` | Assigns each cell to a donor: hashsolo on the HTO counts (kite; `method: solo`), vireo on cellSNP's pileup (`vireo`), or both. | an h5ad per tool, the final h5ad of each pool (`Donor_final`) and `final_demux_versions.tsv`; see [Demultiplexing outputs](#demultiplexing-outputs) | `kite.smk`, `calico_solo_demux.smk`, `genotype_demux.smk`, `demultiplex.smk` | `kite`, `hashsolo`, `gt_demux`, `demultiplex` |
| `split_bams` | Splits each pool's bam into one bam per donor, by this run's demultiplexing, the final h5ad or external labels. | `<split_bams_dir>gt_check/` or `final/`, one bam per pool and donor | `split_bams.smk` | `split_bams` |
| `identify_swaps` | QTLtools-mbv: matches each per-donor bam against every genotype of `ref_vcf`, which shows sample swaps. | `<mbv_out_dir>{pool}_{donor}_{modality}.bamstat.txt` | `identify_swaps.smk` | `identify_swaps` |
| `wasp` | WASP: removes the reads of each per-donor bam that map differently with the other allele (cDNA: STAR; ATAC: bwa-mem). The joined stats are a run of their own (target `wasp_stats`). | `<wasp_dir><modality>/<pool>/<final_donor>.after_wasp.bam` and its stats | `wasp/common.smk`, `wasp/rna.smk`, `wasp/atac.smk` | `wasp` |

More on each: [Splitting existing bams by the versions of the swap correction file](#splitting-existing-bams-by-the-versions-of-the-swap-correction-file), [Splitting bams by external donor labels](#splitting-bams-by-external-donor-labels), [ATAC bams of multiome](#atac-bams-of-multiome-split-per-donor), [QTLtools-mbv on existing bams](#qtltools-mbv-on-existing-bams) and [WASP filtering of per-donor bams](#wasp-filtering-of-per-donor-bams).

## Inputs of each stage

What you provide for each stage, besides the outputs of the stages before it. A run needs the inputs of every stage from `start` to `until`. Each input links to its format in [Input files](optional_inputs.md): the expected columns, their types and an example.

### Inputs of `align`

| Input | Config key | Required |
|---|---|---|
| [Fastq list](optional_inputs.md#fastq-list): the pools to run | `experiment: inputs: select_fastqs` | always |
| [Fastq files](optional_inputs.md#fastq-files) of each pool: cDNA, and ATAC for multiome | `experiment: inputs: fastqs_dir`, `R1_suffix`, `R2_suffix` (`multiome_suffix` for `cellranger_arc`) | always |
| [STAR index, GTF and overhang](optional_inputs.md#reference-files) | `modules: STARsolo: genome_pick` | `aligner: STARsolo` |
| [Barcode whitelist](optional_inputs.md#reference-files) | `references: whitelist` | `aligner: STARsolo` |
| [cellranger reference](optional_inputs.md#reference-files) | `modules: cellranger: ref` | `aligner: cellranger` |
| [cellranger-arc reference](optional_inputs.md#reference-files) | `modules: cellranger_arc: ref` | `aligner: cellranger_arc` |
| [Genome fasta and refFlat](optional_inputs.md#reference-files) | the aligner's build (`modules: STARsolo: genome_pick` or `modules: cellranger_arc` / `cellranger: ref`): `fasta`, `flat_ref` | `workflow: picard_metrics` (`gc` needs the fasta, `rnaseq` the refFlat) |
| [Pool info](optional_inputs.md#pool-info-vcf_info), 4 columns: a VCF per pool | `modules: gt_demux: vcf_info` | `modules: STARsolo: wasp: true` |

### Inputs of `cellsnp`

| Input | Config key | Required |
|---|---|---|
| The pooled bam and count matrix of `align` | the aligner's `bams_dir` and `fold_struct` | always (made by the run) |
| [Gene info](optional_inputs.md#reference-files) | the aligner's build: `gene_info_file` of `modules: STARsolo: genome_pick` or `modules: cellranger_arc` / `cellranger: ref` | always: the cells piled up are those passing QC |
| [Pool info](optional_inputs.md#pool-info-vcf_info) | `modules: gt_demux: vcf_info` | always |
| [Reference SNP sites](optional_inputs.md#reference-snp-sites) | `modules: gt_demux: genome_1k_ref` | runs without genotypes, a 2-column pool info file, or `pool_vcf_use` without `pileup` |
| A VCF per pool (the 4th column of the [pool info](optional_inputs.md#pool-info-vcf_info)) | `modules: gt_demux: vcf_info` | genotyped runs piling up the pool's own sites (`pool_vcf_use` with `pileup`) |

### Inputs of `demux`

| Input | Config key | Required |
|---|---|---|
| [Gene info](optional_inputs.md#reference-files) | the aligner's build: `gene_info_file` of `modules: STARsolo: genome_pick` or `modules: cellranger_arc` / `cellranger: ref` | always |
| [HTO fastq files](optional_inputs.md#fastq-files) | `experiment: inputs: fastqs_dir: HTO` | hashsolo (`method: solo` or `both`) |
| [Wet-lab sheet](optional_inputs.md#wet-lab-sheet) | `experiment: inputs: wet_lab_info` | hashsolo |
| [Barcode whitelist](optional_inputs.md#reference-files) | `references: whitelist` | hashsolo (kite) |
| The inputs of [`cellsnp`](#inputs-of-cellsnp) | | vireo (`method: vireo` or `both`), unless `reuse_cellsnp_dir` points to an earlier pileup |
| [Pool info](optional_inputs.md#pool-info-vcf_info): the number of donors of each pool | `modules: gt_demux: vcf_info` | vireo |
| Donor genotypes: the 4th column of the [pool info](optional_inputs.md#pool-info-vcf_info), or the [all-donor VCF](optional_inputs.md#all-donor-vcf) | `modules: gt_demux: vcf_info`, `donors_per_pool_file` | vireo with genotypes (`genotype: enabled: true`) |
| [Vireo donor-name converter](optional_inputs.md#vireo-donor-name-converter) | `modules: gt_demux: donorName_conv` | optional |
| [Swap correction file](optional_inputs.md#swap-correction-file) and its [versions](optional_inputs.md#demultiplex-versions) | `modules: demultiplex: swap_correction` | optional: final h5ads with confirmed donors |

### Inputs of `split_bams`

What the bams are split by is `modules: split_bams: split_by: input`:

| Input | Config key | Required |
|---|---|---|
| This run's demultiplexing (the inputs of [`demux`](#inputs-of-demux)) | `split_by: input: raw` or `h5ad` | `start: align` without external labels |
| [External donor labels](optional_inputs.md#external-donor-labels) | `split_by: external: file` and its columns | `split_by: input: external` |
| [Swap correction file](optional_inputs.md#swap-correction-file) and, for named versions, its [versions](optional_inputs.md#demultiplex-versions) | `modules: demultiplex: swap_correction` | `split_by: input: final`; with `start: split_bams` its pools are the run's |
| Pooled bams that are already there | the aligner's `bams_dir` and `fold_struct`, or the [pools table](optional_inputs.md#pools-table-bamstsv) (`split_by: external: pools`) | `start: split_bams` |
| [Regular chromosomes BED](optional_inputs.md#reference-files) | `references: reg_chr_bed` | final bams (`gt_check: no`); made from the genome fasta when missing |
| [Split-bam donor-name converter](optional_inputs.md#split-bam-donor-name-converter) | `modules: split_bams: donor_name_converter` | optional |

### Inputs of `identify_swaps`

| Input | Config key | Required |
|---|---|---|
| [Reference genotypes](optional_inputs.md#reference-genotypes-for-mbv) | `modules: identify_swaps: ref_vcf` | always |
| The per-donor bams of `split_bams` | `modules: identify_swaps: mbv_inp: vireo_outs` | after `split_bams` (made by the run) |
| [MBV samples table](optional_inputs.md#mbv-samples-table-mbv_samplestsv): bams of one donor each | `modules: identify_swaps: samples` | `start: identify_swaps` |

### Inputs of `wasp`

| Input | Config key | Required |
|---|---|---|
| [WASP samples table](optional_inputs.md#wasp-samples-table-wasp_samplestsv) | `modules: wasp: samples` | always; its `bam` column with `start: wasp` |
| [WASP genotype sets](optional_inputs.md#wasp-genotype-sets) | `modules: wasp: genotypes` | always, at least one |
| [WASP remap references](optional_inputs.md#wasp-remap-references) | `modules: wasp: rna: remap`, `atac: remap` | `start: wasp`, per modality in the table; after `split_bams` the aligner's by default |
| [WASP sample names](optional_inputs.md#wasp-sample-names) | `modules: wasp: sample_names` | optional: swap-corrected donors, or donors not named as in the genotypes |
| WASP's env module | `references: tools: wasp` (and `wasp_star`) | always |
| The per-donor bams of `split_bams` | `gt_check: no` | after `split_bams` (made by the run) |

# Sub-Snakemake workflows
The `Snakefile` checks the config and includes one rules file per part of the pipeline (`rules/`):

| File | Rules |
|---|---|
| `input_processing.smk` | Reads the list of pools (the values of the wildcards). |
| `produce_targets.smk` | The targets of **rule all**: the stages from `workflow: start` to `until`. |
| `resources.smk` | Memory (MB), time (minutes) and cores of every rule, in one table; `execution: resources` in the config overrides them. |
| `STARsolo.smk` | STARsolo and the bam index. |
| `cellranger.smk` | cellranger count and cellranger-arc count (multiome). |
| `picard_metrics.smk` | Picard's GC-bias and RNA-seq metrics (STARsolo runs). |
| `kite.smk` | The [kite](https://github.com/pachterlab/kite#kite-kallisto-indexing-and-tag-extraction) workflow: HTO counts. |
| `calico_solo_demux.smk` | hashsolo. |
| `genotype_demux.smk` | cellSNP and vireoSNP. |
| `demultiplex.smk` | An h5ad per demultiplexing tool (`demux_run_<tool>`) and the final h5ad of each pool (`demux_final`). See [Demultiplexing outputs](#demultiplexing-outputs). |
| `split_bams.smk` | Per-donor bams from the pooled bams, by hashsolo's or vireo's donors, the final h5ad or external labels; one set of rules per modality. |
| `identify_swaps.smk` | QTLtools-mbv. |
| `wasp/common.smk`, `wasp/rna.smk`, `wasp/atac.smk` | WASP filtering of per-donor bams (cDNA: STAR; ATAC: bwa-mem). |
| `deeptools.smk` | `multiBamSummary` and `plotCorrelation`; not a stage of `workflow: until`. |

# Demultiplexing outputs

Each demultiplexing run writes to its own sub-folder (`experiment: demultiplexing: run_tag` in the config, e.g. `wo_gt` or `w_gt_2`) of the calico_solo, cellSNP, vireoSNP, final count matrix and demultiplex info dirs. With `run_tag: null` the dirs are used as they are.

```{list-table} Demultiplexing rules
:header-rows: 1
:name: demux-rules-table

* - Rule
  - Outputs
* - `demux_run_solo`, `demux_run_vireo` (`demux_run_none` without demultiplexing)
  - An h5ad with the classification of one tool (QC stats in `uns['qc_stats']`) and the stats of that tool (`_hashsolo_stats.tsv` / `_vireo_stats.tsv`), in the tool's dirs.
* - `demux_final`
  - The final h5ad of each pool (`modules: demultiplex: demux_count_matrix_dir`, `modules: demultiplex: fold_struct`), with the donor of each cell in `Donor_final`; its basic stats (`_basic_stats.tsv`: QC and the demultiplex versions used) and its demultiplex info (basic and tool stats together, read by `update_logs.py`).
* - `collect_demux_versions`
  - `final_demux_versions.tsv` in `modules: demultiplex: demultiplex_info_dir`: one row per pool with the demultiplex versions used, whether the swap correction was applied, and the number of donors and of cells passing QC.
```

`demux_final` combines, for each pool:

1. the runs in its row of the swap correction file (`modules: demultiplex: swap_correction`), given as `<tool>:<run_tag>` (tool: `solo`, `vireo` or `both`) or as a name in `versions`, whose `donor_from` → `donor_to` columns rename the donors (an empty `donor_to`, or a `status_column` value other than True, marks the donor's cells `Removed`), else
2. the tools of this run and, with `add_to_previous`, the other tool from the run `modules: demultiplex: previous_run_tag`.

To split the bams by the final h5ad (e.g. after the swap correction), set `modules: split_bams: split_by: input: final`.

## Splitting existing bams by the versions of the swap correction file

When the bams and the demultiplexing runs already exist, a run can start at the split (`workflow: start: split_bams`) and take everything from the swap correction file, e.g.

```text
Sample   Donor_name  Solution  perc_het_consistency  ...  final_status  Version_used
Sample1  donor2      donA      0.953693              ...  True          w_gt
Sample1  donor3      donB      0.955703              ...  True          w_gt
Sample2  donor4      donC      0.960862              ...  True          w_gt
```

```yaml
workflow:
  start: split_bams
  until: split_bams
modules:
  demultiplex:
    swap_correction:
      file: swap_corrections.tsv
      pool_column: Sample
      version_column: Version_used
      donor_from: Donor_name
      donor_to: Solution
      status_column: final_status
      versions: demul_samples_annotate_h5ad_template.json
  split_bams:
    split_by:
      demux: vireo
      input: final
      external:
        pools: bams.tsv   # optional: bams outside the aligner's folders
```

- The pools are those of the file with a donor whose `status_column` is True (`True`, `yes` or `1`); the others aren't split (a warning). Donors not True are dropped (`Removed`), as an empty `donor_to` is.
- `versions` says what the names in `version_column` are: a JSON file whose `demultiplex_paths` gives each name's `demux` (h5ad) dir and, optionally, `info` (stats) dir, as in the h5ad annotation template (so the template and the run share them); or a map in the config, of each name to `<tool>:<run_tag>` (a run of this pipeline), or to `{demux, info, tool}`. Without it, the column holds `<tool>:<run_tag>`.
- In a version's dirs the file names follow the tool's `fold_struct` and `final_count_matrix_h5ad` (vireo: `<demux>Sample_<pool>-cDNA_STARsolo_vS_out.h5ad` and `<info>Sample_<pool>-cDNA_vireo_stats.tsv` with the example's values); the tool is `split_by: demux` unless the map gives one.
- Only `demux_final` (the final h5ads, in `modules: demultiplex: demux_count_matrix_dir`) and the split run. The bams are in the aligner's folders, or in the pools table (`split_by: external: pools`), as with external labels; pools of the swap correction file missing from the table aren't split (a warning).
- Keys left out take the defaults of `schema/split_bams_defaults.yaml`, as below.

Split bams go to a sub-folder of `inp_split_bams_dir`, `split_bams_dir`, `per_donor_split_log_dir` and `new_temp_dir`: `gt_check/` for genotype checks (`workflow: gt_check: yes`; the whole bam, or the one subset to `subset_chr`) and `final/` otherwise (the bam filtered by cell barcode).

## Splitting bams by external donor labels

Bams can be split by donor labels made outside the pipeline, e.g. a pooled h5ad annotated after the analysis of many pools. The file has, for each cell, its donor and its pool of origin:

- a pooled h5ad: obs columns (the barcodes are the obs names, unless `barcode_column` is set), or
- a table (`.csv`, or tab-separated `.tsv` / `.txt`; optionally `.gz`), one row per cell:

```text
barcode                     individualID   pool_of_origin
NPSAD-P12_L1_AAACCTGAGC-1   R1234567       P12
```

To split the bams the pipeline aligned earlier (in the aligner's `bams_dir`, named by its `fold_struct`), without aligning or demultiplexing again:

```yaml
workflow:
  aligner: STARsolo
  start: split_bams
  until: split_bams     # or identify_swaps
  gt_check: no          # yes: bams for genotype checks

modules:
  split_bams:
    split_by:
      input: external
      external:
        file: projdir/pooled_annotated.h5ad
        donor_column: individualID
        pool_column: pool_of_origin
        barcode_column: null
        # From the file's unique barcodes to the bam's CB tags
        barcode_transformations:
          - {type: pythonic, operation: split, by: "_"}
          - {type: pythonic, operation: select_index, index: -1}
        # From the file's pool names to the bams' {pool}, e.g. P12 -> NPSAD-P12
        pool_transformations:
          - {type: regex, pattern: "^", replacement: "NPSAD-"}
```

With `start: align`, the pools are aligned first and then split by the labels (no demultiplexing). The transformation steps are those of the h5ad annotations (`schema/demul_samples_annotate_h5ad.schema.json`): `pythonic` (`lower`, `upper`, `title`, `strip`, `rstrip`, `lstrip`, `split` / `join` with `by`, `select_index` with `index`, `select_range` with `start` / `end`, `replace` with `old` / `new`) and `regex` (`pattern`, `replacement`, optional `flags`). E.g. to add cellranger's `-1`: `{type: regex, pattern: "$", replacement: "-1"}`.

The jobs:

1. `normalize_external_labels` (checkpoint) reads the labels once, applies the steps and drops doublets, negatives and unassigned cells: `inp_split_bams_dir/external_labels.tsv` (pool, Subj_ID, barcodes). Its log lists the cells and donors of each pool and example barcodes. Pools without a bam stop the run (`start: split_bams`).
2. `create_inp_splitBams` writes each pool's donor hash file (`donor_name_converter` and `min_cells_per_donor` apply).
3. `check_external_barcodes` stops the run if the hash file's barcodes don't look like the bam's CB tags, before any bam is filtered or split: when fewer than `split_by: external: min_barcode_fraction` (default 2%) of the first 200,000 reads with a CB tag are from the labelled cells. A format mismatch gives ~0%; a pool with few labelled cells can be near 5%, so if a pool fails while its barcodes look like the bam's, check its fraction on more reads (`--min_fraction 0`, see Helper scripts) and lower the key.
4. `bamfilt_by_CB` / `filt_chr_bams` and `split_bams` as for the other inputs.

### Bams outside the aligner's folders (pools table)

When the bams aren't where the aligner's `bams_dir` and `fold_struct` put them, e.g. `root/dayA/samp1/`, `root/dayB/samp3/`, list them in a pools table (`split_by: external: pools`, with `start: split_bams`). Columns: `pool`, `bam` and, optionally, `bai` (default: `<bam>.bai`); tab-separated, or comma-separated for `.csv`:

```text
pool    bam
samp1   /abs/root/dayA/samp1/samp1_Aligned.sortedByCoord.out.bam
samp3   /abs/root/dayB/samp3/samp3_Aligned.sortedByCoord.out.bam
```

```bash
{ printf 'pool\tbam\n'; for b in root/day*/samp*/*_Aligned.sortedByCoord.out.bam; do printf '%s\t%s\n' "$(basename "$(dirname "$b")")" "$(realpath "$b")"; done; } > bams.tsv
```

```yaml
workflow:
  start: split_bams
  until: split_bams
modules:
  split_bams:
    split_by:
      input: external
      external:
        file: projdir/cellBC_vs_origin.txt
        pool_column: origin
        barcode_column: barcode
        pools: projdir/bams.tsv
```

That can be the whole config: with `start: split_bams`, keys left out take the values of `new_config.example.yaml`, with `schema/split_bams_defaults.yaml` on top (no demultiplexing, Picard metrics or genotype check; `aligner: STARsolo`; `donor_column: individualID`; the barcode steps keep the part after the last `_`). No fastq list is read. Set what differs, e.g. the output dirs of `modules: split_bams` (default `projdir/...` in the run's dir), `barcode_transformations: []` when the labels' barcodes are the CB tags, or `gt_check: yes` with `gt_demux: vcf_info`. Runs from the fastqs (`start: align`) get no defaults.

- The `pool` names are the labels' pools after `pool_transformations`; they can't contain `/`. Pools of the labels missing from the table aren't split, with a warning (e.g. when only some bams were kept, for disk space); the run stops when none of them is in the table. Pools in the table whose bam or bai is missing stop the run (listed); pools only in the table aren't split (noted once).
- The bams are only read: the cell-filtered and chromosome-subset bams (`filt_bam`, `short_bam`) go to `split_bams: temp_dir` (`<temp_dir><pool>/<pool>_filt.bam`) instead of next to the bam.
- `workflow: aligner` still sets the barcode format (cellranger's `-1`). For multiome (`cellranger_arc`), `bam` is the gex bam, and the ATAC bams (with `split_bams: modalities: [cDNA, ATAC]`) go in the columns `atac_bam` and, optionally, `atac_bai`; their derived bams are `<temp_dir><pool>/<pool>_ATAC_filt.bam`.

## ATAC bams of multiome, split per donor

`modules: split_bams: modalities: [cDNA, ATAC]` (default `[cDNA]`) also splits the ATAC bam of each multiome pool (`workflow: aligner: cellranger_arc`), by the same donor labels as the gex bam: the cDNA demultiplexing (vireo's cDNA output, or its h5ad / final h5ad), or the external labels (`split_by: input: external`). Splitting by the ATAC demultiplexing is a TODO item.

- cellranger-arc writes the ATAC reads' `CB` tags in the gex barcode space, so the labels' barcodes select the same cells. Rule `check_barcodes_atac` checks this on the first reads of each ATAC bam before the split (as `check_external_barcodes` does for external labels), and stops the run when too few match.
- `bamfilt_by_CB_atac` keeps every read of the cells, with no MAPQ filter: per-read filtering would leave mates without their pair, which paired-end WASP discards. `split_bams_atac` then splits per donor, as for the gex bam (BED and mito filtering included).
- The per-donor ATAC bams go to `fold_struct_bams` with its `{modality}` filled with `ATAC`, or under an `ATAC/` folder in front when it has none, e.g. `<split_bams_dir>ATAC/Sample_P1-cDNA/D1.bam`.

```yaml
workflow:
  aligner: cellranger_arc
  until: split_bams        # or wasp
  gt_check: no
modules:
  split_bams:
    modalities: [cDNA, ATAC]
```

## Per-donor bams named by the swap correction file (stand-alone)

`helper_py_scripts/donor_bams.py` (not a pipeline rule yet, see TODO) takes split per-donor bams and names them by the swap correction file: each row's pool and donor (`--donor_column`, the name of the split bam, e.g. the vcf ID) get a name (`--name_column`, e.g. individualID). A name with one bam is linked to `<out_dir>/<name>.bam` (hard link; a symlink across filesystems, `--copy` to copy); a name with bams of several pools is merged (`samtools merge`) into one, each read with a read group of its pool (`RG:Z:<pool>`, as the same cell barcode in two pools is two cells). Donors with an empty name, or a `--status_column` value other than True / yes / 1, are dropped.

```bash
python3 helper_py_scripts/donor_bams.py --swap final_swap_correction.csv \
    --pool_column pool --donor_column vcf_id --name_column individualID \
    --status_column final_status \
    --bams 'projdir/STARsolo_split_filt_bams/final/Sample_{pool}-cDNA/{donor}.bam' \
    --out_dir projdir/donor_bams/ --threads 8 --dry_run
```

- `--keep_apart tissue`: merge only the bams that also share these columns (the same donor from different tissues or conditions), as `<name>_<tissue>.bam`
- `--no_combine`: never merge; each bam is linked to `<out_dir>/<name>/<pool>.bam`
- `--dry_run` prints the plan; otherwise it is written to `<out_dir>/manifest.tsv` (output, action: link / copy / merge / dropped, source bams, pools, donors). Missing bams are all listed before anything is written; bams with different references (`@SQ`) aren't merged; outputs that exist are kept unless `--force`

## QTLtools-mbv on existing bams

`workflow: start: identify_swaps` (with `until: identify_swaps`) runs QTLtools-mbv on bams that are already there, as they are: no alignment, demultiplexing or split, and no donor labels. Each bam of the samples table (`modules: identify_swaps: samples`) is checked against every genotype of `ref_vcf`. It is for bams of one donor each, e.g. the bams of cellranger, cellranger-arc or STARsolo runs of samples that weren't pooled, or per-donor bams split earlier. A pooled bam of several donors matches none of them well; split it first (`start: split_bams`, `until: identify_swaps`).

The samples table, tab-separated (or comma-separated for `.csv`), one row per bam:

| column | |
|---|---|
| `pool` | the pool (or sample); no `/` |
| `bam` | the bam, coordinate-sorted and indexed |
| `donor` | optional: the donor; no `/`. Empty, or no column: the pool |
| `modality` | optional: `cDNA` or `ATAC` (any case). Empty, or no column: `cDNA` |
| `bai` | optional; default `<bam>.bai` |

`helper_py_scripts/make_wasp_samples.py --mbv` writes this table from the bams' path patterns (see [Helper scripts](helper_scripts.md)).
Multiome samples of one donor each, both bams of cellranger-arc:

```text
pool	modality	bam
S1	cDNA	/path/to/S1/outs/gex_possorted_bam.bam
S1	ATAC	/path/to/S1/outs/atac_possorted_bam.bam
S2	cDNA	/path/to/S2/outs/gex_possorted_bam.bam
S2	ATAC	/path/to/S2/outs/atac_possorted_bam.bam
```

```yaml
workflow:
  start: identify_swaps
  until: identify_swaps

modules:
  identify_swaps:
    samples: mbv_samples.tsv
    ref_vcf: /path/to/genotypes.vcf.gz       # bgzipped, indexed
    mbv_out_dir: projdir/qtltools_mbv/
    mbv_extra_opt: "--filter-mapping-quality 150"      # cDNA rows; null: none
    mbv_extra_opt_atac: "--filter-mapping-quality 30"  # ATAC rows; null: none
```

That can be the whole config: keys left out take the values of `new_config.example.yaml`, with `schema/identify_swaps_defaults.yaml` on top (no demultiplexing, Picard metrics or genotype-check split). No fastq list is read, and `workflow: aligner` and `mbv_inp` aren't used.

- Each row's output is `<mbv_out_dir><fold_struct><mbv_suffix>`, with its pool, donor and modality in `fold_struct`: by default `<mbv_out_dir>S1_S1_cDNA.bamstat.txt` and `S1_S1_ATAC.bamstat.txt` above (the donor is the pool). Two rows can't have the same output.
- Pool and donor names can have a `_` here (not in runs that split the bams, where the rule's `{pool}` can't).
- A missing bam or bai stops the run at planning, all listed.
- cDNA and ATAC rows go in one run, each with its own options: `mbv_extra_opt` for cDNA and `mbv_extra_opt_atac` for ATAC. They differ in the mapping quality filter. STAR gives uniquely mapped reads 255, so the cDNA default keeps those (`--filter-mapping-quality 150`). bwa-mem, which aligns cellranger-arc's ATAC reads, gives 60 at most, so the ATAC default is 30, the threshold cellranger-arc uses for its fragments.

## WASP filtering of per-donor bams

Each per-donor bam is filtered with [WASP](https://github.com/bmvdgeijn/WASP)'s mapping pipeline: reads over the donor's heterozygous SNPs are remapped with the alleles swapped and kept only if they map back to the same place (no allele-specific mapping bias), along with the reads over no SNP. This is different from STARsolo's own WASP mode (`modules: STARsolo: wasp`, the `vW` tag at alignment). Two modalities:

| modality | bams | remapping | duplicates | settings |
|---|---|---|---|---|
| `cDNA` | sc/snRNA-seq and the RNA (GEX) part of multiome (STARsolo, cellranger, cellranger-arc) | STAR (two-pass) | kept | `modules: wasp: rna` |
| `ATAC` | the ATAC part of multiome (cellranger-arc) | bwa-mem `-M -Y`, as `psychad_multiome_wasp.R`; always paired-end | the reads cellranger-arc marked (`0x400`, per cell barcode) are removed after WASP (`drop_duplicates: marked`) | `modules: wasp: atac` |

Two ways to run it:

- `workflow: until: wasp`: after `split_bams`, on this run's split bams (`gt_check: no`: the final, cell-filtered bams) of each modality of `split_bams: modalities` (ATAC: see [ATAC bams of multiome](#atac-bams-of-multiome-split-per-donor)). It follows any `split_bams` input, including external labels and `start: split_bams`.
- `workflow: start: wasp` (with `until: wasp`): on per-donor bams that are already there, listed in the samples table, e.g. the gex and ATAC bams of cellranger-arc runs of one donor each. No alignment or demultiplexing; keys left out take the defaults of `new_config.example.yaml` with `schema/wasp_defaults.yaml` on top.

### Layout (one modality per pipeline later)

The rules are split so that a pipeline of one modality takes only its part:

```text
lib/wasp.py               samples table, genotype sets, paths (every modality)
lib/wasp_modality.py      what differs per modality: remap reference, paired-end, duplicates
rules/wasp/common.smk     wasp_snp2h5, wasp_check_inputs, wasp_stats, input functions,
                          wasp_prepare_<rna|atac>, wasp_finish_<rna|atac>
rules/wasp/rna.smk        wasp_remap_rna  (STAR)
rules/wasp/atac.smk       wasp_remap_atac (bwa-mem)
rules/wasp/h5ad.smk       wasp_correct_h5ad, wasp_h5ad (WASP counts of processed h5ads, cDNA)
lib/wasp_h5ad.py          its input table and paths
helper_sh_scripts/wasp_donor.sh   per-donor steps shared by both (prepare / finish)
```

sc/snRNA-seq: `common.smk` + `rna.smk`; scATAC: `common.smk` + `atac.smk`; multiome: all three.

### The samples table

`modules: wasp: samples`, tab-separated (or comma-separated for `.csv`), one row per donor bam; `helper_py_scripts/make_wasp_samples.py` writes it from per-donor bams, or from the bams of libraries that aren't multiplexed, with the pool as the donor (see [Helper scripts](helper_scripts.md)):

| column | |
|---|---|
| `pool` | pool (no `/`) |
| `donor` | donor (no `/`) as the final demultiplexing named it: after `split_bams`, the split bam's donor (e.g. its vcf ID) |
| `final_donor` | optional: the donor after swap correction (no `/`), which names the output bam (once per pool and modality). Empty, or no column: from `modules: wasp: sample_names`, else the donor; with the column in neither table, a warning says no swap corrections are assumed |
| `modality` | optional: `cDNA` or `ATAC`. Empty, or no column: with `start: wasp`, `cDNA`; after `split_bams`, every split modality of the donor (a row of the donor's own modality wins) |
| `vcfID` | the final donor's genotype sample ID(s) in its genotype set (`sample` is read too), separated by `;` (or `,` in a tab-separated table), no whitespace in an ID: written one per line to the `--samples` file of `find_intersecting_snps.py`. Optional: empty, or no column, takes the ID from `modules: wasp: sample_names`, else the final donor's name |
| `bam`, `bai` | `start: wasp` only: the per-donor bam (`bai` defaults to `<bam>.bai`) |
| `genotype_set` | which `modules: wasp: genotypes` set, with more than one |

```text
pool    donor   final_donor  vcfID       bam
P1      D1      D1           GENO_0001   /data/split/Sample_P1-cDNA/D1.bam
P1      D2      D3           GENO_0003   /data/split/Sample_P1-cDNA/D2.bam
```

Multiome samples of one donor each (`start: wasp`), both bams of cellranger-arc:

```text
pool    donor   final_donor  vcfID       modality  bam
S001    S001    S001         NDA_0001    cDNA      /data/arc/S001/outs/gex_possorted_bam.bam
S001    S001    S001         NDA_0001    ATAC      /data/arc/S001/outs/atac_possorted_bam.bam
```

After `split_bams`, split donors not in the table aren't filtered (a warning); none at all for a modality stops the run. With `start: wasp`, a missing bam or bai stops the run, all listed.

The bams are split by the final demultiplexing, while swap corrections are only applied to the h5ad files so far. `modules: wasp: sample_names` gives each demultiplexed donor its final (swap-corrected) donor and that donor's VCF ID, instead of filling `final_donor` and `vcfID` row by row: columns `pool`, `donor` (empty: every donor of the pool, e.g. one donor per pool, named after the pool), `final_donor` and `vcfID`. See [Optional input files](optional_inputs.md#wasp-sample-names).

### Genotypes

Named sets (e.g. one for WGS, one for SNP arrays), each:

- `h5_dir`: a folder with WASP's `snp_index.h5`, `snp_tab.h5` and `haps.h5` (made once with WASP's `snp2h5`), or
- `vcf` (a pattern of per-chromosome `.vcf.gz` or `.vcf` files with `{chrom}`, e.g. `myVcf_{chrom}.vcf.gz`) and `chrom_sizes` (chromosome and length, `snp2h5 --chrom`; `{chrom}` takes its names, and chromosomes with no file are left out): rule `wasp_snp2h5` makes the h5 files once (`<wasp_dir>genotypes/<set>/`) with `snp2h5`, from all the VCFs' samples and sites. See [the genotype sets](optional_inputs.md) for the file requirements.

### Configuration

```yaml
references:
  tools:
    wasp: wasp/2021-04     # env module that sets WASP_HOME (its scripts are under it); its python needs pysam and PyTables
modules:
  wasp:
    samples: wasp_samples.tsv
    genotypes:
      main:
        h5_dir: /path/to/snp2h5_output/
      # chip: {vcf: '/path/to/myVcf_{chrom}.vcf.gz', chrom_sizes: /path/to/chromInfo.hg38.txt}
    rna:                     # cDNA bams
      remap:
        genome: null         # STAR index; null: the aligner's reference (start: wasp: required)
        gtf: null            # null: STARsolo's genome_pick gtf when the genome is the aligner's
        extra_params: null   # more STAR options (the STAR module: references: tools: wasp_star, null: star)
      paired_end: false      # true for paired-end GEX reads; 10x 3': false
    atac:                    # ATAC bams (multiome)
      remap:
        bwa_index: null      # bwa-indexed fasta; null: <cellranger-arc reference>/fasta/genome.fa (start: wasp: required)
        extra_params: "-M -Y"
      drop_duplicates: marked   # or none
    wasp_dir: projdir/wasp_bams/
    work_dir: projdir/wasp_tmp/   # large temporary files, kept between a donor's jobs: a place with space
```

The remap references must be those the bams were aligned to: by default STARsolo's `genome_pick` (with its gtf), or the `star` folder of the cellranger / cellranger-arc reference (see `config_caveats.md`), and for ATAC the cellranger-arc reference's `fasta/genome.fa` (`cellranger-arc mkref` indexes it for bwa). With `start: wasp`, each modality in the table needs its own (`rna: remap: genome`, `atac: remap: bwa_index`). Configs from before ATAC WASP had `remap` and `paired_end` directly under `modules: wasp`: `helper_py_scripts/migrate_config.py` moves them under `rna`.

### Jobs

1. `wasp_snp2h5` (sets given as per-chromosome VCFs only).
2. `wasp_check_inputs`, once: every `sample` of the table is in its set's `haps.h5`, so a wrong ID stops the run before the long jobs.
3. Per donor bam, three jobs (cDNA as `genesis_wasp.R`, ATAC as `psychad_multiome_wasp.R`), so a failed one is rerun alone, on the files the one before left:
   - `wasp_prepare_rna` / `wasp_prepare_atac`: `helper_sh_scripts/wasp_donor.sh prepare` checks that the bam and the genotypes have chromosomes in common (as WASP matches them: as they are, or with the `chr` prefix added or stripped) and runs `find_intersecting_snps.py` (`--is_paired_end` for ATAC).
   - `wasp_remap_rna` / `wasp_remap_atac`: the remapping, STAR (two-pass, `NH HI AS nM NM MD`; a gzipped gtf is unzipped into its scratch dir for it and removed when STAR is done or fails), or `bwa mem` of the pairs.
   - `wasp_finish_rna` / `wasp_finish_atac`: `wasp_donor.sh finish` runs `filter_remapped_reads.py`, `samtools merge` with the reads over no SNP, `sort` (ATAC: then `samtools view -F 0x400`), `index`, `flagstat` of the bam before and after, the ref and alt alleles of the reads WASP tested, before and after its test (`wasp_allele_counts.py`, over the donor's heterozygous SNPs as WASP reads them; ATAC without the duplicates), and the donor's stats, then removes the donor's work dir. If the allele counts fail, the log has a warning and the stats are without them; the bam is made as before.

   The files between them are Snakemake `temp()` files in the donor's work dir: the fastqs are removed once remapped, the rest when `finish` is done; a run after the outputs are made doesn't make them again. Each job holds one `wasp_slots`: `workflow_profile/config.yaml` sets `resources: wasp_slots=100`, so at most 100 run at a time, of both modalities and all three steps (`--resources wasp_slots=N` on the command line to change it). A donor's work dir stays between its jobs, also while it holds no slot, so `work_dir` needs room for the donors waiting between steps too. By default (`execution: resources`): `wasp_prepare_*` 1 core, 16 GB, 12 hours; `wasp_remap_rna` 6 cores, 18 GB, a day; `wasp_remap_atac` 8 cores, 24 GB, a day; `wasp_finish_*` 4 cores, 12 GB, 12 hours.
4. `wasp_stats`, a run of its own (not part of the donors' runs): the table, summary and plots of every donor in each modality's folder (`wasp_stats.py summarize --collect <wasp_dir><modality>/`), whatever the config's samples table lists, so donors run in batches (one samples table, then the next, into the same `wasp_dir`) all end up in it. A batch's run neither makes nor waits for them. Run it after the batches (or between them, to look) with any batch's config; only its `wasp_dir` is used:

   ```bash
   snakemake wasp_stats --configfile wasp_config.batchN.yaml --profile <cluster profile> --workflow-profile workflow_profile --use-conda
   ```

   It declares no files (the donors' stats files would tie it to their jobs, whose donors another batch's table doesn't have), so it runs every time it's asked for. Its files are written to a temporary name and moved into place, so a reader never sees half of one. Each run writes its own log, named by its start time (`<wasp_dir>logs/wasp_stats.<YYYYmmdd_HHMMSS>.log`, so earlier runs' logs are kept): when it started and ended, the host, the pipeline's folder and commit, the config file(s), and per modality every donor stats file it joined (with its modification time) and the files it wrote. Snakemake's job log says where it is, and so does a failure.

Outputs, under `wasp_dir`, per modality (`cDNA/`, `ATAC/`) and pool, as the split bams, so the same final donor in several pools isn't overwritten (`<final_donor>` is the swap-corrected donor, see the samples table):

```text
<modality>/<pool>/<final_donor>.after_wasp.bam(.bai)
<modality>/<pool>/stats/<final_donor>.wasp_stats.tsv, .before_wasp.flagstat, .after_wasp.flagstat
                        (ATAC also .wasp_with_duplicates.flagstat: after WASP, before removing duplicates)
<modality>/<pool>/logs/<final_donor>.find_intersecting_snps.log, .star_remap.log (ATAC: .bwa_remap.log), .filter_remapped_reads.log
<modality>/wasp_stats.tsv     one row per donor bam in the folder, all batches (pool, donor, final_donor, modality, sample: the vcfIDs, ...)
<modality>/wasp_summary.tsv   mean, median, sd, min, max of each summary_* column
<modality>/wasp_plots.pdf     page 1: histograms (with a kernel density) of the columns that tell donors
                              apart: input, sent_for_remapping_pct, failed_remap_pct, removed_pct,
                              duplicates_removed_pct (ATAC), ref_allele_fraction; page 2: the reference
                              allele fraction of the reads WASP tested, before vs after its test
logs/wasp_stats.<YYYYmmdd_HHMMSS>.log   each wasp_stats run: when, commit, config, the files joined and written
```

The `find_intersecting_snps.log` has everything `wasp_donor.sh prepare` writes (the chromosome check, `samtools`, `find_intersecting_snps.py`), the `filter_remapped_reads.log` everything `finish` writes (`filter_remapped_reads.py`, `samtools`, the stats); a failed step ends its log with the command that failed. The donor's folder in `work_dir` (`<work_dir><modality>/<pool>/<final_donor>/`) holds the large intermediate bams and fastqs from its `prepare` job until its `finish` job succeeds, which removes it: `intersect/` (`prepare`'s files), `remapped.bam`, and `remap/` (STAR's own files, removed when STAR succeeds). A failed job's files are kept, for a look: its next try starts its own part afresh (`prepare` the whole folder, the remap job `remap/`), and the jobs before it aren't rerun.

The stats (`helper_py_scripts/wasp_stats.py`, as in `psychad_multiome_wasp.R`) are the reasons reads were set aside by `find_intersecting_snps.py` (`intersect_discard_*`), its kept and to-remap reads and SNP allele matches, `filter_remapped_reads.py`'s counts (`filter_*`), and the flagstat counts. The `summary_*` columns: `input` (mapped reads before), `no_snp_kept`, `sent_for_remapping`, `failed_remap` (bad + discarded), `final` (mapped reads after), `removed`, each also as `_pct` of `input`, and `ref_allele_fraction` of the reads over SNPs; with the allele counts (`alleles_before_*`, `alleles_after_*`) the same fraction for the reads WASP tested, before (`ref_allele_fraction_tested`) and after its test (`ref_allele_fraction_final`, `ref_allele_fraction_change`), and the % of ref and of alt bases it removed (`ref_removed_pct`, `alt_removed_pct`); for ATAC also `wasp_kept` (after WASP, before removing duplicates) and `duplicates_removed`, so `removed` splits into WASP's part and the duplicates'. Counts are reads, or pairs for paired-end bams (ATAC, or cDNA with `paired_end: true`).

### Usage

WASP only, from a samples table with bams:

```yaml
workflow:
  start: wasp
  until: wasp
references:
  tools:
    wasp: wasp/2021-04
modules:
  wasp:
    samples: wasp_samples.tsv
    genotypes:
      main:
        h5_dir: /path/to/snp2h5_output/
    rna:
      remap:
        genome: /path/to/STAR_index/
        gtf: /path/to/genes.gtf      # or genes.gtf.gz: unzipped for STAR, then removed
    atac:                      # with ATAC rows in the table
      remap:
        bwa_index: /path/to/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa
    work_dir: /path/with/space/wasp_tmp/
```

```bash
snakemake --configfile wasp_config.yaml --profile <cluster profile> --workflow-profile workflow_profile --use-envmodules --use-conda
```

After a run that split bams, the same config with `until: wasp` and a samples table without the bam column (`--rerun-triggers mtime` keeps the split bams from being remade when only the config changed).

#### Samples in batches

For a long list of samples, split the samples table into batches (same columns, some rows each) and run one batch after another, each with its own table and the same `wasp_dir`:

```yaml
modules:
  wasp:
    samples: wasp_samples.batch1.tsv   # then wasp_samples.batch2.tsv, ...
    wasp_dir: /path/to/wasp_bams/      # the same for every batch
```

```bash
snakemake --configfile wasp_config.batch1.yaml --profile <cluster profile> --workflow-profile workflow_profile --use-envmodules --use-conda
snakemake --configfile wasp_config.batch2.yaml --profile <cluster profile> --workflow-profile workflow_profile --use-envmodules --use-conda
```

Only the batch's own donors are run, and earlier batches' outputs are left as they are. Every donor's bam, index and stats are targets of the run, so a batch's donors are run whatever is already in `wasp_dir` (also with `--rerun-triggers mtime`). Put each donor in one batch only. A donor listed again in a later batch is redone, because that batch's input check (`checked_inputs.txt`, one per `wasp_dir`) is remade and every donor job of the batch depends on it. Its new stats replace the old ones, so it's still one row.

To finish a batch that stopped part-way after a later batch has run, don't rerun its table (its finished donors would be redone, as above): write the rows that aren't done yet to a table of their own and run that as another batch (see [Helper scripts](helper_scripts.md)):

```bash
python3 helper_py_scripts/make_wasp_samples.py --unfinished wasp_samples.batch1.tsv --wasp_dir /path/to/wasp_bams/ -o wasp_samples.batch1_rest.tsv
```

The batches don't make the joined stats (`wasp_stats.tsv`, `wasp_summary.tsv`, `wasp_plots.pdf`). Make them after the last batch, or at any time to look at the donors done so far, with any batch's config:

```bash
snakemake wasp_stats --configfile wasp_config.batchN.yaml --profile <cluster profile> --workflow-profile workflow_profile --use-conda
```

The target goes before `--configfile`: that option takes several files, so a target after it is read as a config file (`No such file or directory: 'wasp_stats'`). It joins every donor's stats file in `<wasp_dir><modality>/` of each modality, rows sorted by pool, then final donor, and runs each time it's asked for. Or make them by hand, without Snakemake:

```bash
python3 helper_py_scripts/wasp_stats.py summarize --collect /path/to/wasp_bams/cDNA -o /path/to/wasp_bams/cDNA
```

- Batches run one after another in the same folder. Snakemake locks a run's files, and batches share `checked_inputs.txt`, so a second run there at once stops with "Directory cannot be locked". The `wasp_stats` run declares no files, so it can run while a batch does; it joins the donors whose stats are there when it starts.
- To leave a donor out of the stats (a failed or dropped sample), remove its `<modality>/<pool>/stats/<final_donor>.wasp_stats.tsv` and remake them as above. Any stats file in that folder is counted, including ones from earlier runs.
- To see which donors a set of stats came from, read that run's log in `<wasp_dir>logs/`.
- Donors finished before the allele counts were added have no `ref_allele_fraction_tested` / `_final`: their rows show `NA` there and the before/after page of `wasp_plots.pdf` leaves them out.

Several datasets in one table, summary and plots:

```bash
python3 helper_py_scripts/wasp_stats.py summarize A4/wasp_bams/cDNA/wasp_stats.tsv A13/wasp_bams/cDNA/wasp_stats.tsv \
    --labels A4 A13 -o wasp_all/
```

### WASP counts of processed h5ads

The h5ads made from the aligner's counts (and processed since) still count the reads WASP removed. Rule `wasp_correct_h5ad` (`rules/wasp/h5ad.smk`, `helper_py_scripts/wasp_correct_h5ad.py`) adds, to a copy of each h5ad, its raw counts minus the UMIs WASP removed. Nothing in the h5ad is changed or recounted: cell types, clusters and the original counts stay, and only the cell × gene entries WASP touched differ. cDNA only: sc/snRNA-seq aligned by STARsolo, and the GEX part of multiome aligned by cellranger-arc.

For each bam pair of an h5ad:

1. The before bam (the one WASP read) and the after bam (the one it wrote) are read side by side by position, which gives the reads WASP removed. A read of the after bam that isn't in the before bam stops the job, and so does a cell with reads in the before bam and none left in the after bam: the before bam isn't the one WASP read.
2. A removed read's UMI (cell barcode, UMI, gene) is lost only if no read of it is left in the after bam (a second pass over the after bam).
3. The lost UMIs are subtracted from the h5ad's raw counts, floored at 0.

Reads that count are those the aligner counts: primary, MAPQ 255, a cell of the row, a UMI (`UB`) and one gene. With cellranger / cellranger-arc, also the `xf` tag: confidently mapped to a feature (bit 1, not bit 2), and only UMIs it counted (a read with bit 8).

The read's gene (`gene_source`) is found the same way in both bams:

- **`tag`:** the bam's `gene_tag` (`GX`). cellranger and cellranger-arc give intronic reads a `GX` too (with introns included, their default), so this fits their counts.
- **`gtf`:** the one gene of the GTF whose span (its first to its last exon) the read overlaps, on the read's strand (`gtf_strand`), as STARsolo counts `GeneFull`. A read in two genes counts for neither. STARsolo's `GX` is of `Gene` (exons only), so with `GeneFull` counts (snRNA-seq) the UMIs of intronic reads are subtracted only this way. The bams aren't changed.
- **`auto`** (default): `gtf` for STARsolo when `modules: STARsolo: count_matrix` is `GeneFull`, else `tag`.

The GTF is `gtf`, else the aligner's: STARsolo's `genome_pick` gtf, or `genes/genes.gtf(.gz)` of the cellranger / cellranger-arc reference. It has to be the GTF the bams were aligned with: the check shows a mismatch.

A run of its own, after WASP, with any config that has the input table (with `start: wasp`, the WASP run's config plus `modules: wasp: h5ad`):

```yaml
modules:
  wasp:
    h5ad:
      table: wasp_h5ad.tsv       # see below; helper_py_scripts/make_wasp_h5ad_table.py
      out_dir: projdir/wasp_h5ad/
      aligner: STARsolo          # or cellranger_arc; null: workflow: aligner
      counts_layer: counts       # raw counts: a layer, raw (adata.raw) or X
      gene_id_column: null       # var column of the Ensembl IDs; null: gene_ids, gene_id, gene_ID, ensembl_id, else var names
      barcode_column: null       # obs column of the barcodes; null: obs names
      gene_source: auto          # the reads' genes: tag, gtf, or auto (gtf for STARsolo GeneFull counts, else tag)
      gene_tag: GX               # gene_source tag
      gtf: null                  # gene_source gtf; null: the aligner's (STARsolo genome_pick gtf, cellranger genes/genes.gtf.gz)
      gtf_strand: forward        # gene_source gtf: as --soloStrand (forward, reverse, unstranded)
      check_cells: 100           # cells per bam pair checked against the h5ad's counts; 0: none
      min_check_r: 0.9           # the check's smallest correlation; 0: report only
```

```bash
snakemake wasp_h5ad --configfile wasp_config.yaml --profile <cluster profile> --workflow-profile workflow_profile --use-conda
```

The target goes before `--configfile` (as for `wasp_stats`). One job per h5ad (`envs/pysam.yaml`; by default 4 cores, one bam pair each at a time, 32 GB, 4 hours, more on a retry (up to 12 hours)). Outputs:

```text
<out_dir><name>.wasp.h5ad                    the h5ad, with
                                             layers['wasp_counts']     raw counts minus the removed UMIs
                                             obs['wasp_removed_umis']  UMIs subtracted from the cell
                                             obs['wasp_corrected']     whether a row of the table had the cell
                                             uns['wasp_correction']    the settings and the stats of each row
<out_dir>stats/<name>.wasp_h5ad_stats.tsv    one row per bam pair: reads, removed reads and UMIs, cells changed, cells_not_in_wasp, the check
<out_dir>stats/<name>.removed_umis.tsv.gz    cell, gene_id, removed_umis (every gene of the counts)
<out_dir>logs/<name>.log
```

Use `wasp_counts` (or pseudobulks of it, per donor and cell type) for allele-sensitive analyses such as QTL mapping, and normalize it as the original counts were. The cell annotations stay those of the original counts.

#### The input table

`modules: wasp: h5ad: table`, tab-separated (or `.csv`), one row per bam pair, i.e. per group of cells of an h5ad:

| column | |
|---|---|
| `h5ad` | the processed h5ad, with raw counts (`counts_layer`) |
| `before_bam` | the bam WASP read, coordinate-sorted: the aligner's bam of a library that isn't multiplexed, or a donor's split bam |
| `after_bam` | the bam WASP wrote: `<wasp_dir>cDNA/<pool>/<final_donor>.after_wasp.bam` |
| `name` | optional: names the outputs. Empty, or no column: the h5ad's file name without `.h5ad`. One name per h5ad, one h5ad per name: give one when the h5ads of different pools have the same file name |
| `aligner` | optional: `STARsolo`, `cellranger` or `cellranger_arc`, one per h5ad. Empty, or no column: `modules: wasp: h5ad: aligner`, else `workflow: aligner` |
| `obs:<column>` | optional, any number: the row's cells are those whose obs `<column>` has this value (e.g. `obs:Donor`; `obs:pool` too for an h5ad of several pools); empty: any value. No `obs:` column: every cell of the h5ad (one row per h5ad) |

A library that isn't multiplexed, from STARsolo's bam:

```text
h5ad                  before_bam                                                         after_bam
proc/S001.h5ad        projdir/STARsolo/Sample_S001-cDNA/S001-cDNA_Aligned.sortedByCoord.out.bam   wasp_bams/cDNA/S001/S001.after_wasp.bam
```

A pool, from the donors' split bams:

```text
name  h5ad                 before_bam                                                  after_bam                                  obs:Donor
P1    proc/P1_final.h5ad   projdir/STARsolo_split_filt_bams/final/Sample_P1-cDNA/D1.bam  wasp_bams/cDNA/P1/D1.after_wasp.bam   D1
P1    proc/P1_final.h5ad   projdir/STARsolo_split_filt_bams/final/Sample_P1-cDNA/D2.bam  wasp_bams/cDNA/P1/D2.after_wasp.bam   D2
```

`helper_py_scripts/make_wasp_h5ad_table.py` writes it for these two cases (see [Helper scripts](helper_scripts.md)).

#### Input notes

- **The before bam is the one WASP read, and only you can say which that is.** With `start: wasp` it's the `bam` column of the WASP samples table; after `until: wasp` it's that run's split bam (`final/`). A dataset that was split more than once (e.g. again to check it with QTLtools-mbv) has several bams per donor: give the one WASP read. A wrong one stops the job in two ways: reads of the after bam that it doesn't have, or a cell of the row with reads in it (10 or more) and none in the after bam, which WASP never read (e.g. a cell another demultiplexing version gave to this donor). A bam with more reads, but the same ones for the row's cells, gives the same result: reads of other cells are ignored (e.g. the pool's bam instead of the donor's split bam).
- **The after bam is named by the final donor** (after swap correction, the WASP samples table's `final_donor`), not always the split bam's donor. `make_wasp_h5ad_table.py` matches `<donor>.after_wasp.bam` and lists the WASP bams it couldn't match. Write those rows by hand.
- **Each row's cells must be the cells of its before bam.** For a split bam, these are the cells the demultiplexing gave to that donor. Select them with a donor column that holds exactly those cells (if the swap correction only renamed donors, the original or the corrected column both work, with the matching values). Cells in no row (doublets, unassigned, donors with no WASP bam) keep their counts, with `wasp_corrected` False. Two rows can't share a cell.
- **Barcodes** are matched on their sequence (the longest run of A, C, G, T, N), so a `-1` suffix (cellranger-arc's `CB` has it, STARsolo's doesn't) or a pool prefix in the obs names doesn't matter. A row must hold one library: the same sequence twice among its cells stops the job. Give an h5ad of several pools an `obs:` column of the pool. When the obs names aren't barcodes, `barcode_column` names the obs column that has them.
- **Raw counts only.** `counts_layer` is the layer of the raw (unnormalized) counts, `raw` for `adata.raw`, or `X`. Values that aren't whole numbers give a warning. With `raw`, `wasp_counts` has the genes of `var` (a layer has the h5ad's shape), and `removed_umis.tsv.gz` has every gene of `raw`, so it can be applied to the full matrix. Counts already corrected for ambient RNA (e.g. CellBender) get an approximate correction: some of the removed UMIs were taken out already.
- **Genes** are matched on the bam's `GX` or the GTF's `gene_id` (Ensembl IDs) against `gene_id_column`, also without a version suffix (`ENSG….5`). With the gene symbols as var names and no ID column, nothing matches and the check stops the job. cellranger-arc's h5ads also have the Peaks features: only the Gene Expression ones can match, and with a var `feature_types` column the check is of the Gene Expression features only.
- **STARsolo GeneFull counts (snRNA-seq).** STARsolo's `GX` is of `Gene` (exons), so intronic reads have no gene there. `gene_source: auto` takes the genes from the GTF when `count_matrix` is `GeneFull`. If the h5ad's counts aren't the config's `count_matrix` (e.g. GeneFull counts and `count_matrix: Gene`), set `gene_source` yourself. With `tag` and GeneFull counts the check shows fewer UMIs in the bam than in the h5ad (`check_ratio` well under 1), and the UMIs of intronic reads aren't subtracted.
- **The GTF** (`gene_source: gtf`) has to be the one the bams were aligned with: other gene versions or spans give other genes and a lower check. Its contigs may be named with or without `chr`. `gtf_strand` is STARsolo's `--soloStrand`: `forward` for 10x 3' and multiome GEX, `reverse` for 5' with the cDNA read alone. Genes with overlapping spans on the same strand take neither gene's reads, as in STARsolo (`GeneFull`; not `GeneFull_Ex50pAS` or `GeneFull_ExonOverIntron`, which prefer exons).
- **The check.** For `check_cells` random cells of each bam pair, the UMIs counted from the before bam are compared with the h5ad's raw counts: correlation `check_r` and the ratio of the totals `check_ratio`, in the stats. A correlation under `min_check_r` stops the job with no h5ad written: the stats file is still written, for a look. A ratio far from 1 means the counts aren't of the same reads (other genes, features or filters); STARsolo's multimapper or EM counts aren't in the bam's MAPQ 255 reads either.
- **What's declared.** The table and the h5ads are the job's inputs (ancient: a newer h5ad doesn't rerun it). The bams aren't, since the WASP bams would tie the job to the WASP rules of the run's samples table. The script checks they're there. After WASP remakes a bam, rerun with `--forcerun wasp_correct_h5ad`.
- **Time and memory.** Each bam pair is read about three times (before and after side by side, then the after bam again), roughly 10 to 30 minutes for a donor bam. The h5ad and its counts are in memory (as float32).

```{eval-rst}
.. autosummary::
  :nosignatures:

   demultiplex_helper_funcs._ret_htos_calico_solo  
```
