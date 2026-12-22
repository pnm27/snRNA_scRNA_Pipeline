# Changelog

## Pipeline & Workflow

- Renamed workflows and sub-workflows for consistency:
  - `pheno_demux3.snkmk` → `genotype_demux.snkmk`
  - `demultiplex_no_argp.snkmk` → `demultiplex.snkmk`
  - `demul_samples_no_argp.py` → `demul_samples.py`
- Removed unused sub-snakefiles: `helper_functions.smk` and `analyse_vireo.smk`
- All resource requirements are now defined in one table in `rules/resources.smk`; rules use `**get_resources("<rule>")` (int, or `base + step * (attempt - 1)` with an optional `max`), and the config's `resources` block can override any rule. `cellSNP` / `vireoSNP` values can differ by VCF suffix (`by_vcf_suffix`). Removed the duplicated and unused `allocate_*` functions and the `# threads` comments for Snakemake < v8
- The config is validated against `schema/config.schema.yaml` at the start of every run; defaults fill in optional keys missing from older configs (e.g. `swap_correction_df`)
- Added dry-run tests (`tests/dryrun/run_dryruns.sh`) that check the DAG of each scenario in `tests/dryrun/scenarios/` without data or a cluster
- Global `wildcard_constraints` in the `Snakefile`: `pool` and `donor` can't contain `/`, `modality` is `cDNA|ATAC|HTO`, and `vcf_type` is one of the vcf columns of `vcf_info`
- Per-modality bam paths are looked up in `lib/modality.py` (`get_bam`, `get_cellsnp_inputs`, `get_umiTag`); the `filt_chr_bams*` rules are one loop over the modalities with a bam
- `create_inp_cellSNP`, `create_inp_splitBams` and `split_bams` pick their input with `branch()` (replacing `get_filt_barcodes`, `get_inp_splitBam` and `get_bam_to_split`)
- `rule all`'s targets come from a table of stages per `last_step` (`rules/produce_targets.smk`); combinations not supported yet raise a clear error
- Split bams (donor hash file, per-donor bams, logs, temp dir) go to `gt_check/` or `final/` sub-folders; `split_bams_dir2`, `per_donor_split_log_dir2`, `new_temp_dir2` and the `split_bams_proxy_dir*` keys are no longer used. Per-donor bams from earlier runs are outside these sub-folders, so move them in to avoid re-creating them
- Multiome split bams use vireo's cDNA output and the cDNA bam
- Fixed: `STARsolo_cellsnp` and split bams targets pointing at files no rule makes; multi-VCF targets (undefined `VCF_TYPE`); `identify_swaps` running only for the first donor of each pool; missing `SimpleNamespace` import for multiome; `bamfilt_by_CB` sharing one `{pool}_bc.txt` across pools
- Dry-run tests can mark the jobs up to the donor checkpoint as done (`# donors:`) to check per-donor jobs, and check expected errors (`# fails:`)
- Unit test for STARsolo's run time (`tests/unit/`)
- Added support for Snakemake ≥ v8:
  - Added `workflow_profile/config.yaml`, reflected in `run_snakemake.sh`
  - Replaced `threads` directive with `resources: cpus_per_task`
  - `lsf.yaml` retained for Snakemake < v8
- Standardized single wildcard name to `pool` (previously mixed: `num`, `id1`, `id2`); double wildcards retained
- Added `multiome_alignment` as a new module with `cellranger.smk` (currently supports cellranger arc count only)
- Consolidate demultiplexing into a single rule (combine all 4 `demux_samples_*` rules)
- Removed the `run` directives from the `kite`, `genotype_demux` (was `pheno_demux3`) and `STARsolo` rules
- Config options for extra command-line parameters of the tools (`extra_params`, `mbv_extra_opt`)
- Most of the parameter functions have been moved to `lib/params.py`.
- Most of the input functions have been moved to `lib/io.py`.
- Input file now supports a 2-columned (tab-separated) file containing *pool*, *SS_MEM*, where *SS_MEM* is RAM memory per thread/task.

---

## Demultiplexing (`demultiplex.smk` / `demul_samples.py`)

### Rule restructuring

- Split `demux_samples` into `demux_run_<tool>` (one h5ad per tool: `solo`, `vireo`, or `none` without demultiplexing) and `demux_final` (the final h5ad of each pool), with output paths in `lib/config_models.py` (`_output_cfg` removed)
  - `demux_final` combines the runs in the pool's row of the new swap correction file (`demultiplex.swap_correction`, versions as `<tool>:<run_tag>`), else this run's tools; it adds a `Donor_final` column, renamed by the swap correction file
  - `add_solo` / `add_vireo` take the other tool's run from `demultiplex.previous_run_tag` and no longer start from the earlier final h5ad
  - `demultiplex.demux_count_matrix_dir` (was only for `both`) now holds the final h5ads of all runs; new `fold_struct_final` (default `{pool}`)
  - `gt_demux_pipeline.swap_correction_df` is no longer used
  - With `create_final_h5ad: False`, solo runs now also stop at calico_solo's output, as vireo runs did
  - Resources: `demux_samples` → `demux_run` and `demux_final` (update `resources:` overrides in configs)
- New `run_tag` config key: each demultiplexing run writes to its own sub-folder of the calico_solo, cellSNP, vireoSNP, final count matrix and demultiplex info dirs
- Split the demultiplex info: `demux_run_<tool>` writes only its tool's stats (`_hashsolo_stats.tsv` / `_vireo_stats.tsv`) and keeps the QC stats in the h5ad (`uns['qc_stats']`); `demux_final` writes `_basic_stats.tsv` (QC and the versions used) and the combined info read by `update_logs.py`
- Swap correction versions can name runs of two tools, e.g. `solo:hto,vireo:w_gt`
- New rule `collect_demux_versions` writes `final_demux_versions.tsv` (demultiplex versions, swap correction, donors and cells passing QC per pool); multi-VCF runs get one table per `vcf_type` (`final_demux_versions_<vcf_type>.tsv`)
- Multiome demultiplexing runs once per pool (`demux_samples` ran once per modality and wrote the same h5ad twice)
- `split_bams_pipeline.split_by.input: h5ad` reads the h5ad of `split_by.demux` (it always read hashsolo's); new `input: final` splits by the final h5ad (`Donor_final`)
- Fixed `demul_samples.py` with calico_solo: `cols` used before being set, the classification run twice, and `args.pref` (doesn't exist)
- Fixed `create_inp_splitBam_consolidated.py` with an h5ad input crashing without `--demux_suffix` and keeping hashsolo's doublets and negatives
- Split the single `demux_samples` rule into three rules reflecting output type:
  - `demux_samples_solo`, `demux_samples_vireo`, `demux_samples_both`
- Added `demultiplex` config section for `demux_samples_both`
- Added `create_h5ad_only` rule for experiments not requiring demultiplexing (no new config option needed)
- Fixed `demux_type: null` (h5ad without demultiplexing) crashing; null, `none` and empty values are now handled by `get_demux_type()` in `lib/utils.py`
- Fixed `demux_type: both` targets not matching the single combined h5ad written by `demux_samples`; its demux info file now goes to `demultiplex.demultiplex_info_dir`
- Fixed doubled `{vcf_type}` directories in multi-VCF runs; `demux_samples` outputs now carry `_{vcf_type}` when their fold struct lacks it
- Fixed multiome `demux_samples` passing the same modality's vireo output twice (now ATAC and cDNA)
- Made `demux_info` parameter optional (previously positional) in the rule handling addition of new demux to a final count matrix
- Simplified shell scripts in `demux_samples` and `add_obs_to_final_count_matrix`
- `demux_info` parameter changed from positional to optional in the add-demux rule

### Functional additions

- Added `add_solo` / `add_vireo` config options to support running a second demultiplexing tool on top of an existing result
- Added config option to enable/disable h5ad creation during demultiplexing (useful as a switch during genotype checks)
- `demul_samples.py` now saves QC-failed genes in the final h5ad under `var` column `QC_pass`
- Added multiome demultiplexing support in `demux_samples_vireo` (set global `ONLY_VIREO`)
- Added multiome support in `demul_samples.py` via append mode for vireo
- Multiome: vireo's stats of each modality are named by it (`Doublets #cells_vs_atac`, `..._cdna`), so `update_logs.py` can tell them apart; they had the same names, and only the first (ATAC) was read
- `demultiplex_helper_funcs.py`:
  - Added support for annotating outputs using a JSON file
  - Created dataclass for custom outputs and views
  - Added a new parameter to the function `get_filename` to support latest demultiplexing info filenames.
  - Changed previously named function `process_swap_correction` to `final_demultiplex_version` due to the name being a misnomer.
  - Added a new `process_swap_correction` function which now processes donor name correction.
- Changed `vcf_type` wildcard to support both multi-vcf and multiome setups
- Function `ret_htos_calico_solo` now returns a tuple instead of a list
- `demul_samples.py` adds vireo's variant counts (pileup, matched to donor VCF, used) to the demux info, read from `vireo.log` next to `donor_ids.tsv` (function `vireo_log_stats`)
- hashsolo now runs via `scanpy.external` (deprecated: `solo-sc`)
- Add `--keep-going` parameter in `run_snakemake.sh` so that independent jobs get submitted even if some other job fails.

---

## Genotype Demultiplexing (`genotype_demux.smk`)

### cellSNP

- Simplified rule; now only runs `cellsnp-lite` (SNP filtering is better handled outside the pipeline)
- Added option to run without a reference VCF (1000 Genomes Project VCF is the minimum requirement)
- Added option to skip subsetting reference SNP VCFs
- Fixed UMI tag selection for multiome-ATAC
- Fixed barcode handling for multiome (appends `-1` suffix to match cellranger BAM barcodes)
- Replaced indexed array shell logic with `cmd_str_csnp` parameter function (was broken in Snakemake ≥ v8)
- Added `gt_demux_pipeline.pool_vcf_use` to use a per-pool vcf only for the pileup and/or for vireo (default: both)
- Memory/time scaling by `vcf_type` suffix now applies (`'vcf_type' in wildcards` checked wildcard values, so it never did)

### vireoSNP

- Replaced indexed array shell logic with `cmd_str_vireo` parameter function (was broken in Snakemake ≥ v8)
- `vcf_info` file is now expected to have headers
- Simplified command-line execution
- Added `gt_demux_pipeline.reuse_cellsnp_dir` to run vireo on the cellSNP outputs of a previous run
- vireo's output is now also written to `vireo.log` (rule `log`), next to `donor_ids.tsv`
- With a 2-column `vcf_info` and a genotyped run, vireo now gets `donors_per_pool_file` as donor genotypes (was the 1kGP sites VCF)
- Clear error when `vcf_info` (needed for `-N`) is missing

### `vcf_info` file specification

- **Must have headers**
- Accepted column orders:
  - Without genotypes: `pool, n_donors`
  - With genotypes (partial or full): `pool, n_donors, donor_names, vcf[, vcf2, vcf3, ...]`
- Deprecated `vcf_info_columns`, except `vcf_info_columns: vcf`, which names the vcf columns of multi-VCF runs (the values of `vcf_type`); column names are free but order is fixed as above
- `precursor_to_perPoolVcf.ipynb` now templates the `vcf_info` file

---

## BAM Splitting (`split_bams.smk`)

- Consolidated GT and non-GT versions of `split_bams` script
- `mito_file` moved from `output` to `params`; `bed_file` moved from `input` to `params`
- Major revisions to `create_per_donor_bams.bash`:
  - Consolidated GT and non-GT versions
  - More elegant mito file handling
  - Added argument parsing (with backward compatibility for positional args)
  - Input directories no longer need to follow specific logic, but must end with `/`
- `create_inp_splitBams` rule:
  - Uses consolidated script for barcode file creation from both h5ad and raw files
  - Removed overwrite option from the rule (still present in the Python script)
  - Supports single demux (script can handle multiple)
  - h5ad-only input supported for calico_solo; vireo output supported as-is
- Added multiome BAM splitting support (cDNA and ATAC modalities)
- Fixed wrong inputs in `split_bams.smk`
- Fixed `get_inp_splitBam` returning nothing when splitting by raw hashsolo output; unknown `split_by.demux` values now raise an error
- Split bams by donor labels from outside the pipeline (`modules: split_bams: split_by: input: external`): a pooled h5ad whose obs has the donor (`donor_column`, default `individualID`) and the pool of origin (`pool_column`) of each cell, or a csv/tsv/txt(.gz) table with these columns (and `barcode_column`). The file's unique barcodes (e.g. `P12_L1_AAACCTGAGC-1`) are turned back into the bam's CB tags by `barcode_transformations` (default: the part after the last `_`), and pool names into the bams' `{pool}` by `pool_transformations`; both are lists of the `pythonic` / `regex` steps of `schema/demul_samples_annotate_h5ad.schema.json`
  - Checkpoint `normalize_external_labels` (`helper_py_scripts/normalize_external_labels.py`) reads the h5ad's obs only (backed) or the table once, drops doublets, negatives and unassigned cells, stops when two cells of a pool share a barcode after the transformations, and writes one pool, Subj_ID, barcodes table (`inp_split_bams_dir/external_labels.tsv`). The pools to split are the ones in it (rule `resolve_external_pools`)
  - `create_inp_splitBams` takes each pool's rows from it (`create_inp_splitBam_consolidated.py --external_pool`); `donor_name_converter` and `min_cells_per_donor` apply as before
  - Rule `check_external_barcodes` (`helper_py_scripts/check_external_barcodes.py`) samples the first 200,000 reads of each pool's bam and stops the run when under 5% of those with a CB tag are cells of the hash file (reads of empty droplets have CB tags too; a format mismatch, e.g. a `-1` on one side only, gives ~0%), with example barcodes from both sides. `bamfilt_by_CB` and `split_bams` wait for it
  - No demultiplexing stage is run for it, so no demultiplexing `method` is needed
  - Labels whose barcodes need no transformation besides cellranger's `-1` suffix: `barcode_transformations: [{type: regex, pattern: "$", replacement: "-1"}]`. This is the most common case for multiome runs, where pooled h5ads are generally not produced. Use `barcode_transformations: []` when the labels' barcodes are already the bam's CB tags (`null` isn't accepted)
- `{modality}` in `split_bams`' `fold_struct_hash`, `fold_struct_bams` and `fold_struct_donor` is filled with `cDNA` (`lib/utils.py`: `apply_split_modality`): bams are split by the cDNA demultiplexing, and a `{modality}` wildcard there stopped multiome runs after `create_inp_splitBams` (`WildcardError` in `bamfilt_by_CB`: the hash file had a modality, the cell-filtered bam doesn't). Multiome `split_by: input: h5ad` now reads `SubID_vs_cdna` by default (it asked for `SubID_vs`, which multiome h5ads don't have). Splitting by the ATAC assignment is in TODO
- Multiome runs: the per-donor targets (split bams, `identify_swaps`) are cDNA only (`rules/produce_targets.smk`: `SPLIT_MODALITIES`); each pool also got an ATAC target (`resolved/<pool>/ATAC.done`) that waited on the same cDNA split bams, or with the older code on an ATAC split (`atac_possorted_bam_filt.bam`) that no rule makes. Dry runs can check that a text is in no path (`# nopath:`)
- `split_bams`' `params.mito_info` (`lib/params.py`: `get_mito_file`) builds its path from `fold_struct_bams` by hand, and a params function's path isn't formatted with the wildcards: it filled only `{pool}`, so a `{modality}` stayed as is. It now fills `{pool}` and `{donor}` and the split modality (cDNA)
- The barcode check of external labels (`check_external_barcodes`, and `check_barcodes_atac` for multiome ATAC) takes its least fraction of matching reads from `modules: split_bams: split_by: external: min_barcode_fraction` (default 0.02, was a fixed 0.05): a pool with few labelled cells matched 4.7% of 2M reads and stopped the run though its barcodes were right. The error says to check a larger sample and lower the key; `migrate_config.py` adds it to configs without it
- Stand-alone `helper_py_scripts/donor_bams.py`: per-donor split bams named by the swap correction file (e.g. vcf ID → individualID), linked when a name has one bam and merged (`samtools merge`, read group per pool) when it has several; `--keep_apart <columns>` merges only within e.g. a tissue, `--no_combine` never merges; dropped donors, `--dry_run` and a `manifest.tsv` (`sub_workflows.md`). As a pipeline stage it is in TODO
- `create_inp_splitBam_consolidated.py`: accepts the `--conv_file*` option names that `lib/params.py` passes (it only knew `--converter_file*`, so `donor_name_converter` failed); `anndata` is imported only for h5ad inputs
- Added wildcard constraint for `qtltools_mbv` to handle:
  - Multiome: `<path>/BD2-Set-4-a/cDNA_Pitt-DNA-PFC-694.bamstat.txt`
  - Standard: `BD2-Set-10-a/donor4.bamstat.txt`

---

## WASP (`rules/wasp/`)

- WASP filtering of per-donor bams, for sc/snRNA-seq and the RNA (GEX) part of multiome (STARsolo, cellranger, cellranger-arc): `workflow: until: wasp` after `split_bams` (any of its inputs, `gt_check: no`), or `workflow: start: wasp` for per-donor bams listed in the samples table (no alignment or demultiplexing; defaults from `schema/wasp_defaults.yaml`). ATAC isn't covered yet (TODO)
  - Samples table (`modules: wasp: samples`; `pool`, `donor`, `sample`, and `bam`[, `bai`] with `start: wasp`, `genotype_set` with several sets): the user gives the genotype sample ID(s) of each donor, written to `find_intersecting_snps.py`'s `--samples`. After `split_bams`, split donors not in the table aren't filtered (a warning)
  - WASP comes from its env module (`references: tools: wasp`); its scripts are called from `$WASP_HOME`
  - Genotype sets (`modules: wasp: genotypes`): WASP's h5 files (`h5_dir`), or VCF/BCF files converted once by rule `wasp_snp2h5` (`vcf`, `chrom_sizes`; the set's samples and the sites variable among them, per chromosome)
  - Rule `wasp_check_inputs` checks the table's IDs against the sets' `haps.h5` before the long jobs; each `wasp_remap` job first checks that the bam and the genotypes share chromosome names
  - Rule `wasp_remap` (per donor bam), as the lab's tested scripts: `find_intersecting_snps.py`, STAR remapping (two-pass; `modules: wasp: remap: genome` / `gtf`, default the aligner's reference), `filter_remapped_reads.py`, merge with the reads over no SNP, sort, index, flagstat before and after. Duplicates are kept. Paired-end GEX reads with `paired_end: true`. Temporary files in `work_dir`, removed per job; each job holds one `wasp_slots` (`workflow_profile/config.yaml`: 100 at a time)
  - Stats (`helper_py_scripts/wasp_stats.py`, as in `psychad_multiome_wasp.R`): one row per donor bam (discard reasons, kept and remapped reads, SNP allele matches, `filter_remapped_reads.py`'s counts, flagstat, and `summary_*` counts and percentages), and per run `wasp_stats.tsv`, `wasp_summary.tsv` and `wasp_plots.pdf` (rule `wasp_stats`); `wasp_stats.py summarize` joins runs (e.g. datasets, with `--labels`)
  - `lib/wasp.py` (samples table and paths); schema: `workflow: start` / `until: wasp`, `references: tools: wasp`, `modules: wasp`, with rules (module, table and genotypes for `until: wasp`, `remap: genome` and `until: wasp` for `start: wasp`, `gt_check: no` after `split_bams`, no multi-VCF); `rules/resources.smk`: `wasp_snp2h5`, `wasp_check_inputs`, `wasp_remap`, `wasp_stats`
  - The samples table's `sample` column also takes `,`-separated IDs (WASP's own `--samples` convention; in a tab-separated table), and an ID with whitespace is an error, since WASP reads the first word of each line of the `--samples` file
  - Sample names table (`modules: wasp: sample_names`, optional; `pool`, `sample`, optional `donor`): the genotype ID(s) of pools or donors not named as in the genotypes (e.g. one donor per pool, named after the pool). The samples table's `sample` column is now optional: an empty cell (or no column) takes the (pool, donor) row of the names table, else its pool's row, else the donor name; `wasp_check_inputs` still checks every ID against the genotypes
  - `migrate_config.py` writes `references: tools: wasp: null` and the `modules: wasp` block in whole configs, and a `last_step` naming wasp becomes `until: wasp`
  - `migrate_config.py` also updates configs already in the new layout, instead of stopping with "Already in the new layout": it adds the keys added since that they lack (`references: tools: wasp`, `modules: wasp`, `split_by: external`, the swap correction's `status_column` / `versions`), keeping comments and anchors, and leaves up-to-date configs as they are. It still stops on a config mixing old keys with new sections
  - Dry runs: `wasp_stage_start`, `wasp_stage_vcf_sets`, `wasp_stage_vcf_bcf`, `wasp_stage_missing_bam`, `wasp_stage_no_module`, `wasp_stage_after_split`, `wasp_stage_multiome`, `wasp_stage_external`. Unit tests: `tests/unit/test_wasp.py`
- WASP for the ATAC part of multiome, with the rules split per modality, so a pipeline of one modality (sc/snRNA-seq, scATAC, multiome) takes only its part (`docs/source/sub_workflows.md`, Layout):
  - `rules/wasp.smk` became `rules/wasp/common.smk` (genotypes, input checks, stats, input functions), `rules/wasp/rna.smk` (`wasp_remap_rna`, was `wasp_remap`: STAR) and `rules/wasp/atac.smk` (`wasp_remap_atac`: bwa-mem); what differs per modality is in `lib/wasp_modality.py`, and the per-donor steps shared by both in `helper_sh_scripts/wasp_donor.sh` (`prepare`: chromosome names, `find_intersecting_snps.py`; `finish`: `filter_remapped_reads.py`, merge, sort, duplicates, index, flagstat, stats)
  - ATAC, as `psychad_multiome_wasp.R`: paired-end, `bwa mem -M -Y` to the cellranger-arc reference's `fasta/genome.fa` (`modules: wasp: atac: remap: bwa_index`, `extra_params`), and the reads cellranger-arc marked as duplicates (per cell barcode) removed after WASP (`drop_duplicates: marked`, or `none`). Its stats add `summary_wasp_kept` and `summary_duplicates_removed` (flagstat after WASP, before the duplicates are removed)
  - Config: `modules: wasp: remap` and `paired_end` moved under `modules: wasp: rna` (`migrate_config.py` moves them, with their comments, and adds `atac`); the samples table has an optional `modality` column (`cDNA` / `ATAC`; empty: `cDNA` with `start: wasp`, else every split modality); outputs are per modality, `<wasp_dir><modality>/<pool>/<donor>.after_wasp.bam` and `<wasp_dir><modality>/wasp_stats.tsv` (`cDNA` ones were directly under `wasp_dir`); `rules/resources.smk` and `workflow_profile/config.yaml`: `wasp_remap_rna`, `wasp_remap_atac` (8 cores, 24 GB, a day). With `start: wasp`, the remap reference of each modality in the table is checked at planning (the schema rule on `remap: genome` is gone)
  - Dry runs: `wasp_stage_multiome_atac`, `wasp_stage_multiome_atac_only`, `wasp_stage_external_multiome`, `wasp_stage_start_atac`, `wasp_stage_start_atac_no_bwa`
- The ATAC bams of multiome are split per donor too (`modules: split_bams: modalities: [cDNA, ATAC]`, default `[cDNA]`), by the same donor labels as the gex bam (the cDNA demultiplexing, or the external labels): rules `check_barcodes_atac` (the ATAC bam's CB tags against the labels' barcodes), `bamfilt_by_CB_atac` (no MAPQ filter, so pairs stay whole) and `split_bams_atac`; the bams go to `fold_struct_bams` with `{modality}` as `ATAC`, or under `ATAC/` (`lib/utils.py`: `split_bams_fold`). The pools table takes `atac_bam` / `atac_bai`, so multiome is supported with it now. `migrate_config.py` adds `split_bams: modalities`. Dry runs: `multiome_split_bams_atac`, `split_bams_atac_not_multiome`
- `.gitignore`: `new_config.before*.yaml`, so local copies of a config from before a migration are never tracked (as `backups/`); the tutorial and `config_caveats.md` say to keep one there
- WASP final donors: the sample names table (and the samples table) take `final_donor`, the donor after swap correction (which so far is applied only to the h5ad files, so the bams keep the demultiplexed name), and `vcfID`, the final donor's genotype ID(s) (`sample`, the old name, is read too; both columns stop the run). The outputs are named by the final donor in their pool's folder, as the split bams (`<wasp_dir><modality>/<pool>/<final_donor>.after_wasp.bam`, its stats and logs; rule wildcard `{final_donor}`), so a final donor in several pools isn't overwritten, the input is the donor's split bam, and `wasp_stats.tsv` has a `final_donor` column. Without a `final_donor` column in either table, a warning says no swap corrections are assumed and `final_donor` is the donor, so the outputs are as before; empty `final_donor` cells are listed in a warning too, and a final donor given to two donors of a pool and modality stops the run. An empty `vcfID` now defaults to the final donor's name. `new_config.example.yaml`, `migrate_config.py` and the schema have the new comments
- `migrate_config.py` writes `references: tools: wasp: wasp/2021-04` (the WASP env module, as `new_config.example.yaml`) instead of `null`; the schema description, `schema/wasp_defaults.yaml` and the docs name it
- WASP genotype sets from VCFs: `vcf` is a pattern of per-chromosome text VCFs with `{chrom}` (e.g. `myVcf_{chrom}.vcf.gz`), filled with the chromosomes of `chrom_sizes` whose file exists (the others are left out, with a warning; none stops the run). Rule `wasp_snp2h5` runs `snp2h5` on them directly: no more `bcftools` (index, per-chromosome split, sample subset and variable-site filter) or `bcftools` module, and the VCFs needn't be indexed. `snp2h5` reads one chromosome per file and no BCF, so a single multi-chromosome VCF/BCF or a list of files is no longer accepted (the schema says so). `wasp_check_inputs.py set-samples` is no longer run by the pipeline
- `helper_py_scripts/make_wasp_samples.py`: the WASP samples table (`pool`, `donor`, `modality`, `bam`) from per-donor bams, one path pattern with `{pool}` and `{donor}` per modality (`--cDNA`, `--ATAC`); bams without an index are skipped and donors with one modality's bam only are reported. Unit tests: `tests/unit/test_make_wasp_samples.py`
- `make_wasp_samples.py --unfinished <table> --wasp_dir <wasp_dir>`: the rows of a WASP samples table whose donor bam isn't WASP-filtered yet (no `<modality>/<pool>/stats/<final_donor>.wasp_stats.tsv`, the last file a donor's WASP writes), written as they are to a table of their own (default `wasp_samples.unfinished.tsv`; `--names`: the sample names table). For finishing a batch that stopped part-way after a later batch ran into the `wasp_dir`: rerunning the batch's own table redoes its finished donors, since the later batch remade `checked_inputs.txt`. Docs: helper scripts, "Samples in batches", "Running in batches". Unit tests: `tests/unit/test_make_wasp_samples.py`
- `make_wasp_samples.py` takes bams of libraries that aren't multiplexed (one donor each) for WASP too: a pattern without `{donor}` makes the donor the pool, e.g. STARsolo's `Sample_{pool}-cDNA/{pool}-cDNA_Aligned.sortedByCoord.out.bam`, cellranger's `{pool}/outs/possorted_genome_bam.bam`, or cellranger-arc's `{pool}/outs/gex_possorted_bam.bam` and `atac_possorted_bam.bam`. The genotype ID is the pool's name unless the sample names table gives its `vcfID`. Unit tests: `tests/unit/test_make_wasp_samples.py`
- The per-job chromosome check (`wasp_check_inputs.py contigs`) matches the bam's chromosomes to the genotypes' as WASP does (`snptable.read_h5`): as they are, or with the `chr` prefix added or stripped. So bams without `chr` work with genotypes (h5 files or VCFs) named `chr1` and the other way round; before, the check stopped such jobs although WASP handles them. A note says when chromosomes were matched by the prefix
- `wasp_donor.sh` sends everything its steps write to stderr to the donor's logs: `prepare` (the chromosome check, `samtools`, `find_intersecting_snps.py`) to `<final_donor>.find_intersecting_snps.log`, `finish` (`filter_remapped_reads.py`, `samtools` merge, sort, index and flagstat, the stats) to `<final_donor>.filter_remapped_reads.log`. A failure adds the command that failed to that log and a line naming the log to the job's stderr; before, the chromosome check and `samtools` errors were only in the job's stderr. Unit tests: `tests/unit/test_wasp_donor_sh.py`
- The cDNA remap's STAR is its own env module, `references: tools: wasp_star` (`null`: `star`, the aligner's, as before), since a STAR index loads only in a STAR compatible with the one that built it and different cellranger / cellranger-arc versions build their reference's `star` index with different STARs. With those aligners and their reference's index (no `rna: remap: genome`), leaving it `null` gives a warning. In the schema, `new_config.example.yaml`, `schema/wasp_defaults.yaml` (comment) and `migrate_config.py` (written as `null` with the WASP stage)
- WASP stats are an end-of-run aggregate over the whole `wasp_dir`: rule `wasp_stats` joins every donor's stats file in `<wasp_dir><modality>/` (`wasp_stats.py summarize --collect`), not only the run's donors, so samples run in batches into the same `wasp_dir` all end up in `wasp_stats.tsv`, `wasp_summary.tsv` and `wasp_plots.pdf` (a later batch overwrote them with only its own). The stats files are written to a temporary name and moved into place
- WASP stats are a run of their own: `snakemake wasp_stats --configfile <any batch's config>` joins every donor's stats file of each modality's folder in `wasp_dir`. A batch's run (a copy of the samples table) no longer makes them, waits for them or overwrites them; the rule declares no files, so the stats of donors from other batches don't tie it to their jobs, and it runs each time it's asked for. Dry-run scenarios take `# targets:`
- WASP ref allele fraction before and after the remap test: `wasp_donor.sh finish` counts the ref and alt bases of the reads WASP tested over the donor's heterozygous SNPs, in `to.remap.bam` and `remap.keep.bam` (`helper_py_scripts/wasp_allele_counts.py`, WASP's own `snptable.py`; ATAC without duplicates). New stats columns: `alleles_before_*`, `alleles_after_*`, `summary_ref_allele_fraction_tested`, `_final`, `_change`, `summary_ref_removed_pct`, `summary_alt_removed_pct`. A failed count is a warning, not a failed job. `prepare` keeps the genotype files' paths in the work dir for it, so the rules (and their rerun triggers) are unchanged. `wasp_plots.pdf`: histograms with a kernel density, the same bins for every dataset, and a page of the fraction before vs after
- WASP stats run log and plots: each `wasp_stats` run writes its own log, `<wasp_dir>logs/wasp_stats.<YYYYmmdd_HHMMSS>.log` (start and end time, host, pipeline folder and commit, config files, and per modality every donor stats file joined, with its modification time, and the files written; `wasp_stats.py summarize --log`). `wasp_plots.pdf`'s first page has only the columns that tell donors apart (`input`, `sent_for_remapping_pct`, `failed_remap_pct`, `removed_pct`, `duplicates_removed_pct`, `ref_allele_fraction`), each with what it measures; the raw counts, `final_pct` (100 - `removed_pct`) and the before/after fractions (their own page) are left off. `references: tools: wasp`'s python needs pysam and PyTables (as WASP's scripts); `new_config.example.yaml` and `migrate_config.py` note the stats run at `wasp_dir`
- The cDNA WASP remap takes a gzipped gtf (`modules: wasp: rna: remap: gtf`, or STARsolo's `genome_pick` one): a `.gz` is unzipped into the donor's work dir for STAR's `--sjdbGTFfile` and removed when STAR is done, also if the job fails (`tests/unit/test_wasp_remap_rna_shell.py`)
- A donor bam's WASP is three jobs instead of one, so a failed remapping (or step after it) is rerun alone instead of the whole donor: `wasp_prepare_rna` / `wasp_prepare_atac` (`wasp_donor.sh prepare`: chromosome check, `find_intersecting_snps.py`), `wasp_remap_rna` / `wasp_remap_atac` (STAR / bwa-mem only), `wasp_finish_rna` / `wasp_finish_atac` (`wasp_donor.sh finish`). The files between them are `temp()` in the donor's work dir under fixed names (`intersect/to.remap.bam`, `keep.bam`, `remap.fq*.gz`, which `prepare` renames from the bam's name; `remapped.bam`); STAR runs in `remap/`, cleared when it starts and removed when it succeeds. `rules/resources.smk` and `workflow_profile/config.yaml`: the new rules (prepare 1 core, 16 GB, 12 hours; finish 4 cores, 12 GB, 12 hours); each job holds a `wasp_slots`. Tested by running the rules with stand-in tools: a failed STAR, then a failed merge, are each rerun alone, and a run after the outputs exist has nothing to do (`tests/unit/test_wasp_donor_sh.py`, `test_wasp_remap_rna_shell.py`, the dry-run scenarios)
- Fixed: a later WASP batch (or a run after donors were added to the samples table) into a `wasp_dir` whose stats files were already there ended with "Nothing to be done" and its donors listed under "missing provenance/metadata", when run with `--rerun-triggers mtime` (or without the earlier run's `.snakemake` metadata): the stats files were the run's only targets, and Snakemake doesn't look for missing outputs of the jobs before a file that exists. Every donor's WASP outputs (bam, index, stats, flagstats) are now targets too (`targets_wasp_donors`, `rules/produce_targets.smk`; dry-run scenario `wasp_stage_start_later_batch`)
- Docs: a "Running in batches" page (`docs/source/batch_runs.md`): which list file sets the pools or donors of each kind of run (fastq list, pools table, external labels, swap correction file, WASP samples table), what to change per batch and for moved bams, and why
- `find_intersecting_snps.py` and `filter_remapped_reads.py` run through `helper_py_scripts/wasp_run.py`, which first restores the numpy names WASP uses that newer numpy removed, so a WASP module with a newer numpy no longer fails with `module 'numpy' has no attribute ...`: `np.int` (`snptable.py`; removed in numpy 1.24, the builtin `int`) and `np.in1d` (`find_intersecting_snps.py`; removed in numpy 2.4, `np.isin` of the flattened array); numpy's deprecation warnings for them are kept out of the logs. The other numpy, pysam and PyTables names of WASP's scripts are all still there, and Python 3.12 runs them as they are: `find_intersecting_snps.py` and `filter_remapped_reads.py` run end to end on the same synthetic inputs (single-end and paired-end, one and several samples, phased and unphased sites) with Python 3.12 and numpy 2.5 or 1.26 give the same kept, to-remap and filtered reads and logs (the allelic variants of a read are written in an order that varies from run to run with either numpy: WASP keeps them in a Python set) Unit tests: `tests/unit/test_wasp_run.py`
- WASP counts of processed h5ads (cDNA: STARsolo sc/snRNA-seq, cellranger-arc GEX): target `wasp_h5ad`, a run of its own after WASP, one `wasp_correct_h5ad` job per h5ad of the input table (`modules: wasp: h5ad: table`; `rules/wasp/h5ad.smk`, `lib/wasp_h5ad.py`, `helper_py_scripts/wasp_correct_h5ad.py`, `envs/pysam.yaml`). The table names, per group of an h5ad's cells (`obs:<column>` values), the bam WASP read and the bam it wrote; nothing is guessed. The reads WASP removed come from reading both bams side by side; a UMI is subtracted from the raw counts (`counts_layer`: a layer, `raw` or `X`) only when no read of it is left, as the aligner counts them (MAPQ 255, `CB`, `UB`, one `GX`; cellranger's `xf` bits 1, 2 and 8). Outputs in `out_dir`: `<name>.wasp.h5ad` with `layers['wasp_counts']`, `obs['wasp_removed_umis']`, `obs['wasp_corrected']`, `uns['wasp_correction']` (the original counts and annotations unchanged), the stats per bam pair and the removed UMIs per cell and gene. The job stops on a before bam that isn't the one WASP read (after-bam reads it doesn't have, or a cell with reads and none left), and when the UMIs of `check_cells` cells counted from the before bam correlate with the h5ad's counts under `min_check_r`. Barcodes match on their sequence (`-1` suffix, pool prefix), gene IDs also without a version. Schema, `new_config.example.yaml`, `migrate_config.py` (adds `h5ad` to a WASP block without it), `rules/resources.smk` (4 cores, 32 GB, 6 hours). `helper_py_scripts/make_wasp_h5ad_table.py` writes the table for libraries that aren't multiplexed (the aligner's bams) and for pools (the donors' split bams). Docs: "WASP counts of processed h5ads" with its input notes, helper scripts. Unit tests: `tests/unit/test_wasp_h5ad.py` (small bams; skipped without pysam and anndata); dry-run scenarios `wasp_h5ad_pools`, `wasp_h5ad_no_table`, `wasp_h5ad_bad_table`
- WASP counts of h5ads: the reads' genes from the GTF (`modules: wasp: h5ad: gene_source: gtf`, `gtf`, `gtf_strand`), for STARsolo GeneFull counts (snRNA-seq): STARsolo's `GX` is of Gene (exons only), so the UMIs of intronic reads weren't subtracted. A read's gene is the one gene whose span (first to last exon) it overlaps on its strand, as STARsolo counts GeneFull, in the before and the after bam alike; the bams aren't changed. `gene_source: auto` (default) takes it for STARsolo when `modules: STARsolo: count_matrix` is GeneFull, else the bam's `gene_tag` (cellranger's `GX` has the intronic reads). The GTF defaults to the aligner's (STARsolo's `genome_pick` gtf, cellranger's `genes/genes.gtf(.gz)`) and is an input of the job. Schema, `new_config.example.yaml`, `migrate_config.py`, docs. Unit tests: `tests/unit/test_wasp_h5ad.py`; dry-run scenario `wasp_h5ad_pools`
- Each `wasp_donor.sh prepare` job checks the donor's genotype sample IDs against its set's `haps.h5` (`wasp_check_inputs.py donor-samples`) and stops on a missing one: `find_intersecting_snps.py` takes it as no SNPs, so WASP kept every read. The run-wide check (rule `wasp_check_inputs`) isn't rerun for another samples table with `--rerun-triggers mtime`. Unit tests in `test_wasp.py` and `test_wasp_donor_sh.py`
- `wasp_correct_h5ad.py` writes 0, not an empty cell, in its stats for a donor WASP removed nothing of (unit test `test_nothing_removed_writes_zeros`)

---

## Target Production (`produce_targets.smk`)

- Eliminated `wc_d`; all `expand(..., zip, **wc_d)` calls replaced with:
  - `_expand_pools(template)` — static, pool-only expansion
  - `_expand_pools_donors(template, wildcards)` — runtime, pool+donor expansion
- Target builder functions now consistently return lists
- Extracted `_picard_targets` to eliminate duplicated config key lookups
- Both dispatcher functions now raise on unrecognised steps (previously returned empty lists silently)
- Moved the following to a new function to accommodate checkpointed `split_bams`:
  - `starsolo_split_bams`, `starsolo_split_bams_gt_demux`, `starsolo_split_bams_gt_demux_multi_vcf`, `starsolo_gt_demux_identify_swaps`
- Fixed logic issue for single-cell/nucleus processing
- Removed dead code and last_step branches: `targets_resolve_swaps_gt_demux`, `targets_multibamsummary`, `targets_multibamsummaryPlotCorr`, `targets_all`
- `targets_demux` takes no arguments; its targets come from `DemuxConfig` (`lib/config_models.py`)
- Fixed missing `modality` expansion in the `STARsolo_kb_solo` target
  
---

## Logging & QC (`update_logs.py` / `run_update_logs.sh`)

### `update_logs.py`

- All parameters except `map_file`, `output_file`, and `bam_dir` are now optional (default to `None`)
- Missing `picard_dir` → skips GCBias and RNASeq Metrics collection
- Missing `demul_dir` → skips demultiplexing info collection
- Added annotation support via the same JSON file used in `demul_samples.py`
- Refactored internals: 1 loop for conversion, 1 loop for calculations, fully vectorized with `pd.to_numeric`.
- No duplicated code; structured outputs; easier to extend.
- Function `write_logs` moved to `demultiplex_helper_funcs.py`.
- Logging is now supported and can be modified using *verbose* argument.
- *Swap correction* is now supported. Metrics from the appropriate run of each pool is used for compilation.
- `pd.concat` usage updated per FutureWarning.
- Backward support partially removed (advised to create new output files).
- Added support for STARsolo 2.7.10 via `Final_out_MAP_2_7_10a_latest.tsv`.
- New reference file: `Final_out_MAP_2_7_10a_latest_info.xlsx`.
- Now, when STARsolo's log file is not present it will still collect info while providing a warning.
- Added verbosity as an option to `run_update_logs.sh`.
- Runs without `--common_annotations`: the table then has the pool name (`LAB SAMPLE SAMPLE`, always written) and the map file's columns. It crashed before (`data` was never set)
- The default map file is the repo's `Final_out_MAP_2_7_10a_latest_CAVATICA.tsv` (was `Final_out_MAP_2.tsv` in the working directory), also in `run_update_logs.sh`
- Cellranger runs: `--cr_summ` reads cellranger(-arc)'s `summary.csv` (columns `CELLRANGER REG/MULTIOME/GEX/ATAC`); the demultiplexing columns and their percentages aren't tied to `STARsolo` any more (they crashed with `Cellranger_map.tsv`: `KeyError: ('STARsolo', 'DEMUX', 'N_CELLS_START')`). The percentages are computed for every `<prefix>DEMUX_CS` / `DEMUX_VS` of the map, e.g. multiome's `GEX_DEMUX_VS` and `ATAC_DEMUX_VS`, and swap correction renames the donors of each
- A cellranger map reads `summary.csv` without `--cr_summ`, also with a `--bam_struct` without the trailing `/`. A skipped pool's warning says where each file was looked for, and when no pool has any file the script exits with an error instead of writing a table with only its header
- `Cellranger_map.tsv` follows the CAVATICA map: Picard's columns under `PICARD`, and the demultiplexing stats once per modality (`GEX_DEMUX`, `GEX_DEMUX_VS`, `ATAC_DEMUX`, `ATAC_DEMUX_VS`, with vireo's variant counts)
- `-d/--demul_dir` is no longer deprecated: the demultiplex info folder(s) when there's no swap correction file. With `--swap_correct` each pool's folder comes from its demultiplex version (`demultiplex_paths`), as before
- Stops with a clear error instead of crashing or carrying on: an annotation JSON that doesn't match its schema, `wet_lab.` columns without `--wet_lab_file`, `--swap_correct` / `--donorName_correct` without the annotations or their `swap_correction_df` / `individualID_conv_df`
- The annotation schema is read next to the script, not from `../schema/` of the working directory
- Fixed: pools without any file got an empty row (some outputs were counted twice as excluded); older MAP files (`Final_out_MAP_2.tsv`, no vireo columns) crashed the number conversion

### `run_update_logs.sh`

- Parameters and arguments now arranged as associative arrays.
- Accepts new parameters for annotations: wet lab file and annotation JSON.
- Use `empty` values to emulate missing picard or demultiplexing data.
- Supports *swap correction*.
- To support newer demultiplexing info output names (*cDNA_STARsolo_vS_info.tsv*, *ATAC_STARsolo_vS_info.tsv*).
- Changed the function `process_swap_correction`
- Builds the command as a bash array (paths with spaces work) and passes samples with `--samples`
- `check_required_args` fails fast when a required arg or `INPUT_FILE` is missing
- Output suffixes are set in one `opt_values` map (empty = default suffix, remove a line to skip that output); unknown keys are warned about and skipped
- MAP files (`Final_out_MAP_*_latest*.tsv`) map the new vireo variant counts: `N_VARIANTS_PILEUP_VS`, `N_VARIANTS_MATCHED_VS`, `N_VARIANTS_USED_VS`
- New `DEMUX_DIR` (`-d`): the demultiplex info folder, so demultiplexing stats are compiled without `ANNOT`. `ANNOT` is optional; `SWAP_CORRECT_DF` / `DONOR_NAME_CONV_DF` without it stop the script. The requirements are listed at its top
- STARsolo's run time: new `(STAR, REG, RUN_TIME)` column after `JOB_FINISH` (`JOB_FINISH - JOB_START` as HH:MM:SS) in the latest MAP files, computed once all samples are compiled; reads `2025-05-13 19:51:55` and STAR's year-less times

---

## Wet Lab Info (`create_wet_lab_info.py`)

- Can now run without a converter file
- Saves donor file alongside the wet lab compilation file
- argparse fully documented
- Mirrors actions for donor and multiplex compilations
- Fixed file extension issue when reading existing wet lab info files for updates
- Fixed issue where some lines from certain files (e.g. AMP) were missed

---

## Configuration (`new_config.yaml`)

- Renamed config keys:
  - `demux_pipeline` → `hashsolo_demux_pipeline`
  - `split_bams_pipeline_gt_demux` → `split_bams_pipeline_gt`
  - `gt_conv` → `file` (under `donorName_conv` in `gt_demux_pipeline`)
  - `mito` → `mito_prefix`
  - `gtf_file` → `gtf`, `genome_fasta` → `fasta`, `genome_dir` → `genome`, `sjdboverhang` → `overhang` (all resolved via `genome_pick`)
- Added `demultiplex` section for `demux_samples_both`
- Added PICARD option
- Fixed genome/GTF/FASTA incompatibility: selecting `genome_pick` in `STARsolo_pipeline` now automatically resolves `gtf`, `fasta`, `genome`, `overhang`, and `gene_info_file` via anchors and references
- The `cellranger_arc_genome_dir` entries merge their build of `references: genome_builds` (`<<: *gen44`, `<<: *gen38`), as `STARsolo_genome_dir`'s do. With `aligner: cellranger_arc` / `cellranger`, the gene info file (h5ads), fasta (Picard GC bias, `reg_chr_bed`) and refFlat (Picard RNA-seq) come from `modules: <aligner>: ref` (`lib/aligner.py` `build_file`), no longer from STARsolo's `genome_pick`, which can be another build. A ref without its build falls back to `genome_pick`, as before. Unit test: `tests/unit/test_build_file.py`
- Deprecated `vcf_info_columns` (except `vcf_info_columns: vcf`, for multi-VCF runs).
- Removed `cellranger_arc_ref` and replaced it with genome selection (similar to STARsolo's)
- Added `cellranger_arc_count.ref` to `new_config.example.yaml` (it failed to load without it)
- New optional keys: `gt_demux_pipeline.reuse_cellsnp_dir`, `gt_demux_pipeline.pool_vcf_use` and top-level `resources`
- Config restructure, stage 1: `helper_py_scripts/migrate_config.py` converts configs to the new layout (`references`, `workflow`, `experiment`, `modules`, `execution`; see TODO). It keeps comments and anchors and also converts partial configs such as the dry-run scenarios. `last_step` becomes `workflow.aligner` + `workflow.until` (+ `genotype.multi_vcf`), `demux_type` becomes `demultiplexing.method` + `add_to_previous`, `demux_run_type` becomes `genotype.enabled`, `hto_demux_type` becomes `hto.enabled` + `multiplexing`, the `fold_struct_*` keys move into their modules (`fold_struct` into `modules.STARsolo`), and the unused `fold_struct_gt_demux2` is dropped. It stops on duplicate keys, since snakemake keeps the last value. The pipeline still reads the old layout until stage 2.
- Unit tests for the migration (`tests/unit/test_migrate_config.py`): no key of `new_config.example.yaml` or of any dry-run scenario is lost, the new keys mean what `last_step`, `demux_type`, `demux_run_type` and `hto_demux_type` did, and migrating a scenario apart from the example gives the same merged config
- Removed the duplicate `STARsolo_pipeline.gene_barcodes` from `new_config.example.yaml` (snakemake used the second, `.tsv.gz`)
- Config restructure, stage 2: the pipeline reads the new layout (`config['modules']['STARsolo'][...]`, etc.), and `new_config.example.yaml`, the dry-run scenarios and the tutorials use it. A config in the old layout stops the run with the command to convert it (dry-run scenario `old_layout`)
  - `workflow: until` replaces `last_step`'s stages (`rules/produce_targets.smk`: `UNTIL_STAGES`). The alignment is always a target, so runs that used to stop short of it (e.g. `STARsolo_demux` without Picard) now also index the bam, and Picard's metrics run whenever `picard_metrics` is set
  - `workflow: aligner` (`lib/aligner.py`) and `genotype: multi_vcf` (`lib/config_models.py`) replace the prefix and suffix of `last_step`; `get_demux_type` (`lib/utils.py`) reads `method` and `add_to_previous`; `is_genotyped` replaces the `demux_run_type == 'wo_gt'` checks (`lib/io.py`); `SINGLE_HTO` / `MULTI_HTO` replace the `hto_demux_type` checks (`kite.smk`); rule resource overrides are read from `execution: resources`
  - `schema/config.schema.yaml` follows the new layout (the old keys' types, defaults and required keys at their new paths; the duplicate `gene_barcodes`, whose `.tsv.gz` default was overridden, is merged). Tightening it is stage 3
  - `migrate_config.py` keeps the comment lines a config starts with (the dry-run scenarios' checks)
  - Dry runs: `JOBS_DIR` writes each scenario's jobs and output paths, to compare them before and after a refactor. All 28 scenarios have the same jobs as before stage 2, except for the indexed bam of the 4 that used `STARsolo_demux` without Picard (and, for `swap_correction`, the alignment it needs)
  - Unit tests check the migration against old-layout copies of the example config and scenarios (`tests/unit/old_layout/`), and that the new example config passes the schema
- Config restructure, stage 3: the config check explains what's wrong (`docs/source/config_caveats.md` lists the caveats, caught or not)
  - `lib/config_check.py` checks the config before snakemake's `validate()` and lists every problem at once, each with why: the `x-explain` of the schema rule it breaks, or the key's `description`. It also stops on duplicate keys in the config files (YAML keeps the last value) and on the old layout
  - Schema: unknown keys stop the run at the top level and in `workflow`, `experiment` and `execution` (`modules` and `references` stay open); enums for `method`, `add_to_previous` and `hto: multiplexing`; rules across keys (`allOf`): `add_to_previous` must be the other tool and needs `previous_run_tag`, multi-VCF runs (vireo only, `{vcf_type}` in the fold_struct, vcf columns, no split bams), split bams need a demultiplexing method, hashsolo needs HTOs and the wet lab file and isn't supported with cellranger or multiome, HTOs need `multiplexing`, cellranger needs `modules: cellranger`. Warning (`x-warnings`): `picard_metrics` is ignored for cellranger and cellranger-arc
  - `RunSettings` (`lib/utils.py`, `run_settings(config)`) reads the `workflow` and `experiment` keys the rules branch on in one place; `get_aligner`, `get_demux_type`, `is_genotyped`, `is_multi_vcf`, `is_multiome`, kite's `SINGLE_HTO` / `MULTI_HTO`, `until` and `run_tag` use it
  - Tests: `tests/unit/test_config_check.py` (a case per rule: the error and its explanation); dry-run scenarios `unknown_key` and `duplicate_key`. The jobs of the other scenarios are the same as after stage 2

- `workflow: start` (required): the first stage, `align` (from the fastqs, as before) or `split_bams` (split the bams already in the aligner's `bams_dir` by external labels; no alignment or demultiplexing). The run stops, listing them, when pools of the labels have no bam
  - `migrate_config.py` writes `start: align` wherever it converts `last_step`, and adds `split_by: external` with its defaults to a whole split bams block (not to configs that override some of its keys); `new_config.example.yaml` and the dry-run scenarios have them
  - Schema: `start`; `split_by: input: external` and the `split_by: external` block (unknown keys there stop the run); the `pythonic_step` / `regex_step` definitions, copied from `schema/demul_samples_annotate_h5ad.schema.json` as the config check doesn't resolve other files (a unit test checks the copies match). Rules: `start: split_bams` needs `input: external` and `until` split_bams or identify_swaps; `input: external` needs `external: file` and `pool_column`; split bams need a demultiplexing method unless they're split by external labels
  - Dry runs: a scenario can run shell commands in its project first (`# setup:`). New scenarios `external_h5ad`, `external_tsv_donors`, `external_identify_swaps`, `external_after_align`, `external_missing_bam`, `start_split_bams_not_external`
  - Unit tests: `tests/unit/test_external_labels.py` (steps, labels from h5ad and tables, `--external_pool`, the barcode check) and new cases in `test_config_check.py`
- Split bams by external labels from bams outside the aligner's folders: `split_by: external: pools`, a table (pool, bam[, bai]; tab-separated or `.csv`) of the bam of each pool, with `start: split_bams`
  - `lib/io.py`: `get_bam` reads a pool's bam from the table (`read_pools_table`, `pool_bam`); the derived bams (`filt_bam`, `short_bam`) go to `split_bams: temp_dir` (`derived_bam_paths`), as such bams may be read-only. Without a table, paths are unchanged. `filt_chr_bams` takes its bam through `get_bam`
  - Pools of the labels missing from the table, or without their bam or bai, stop the run at planning, listed with the reason (`missing_pool_bams`); pools only in the table aren't split (a note). The table rejects duplicate pools, pool names with `/` and empty cells
  - Schema: `split_by: external: pools` (default null); rules: a table needs `start: split_bams`, and isn't supported with `aligner: cellranger_arc`. `migrate_config.py` and `new_config.example.yaml` add `pools: null` to the `external` block
  - Dry runs: `external_pools_table`, `external_pools_gt_check`, `external_pools_missing_bam`, `external_pools_with_align`; `external_missing_bam` checks the new message. Unit tests: `tests/unit/test_pools_table.py` and new cases in `test_config_check.py`
- A config of existing bams (`workflow: start: split_bams`) needs only what differs from the defaults: keys left out take the values of `new_config.example.yaml` with `schema/split_bams_defaults.yaml` on top (no demultiplexing, Picard metrics or genotype check; `split_by: input: external`), so the labels and a pools table can be the whole config. No fastq list is read for such runs. Configs starting at `align` get no defaults
  - `lib/config_defaults.py` (`fill_defaults`, run before the config check); unit tests `tests/unit/test_config_defaults.py`; dry run `external_pools_minimal` (the scenario is the whole config: new `# standalone:` header)
- Fixed: a duplicate `split_by: external: pools` key in `new_config.example.yaml`
- Pools of the external labels missing from the pools table are no longer an error: they aren't split, with a warning (e.g. only some bams kept, for disk space). The run still stops when none of the labels' pools is in the table, or when a listed pool's bam or bai is missing
  - Dry runs: `external_pools_unlisted` (was `external_pools_missing_bam`), `external_pools_none_listed`, and `external_pools_missing_bam` now for a listed pool without its bam; new `# says:` header (text the output must have)
- Fixed: the per-donor mito read counts (`gt_check: no`) were written to the aligner's folder with `{pool}` never filled in, so `create_per_donor_bams.bash` failed with "No such file or directory". The file is now `<split_bams_dir><fold_struct_bams><pool><mito_reads_file>`, next to the pool's per-donor bams; `mito_reads_file: null` writes none
- Fixed: `create_per_donor_bams.bash` re-used a donor's bam left in the split temp dir whenever its `.bai` was there. A run killed between moving the bam and the bai out of the temp dir then failed on every rerun (no bam), and a truncated temp bam became the donor's output. It now re-uses a temp bam only if `samtools quickcheck` passes and its bai is there; otherwise it extracts the donor again
- Existing bams can be split by the final h5ads of the demultiplexing versions in the swap correction file: `workflow: start: split_bams` with `split_by: input: final` and `modules: demultiplex: swap_correction` (file, pool and version columns). The pools are those of the file; only `demux_final` and the split run (no alignment or demultiplexing), with the bams in the aligner's folders or the pools table (`split_by: external: pools`, now also for `input: final`); other keys take the `split_bams` defaults
  - `swap_correction: versions` names the versions in the version column: a JSON file whose `demultiplex_paths` has each name's `demux` (h5ad) and `info` (stats) dirs, e.g. `demul_samples_annotate_h5ad_template.json`, or a map of each name to `<tool>:<run_tag>` or `{demux, info, tool}`. Without it, the column holds `<tool>:<run_tag>` as before
  - `swap_correction: status_column` (e.g. `final_status`): donors whose value isn't True (`True`, `yes`, `1`) are dropped (`Removed`), as with an empty `donor_to`; with `start: split_bams`, pools with no donor kept aren't split (a warning)
  - A missing column of the swap correction file now stops the run, naming it
  - `migrate_config.py` writes `status_column: null` and `versions: null` in whole swap correction blocks
  - Dry runs: `final_versions_json`, `final_versions_map`, `final_versions_unknown`, `final_start_no_swap`; the harness reads `# says:`/`# fails:` texts starting with `-`. Unit tests: `tests/unit/test_swap_versions.py`
- `pythonic` steps (h5ad annotations, `demul_samples_annotate_h5ad_template.json`): `lower`, `upper`, `title`, `strip`, `rstrip` and `lstrip`, allowed by the schema, returned `None`; `regex` steps' `flags` (e.g. `IGNORECASE`) were passed as a string. Both step types now live in `helper_py_scripts/transform_steps.py`, shared by `demultiplex_helper_funcs.py` and `normalize_external_labels.py`
- QTLtools-mbv on bams that are already there, as they are: `workflow: start: identify_swaps` (with `until: identify_swaps`). No alignment, demultiplexing or split; the bams are listed in the new samples table `modules: identify_swaps: samples` (`pool`, `bam` and, optionally, `donor` (default: the pool), `modality` (`cDNA` or `ATAC`; default `cDNA`) and `bai`), e.g. the gex and ATAC bams of cellranger-arc runs of one donor each (`lib/mbv.py`; `sub_workflows.md`, `optional_inputs.md`)
  - Outputs as before, `<mbv_out_dir><fold_struct><mbv_suffix>`; a row is found by its output's name, so pools and donors can have a `_` here. Two rows with one output, or a missing bam or bai, stop the run at planning
  - Keys left out take the values of `new_config.example.yaml` with the new `schema/identify_swaps_defaults.yaml` on top; the schema needs `until: identify_swaps` and the table with this start
  - ATAC rows have their own QTLtools-mbv options, `modules: identify_swaps: mbv_extra_opt_atac` (default `--filter-mapping-quality 30`; `mbv_extra_opt` is for cDNA), so both modalities go in one run: bwa-mem's mapping quality is 60 at most, and the cDNA filter (150) would drop every ATAC read. Configs without the key get the default
  - `migrate_config.py` adds `samples: null` and `mbv_extra_opt_atac` to whole `identify_swaps` blocks
  - `helper_py_scripts/make_wasp_samples.py --mbv` writes the MBV samples table (default `mbv_samples.tsv`) from the bams' path patterns; `{donor}` is then optional (no donor column: the donor is the pool), e.g. `--cDNA '/path/to/{pool}/outs/gex_possorted_bam.bam'`. A wildcard can now be in a pattern more than once (STARsolo's bams have the pool twice)
  - Dry runs: `mbv_stage_multiome`, `mbv_stage_missing_bam`, `mbv_stage_no_samples`. Unit tests: `tests/unit/test_mbv.py`

---

## Alignment Support

- The aligner's outputs (count matrix, bams, Picard outputs) come from `lib/aligner.py`, so rules don't build STARsolo paths themselves; the prefix of `last_step` picks the aligner (`starsolo_*`, `cellranger_*` or `multiome_*`)
- `bamfilt_by_CB` writes the aligner's cell-filtered bam (multiome splits read cellranger-arc's, which no rule wrote)

### cellranger

- Added `cellranger count` for GEX-only runs (`last_step: cellranger_*`, config section `cellranger_count`: reference, `include_introns`, `extra_params`); its count matrix and bam are used for demultiplexing (vireo or none) and split bams. hashsolo with it raises an error for now (barcodes end with `-1`)
- Supports ATAC-based (along with RNA-based) vireo demultiplexing via cellranger-arc count.
- Supports cellranger-arc count for multiome preprocessing.
- Fixed: `modules: cellranger` was needed in the config of every run (STARsolo and cellranger-arc too); the `cellranger_count` rule is now defined only with `aligner: cellranger`
- Fixed: cellranger-arc count's log was in its output directory, which snakemake removes when the rule fails; it's now `{pool}_cellranger-arc-count.txt_<attempt>` in the pipeline's folder

### STARsolo

- `STARsolo_pipeline.count_matrix` picks the count matrix used after the alignment: `GeneFull` (default) or `Gene`; Gene's matrix files are gzipped like GeneFull's and the example config's `gene_*` paths end in `.gz`
- WASP mode (`STARsolo_pipeline.wasp`): `--waspOutputMode SAMtag` with the pool's vcf from `vcf_info`, and `vW` in the SAM attributes. STAR reads only the first sample's genotypes, so rule `wasp_vcf` writes every biallelic SNV of the pool's vcf as heterozygous. Pools without a vcf raise an error
- Per-pool memory allocation for `STARsolo_sort` based on input type (`wildcards.pool`)
- Modelled resource consumption approach for STARsolo
- `samtools index` is now a separate rule to prevent deletion of `STARsolo_sort` outputs on indexing errors
- Input file lines are now sorted when accessed via path in `input_processing.smk`

---

## Documentation

- Added tutorials: scRNA-seq and pooled snRNA-seq (one wildcard)
- ReadTheDocs search ranks the tutorials first and the API reference and development notes last (`search.ranking` in `.readthedocs.yaml`)
- Fixed the ReadTheDocs build's warnings: a header level jump in `sub_workflows.md` and sphinx-hoverxref's `RemovedInSphinx90Warning` (ignored in `conf.py`, as its latest release still raises it)
- New docs page `helper_scripts.md` ("Helper scripts", under Reference): each script of `helper_py_scripts/` and `helper_sh_scripts/`, what it does and an example (two for scripts with two modes), grouped as preparing inputs, after a run, run by the pipeline (the rules' own calls) and Python modules
- Removed obsolete parts of the docs: `sub_workflows.md`'s overview (global variables in the Snakefile), its empty "List of samples" section and the "Sub-Snakemake workflows" table of old file names (`*.snkmk`, `pheno_demux3`, `split_bams_gt`, `snv_aware_align`), now the files of `rules/`; `complex_tutorials.md`'s screenshots of the old flat config and its placeholder sections, now a table of the config's five sections; `set_up.md`'s anaconda3/2018.12 and Python 3.9.5 notes, now Snakemake ≥ 8.25, `envs/` and a dry run first; `python` → `python3` in `helper_scripts.md`
- `sub_workflows.md`, "Selectable Modules": the `start` values and every `start` / `until` pair with the stages it runs; the "Module description" table of old `last_step` names (placeholder rows) is now "Stages": what each stage does, its outputs, rule files and config blocks
- `sub_workflows.md`, "Selectable Modules": new "Inputs of each stage", a table per stage (`align`, `cellsnp`, `demux`, `split_bams`, `identify_swaps`, `wasp`) of what it needs, its config key and when it's required, each linked to its format in `optional_inputs.md`; the `start` table links there too
- `optional_inputs.md` is now "Input files" (same file name and anchors): every table lists each expected column with its type (`str`, `int`, `float`, `bool`, `path`, `list[str]`), whether it's required, a description and an example value; new sections for the fastq files (the path pattern per library and aligner), the reference files (with the gene info table's columns) and `chrom_sizes`; fixed the fastq list example (lines are `<pool>-cDNA`, not the fastq folder name) and noted that the wet-lab sheet's pool is looked up as `<pool>_cDNA` by kite and as `<pool>` by hashsolo

---

## Miscellaneous

- Demultiplex info file:
  - Renamed param: `Unique genes` → `gene_ids with an associated gene_name`
  - Added new param for stats on gene IDs lacking an associated gene name
- Accepted input styles for the pipeline (no headers for text files):
  - Pools only
  - Pools with per-pool STARsolo memory (empty = use default)
  - Multi-module setup via YAML (see schema)
- Removed `mode='w+'` when creating outputs in `create_Feat_Barc.py`
- Fixed issues with some packages in `basic_sctools.yaml`
- Upgraded `pyyaml` requirement to `6.0.2` in `sphinxdoc_requirements.txt`
- New docs page `optional_inputs.md` ("Optional input files"): the format of each user-provided table or file (fastq list, wet-lab sheet, `vcf_info`, the donor-name converters, swap correction file and versions, external labels, pools table, MBV reference, WASP samples table, genotype sets and remap genome) and which stages read it
