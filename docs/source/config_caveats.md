# Config caveats

The config (`new_config.yaml`) is checked at the start of every run against `schema/config.schema.yaml` by `lib/config_check.py`. It lists every problem at once, each with why it's a problem:

```text
2 problem(s) in the config (see docs/source/config_caveats.md):

experiment: demultiplexing: method: 'solo' isn't allowed here
  Why: hashsolo (method solo or both) isn't supported with cellranger count yet: its cell barcodes end with '-1' and the HTO counts' (kite) don't

Unknown key(s) 'untill' in workflow.
  Why: only these keys are read there: aligner, gt_check, picard_metrics, until. A typo, or a key of the old layout? (helper_py_scripts/migrate_config.py converts old configs)
```

The rules across keys are the `allOf` list of the schema, each with its explanation (`x-explain`); add a rule there to catch a new mistake, and a case to `tests/unit/test_config_check.py`. Warnings (`x-warnings`) are printed and the run goes on.

## Caught at the start of a run

| Caveat | What to do |
|---|---|
| The pipeline reads only the new layout (`references`, `workflow`, `experiment`, `modules`, `execution`); a config with `last_step` stops the run. | `python3 helper_py_scripts/migrate_config.py new_config.yaml -o new_config.migrated.yaml` (keep the old config in `backups/`, which git ignores) |
| A key given twice in a YAML file: YAML keeps the last value and silently drops the first (e.g. two `gencode38o90` genomes). The check and `migrate_config.py` both stop on it. Overriding a key merged from an anchor (`<<: *gen38`) is fine. | Keep one of them. |
| Unknown keys stop the run at the top level and in `workflow`, `experiment` (and its sections) and `execution`: a typo would otherwise be ignored. | Fix the key; the error lists the keys read there. |
| `add_to_previous` names the tool of the earlier run, `method` the tool run now: adding hashsolo to a vireo run is `method: solo`, `add_to_previous: vireo` (the old `add_solo`). | Set both, and `modules: demultiplex: previous_run_tag` (the earlier run's `run_tag`; null isn't accepted). |
| Multi-VCF runs (`genotype: multi_vcf: true`) support only `method: vireo`, need `{vcf_type}` in `modules: gt_demux: fold_struct` and the vcf columns in `vcf_info_columns: vcf`, and can't split bams yet. | |
| `until: split_bams` or `identify_swaps` needs a demultiplexing method: bams are split by the donors it finds, unless they're split by external labels (`split_by: input: external`) or the run starts at `split_bams` (existing demultiplexing). | |
| `swap_correction: versions` names the versions in `version_column`: a JSON file (its `demultiplex_paths`, e.g. the h5ad annotation template) or a map to `<tool>:<run_tag>` or `{demux, info, tool}`. A version the file names but `versions` doesn't stops the run. `status_column`: values other than True (`True`, `yes`, `1`) drop the donor. | Without `versions`, `version_column` holds `<tool>:<run_tag>` (a bare run tag such as `w_gt` stops the run). |
| `workflow: start` is required: `align` runs from the fastqs (as configs before it did); `split_bams` needs `split_by: input: external` or `final` and `until: split_bams` or `identify_swaps`; with `final`, also `modules: demultiplex: swap_correction` (`file`, `pool_column`, `version_column`), whose pools and versions it splits. | Old configs: `migrate_config.py` writes `start: align`. |
| `split_by: input: external` needs `split_by: external: file` and `pool_column`; tables also need `barcode_column`. Transformation steps are checked against the h5ad annotation schema's step definitions. | |
| With `workflow: start: split_bams`, keys left out of the config take the values of `new_config.example.yaml` with `schema/split_bams_defaults.yaml` on top (e.g. the output dirs `projdir/...` of `modules: split_bams`, `donor_column: individualID`, the barcode steps keeping the part after the last `_`, `gt_check: no`). Configs starting at `align` get no defaults. | Set what differs; check the dry run's paths. |
| `split_by: external: pools` (a table of the bam of each pool) needs `workflow: start: split_bams` (`split_by: input: external` or `final`); with `aligner: cellranger_arc`, `bam` is the gex bam and the ATAC bams (`split_bams: modalities` ATAC) are in `atac_bam`. Its pools are the labels' pools after `pool_transformations`, or those of the swap correction file. | Pools of the labels without a row aren't split (a warning; none at all stops the run); a listed pool without its bam or bai stops the run at planning. |
| hashsolo (`method: solo` or `both`) needs `experiment: hto: enabled: true` with `multiplexing`, and `experiment: inputs: wet_lab_info`. It isn't supported with cellranger count (barcodes end with `-1`) or multiome (`cellranger_arc`) yet. | |
| With `experiment: hto: enabled: true`, `multiplexing` (`single` or `multiple`) picks the kite rules; without it no HTO rule exists. | |
| `aligner: cellranger` needs `modules: cellranger` (`bams_dir`, `ref`). | |
| `until: wasp` needs the WASP env module (`references: tools: wasp`), a samples table (`modules: wasp: samples`) and at least one genotype set (`modules: wasp: genotypes`), each either `h5_dir` or `vcf` with `chrom_sizes`. After `split_bams` it needs `gt_check: no`. `start: wasp` needs `until: wasp`, and the remap reference of each modality in the samples table (`modules: wasp: rna: remap: genome`, `atac: remap: bwa_index`; checked at planning); keys left out take the values of `new_config.example.yaml` with `schema/wasp_defaults.yaml` on top. | Samples table: the `sample` IDs are checked against the sets' `haps.h5` (rule `wasp_check_inputs`) and the bams' chromosome names against the genotypes' (each `wasp_prepare_rna` / `wasp_prepare_atac` job), before the long steps. |
| `start: identify_swaps` needs `until: identify_swaps` and the MBV samples table (`modules: identify_swaps: samples`); keys left out take the values of `new_config.example.yaml` with `schema/identify_swaps_defaults.yaml` on top. The bams are checked as they are (no split), so each should hold one donor. | Missing bams or bais stop the run at planning; `ref_vcf` must be set (the example's path is a placeholder). |
| `split_bams: modalities` with `ATAC` needs `aligner: cellranger_arc`. Every modality is split by the same labels (the cDNA demultiplexing, or the external labels). | The ATAC bam's CB tags are checked against the labels' barcodes first (rule `check_barcodes_atac`). |
| Enums: `workflow: aligner` (`STARsolo`, `cellranger`, `cellranger_arc`), `start` (`align`, `split_bams`, `identify_swaps`, `wasp`), `until` (`align`, `cellsnp`, `demux`, `split_bams`, `identify_swaps`, `wasp`), `method` (`solo`, `vireo`, `both`, null), `add_to_previous` (`solo`, `vireo`, null), `hto: multiplexing` (`single`, `multiple`, null). | |
| Warning: Picard runs on STARsolo runs only; `picard_metrics` is ignored for cellranger and cellranger-arc. | Set it to null to silence the warning. |

## Not caught: know these

| Caveat | Why it isn't caught |
|---|---|
| `{modality}` in `split_bams`' `fold_struct_hash`, `fold_struct_bams` and `fold_struct_donor` is filled with `cDNA`: the bams are split by the cDNA demultiplexing (multiome: vireo's cDNA output, or the h5ad's `SubID_vs_cdna`). | One hash file and cell-filtered bam per pool; splitting by the ATAC assignment is in TODO. |
| `until` always includes the alignment: the indexed bam, or Picard's metrics when `picard_metrics` is set. Some old `last_step` values (e.g. `STARsolo_demux` without Picard, `*_cellsnp`, `cellranger_demux`, `multiome_gt_demux`) didn't, so their runs now also index the bam (or run Picard). A run that only rebuilds final h5ads from earlier runs (swap correction) needs the alignment outputs to exist; on a project that was aligned they do, and nothing re-runs. | It's how `until` works (`rules/produce_targets.smk`: `UNTIL_STAGES`). |
| `modules` and `references` accept any key, so a typo there (e.g. `modules: STARsolo: bams_dri`) isn't reported; a missing key the rules need fails when the rule is built. | Their keys vary by project (genomes, optional suffixes). |
| `modules: STARsolo: fold_struct` (`Sample_{pool}-cDNA/{pool}-cDNA`) is also the fastq folder of the HTO (kite, with `-cDNA` → `-HTO`) and cDNA fastqs, and the folder of h5ads without demultiplexing: changing it moves those too. | To be split into one `fold_struct` per module (TODO). |
| `demux_run_type` became `genotype: enabled` (`wo_gt` → false, anything else → true). Its other values (e.g. `w_gt_2`) only named the run; `migrate_config.py` says so, and `run_tag` names the run's sub-folder. | The old value isn't in the new config. |
| The unused `fold_struct_gt_demux2` is dropped by `migrate_config.py`. | |
| The schema's `modules: STARsolo: gene_barcodes` default (`_Solo.out/Gene/filtered/barcodes.tsv.gz`) now applies; a duplicate entry without a default overrode it before. It only matters for a config without the key. | |
| The files the config points to (fastqs, `vcf_info` and its columns, VCFs, the wet lab file) are read when the rules are built or run, not by the check. | They are data, not config. |
| WASP's remap genome (`modules: wasp: rna: remap: genome`, default the aligner's reference) must be the one the bams were aligned to, or reads remap elsewhere and are dropped. The `star` folder of a cellranger / cellranger-arc reference was built by an older STAR, which the cluster's STAR may refuse to load ("Genome version ... is INCOMPATIBLE"): then set the remap's own STAR module, `references: tools: wasp_star`, to a STAR that reads it (by default the remap uses `star`, the aligner's, with a warning for cellranger / cellranger-arc), or build a STAR index from that reference's fasta and gtf and set `rna: remap: genome` (and `gtf`). Likewise for ATAC, `atac: remap: bwa_index` must be the fasta the ATAC bams were aligned to. | Only STAR can tell, when the job runs. |
| WASP runs from its env module: `WASP_HOME` must be set by it (each job stops with a message if not) and its `python` must have PyTables. The `sample` IDs must be the genotype IDs in the sets, not the donor names (unless they're the same). | The module and h5 files are read when the jobs run. |
| At most `wasp_slots` WASP jobs run at a time: 100 from `workflow_profile/config.yaml` (`resources`), or `--resources wasp_slots=N`. Without either, nothing limits them, and the temporary bams in `work_dir` can fill the disk. It limits running jobs (prepare, remap, finish), not donors: a donor's temporary files stay in `work_dir` between its jobs, so more donors than `wasp_slots` can have files there at once. | Snakemake's global resources are set on the command line or in a profile. |
| External labels (`split_by: input: external`): whether the barcode and pool transformations give the bams' CB tags and `{pool}` names is only known once the labels are read. Missing bams stop the run when the pools are known; a barcode mismatch stops it at `check_external_barcodes`, before the bams are split. With `start: split_bams` the bams must be where the aligner's `bams_dir` and `fold_struct` put them. | They are data, not config. |
