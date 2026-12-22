# Input files

Every file a run reads that you provide: the fastqs, the references, and the tables of each stage. For each one this page gives the config key that points to it, the stage that reads it and when, and its format: every expected column with its type, whether it's required, and an example value. All paths go in the config; `null` turns an optional input off.

Which of these a stage needs is listed in [Inputs of each stage](sub_workflows.md#inputs-of-each-stage).

## Overview

| Input | Config key | Read by | Needed when |
|---|---|---|---|
| [Fastq list](#fastq-list) | `experiment: inputs: select_fastqs` | every run from the fastqs | `workflow: start: align` (not read with `start: split_bams`, `identify_swaps` or `wasp`) |
| [Fastq files](#fastq-files) | `experiment: inputs: fastqs_dir`, `R1_suffix`, `R2_suffix`, `multiome_suffix` | `align`, `kite` (HTO counts) | `workflow: start: align` |
| [Reference files](#reference-files) | `references`, `modules: STARsolo: genome_pick`, `modules: cellranger: ref`, `modules: cellranger_arc: ref` | `align`, Picard, the h5ad rules, `split_bams` | `workflow: start: align`; some for later stages too |
| [Wet-lab sheet](#wet-lab-sheet) | `experiment: inputs: wet_lab_info` | `kite` (HTO counts), `hashsolo` demultiplexing | HTO runs (`experiment: hto: enabled`, `demultiplexing: method: solo` or `both`) |
| [Pool info (vcf_info)](#pool-info-vcf_info) | `modules: gt_demux: vcf_info` | cellSNP, vireo, STARsolo's WASP mode | genotype demultiplexing (`method: vireo` or `both`); `STARsolo: wasp` |
| [All-donor VCF](#all-donor-vcf) | `modules: gt_demux: donors_per_pool_file` | vireo | genotyped runs with a 2-column `vcf_info` |
| [Reference SNP sites](#reference-snp-sites) | `modules: gt_demux: genome_1k_ref` | cellSNP | pileups without a per-pool VCF (e.g. `run_tag: wo_gt`) |
| [Vireo donor-name converter](#vireo-donor-name-converter) | `modules: gt_demux: donorName_conv` | demultiplexing (vireo h5ads) | vireo's donor names need renaming in the h5ad |
| [Swap correction file](#swap-correction-file) | `modules: demultiplex: swap_correction` | final h5ads (`demux_final`), `split_bams` | confirmed donors per pool; `split_by: input: final`, `start: split_bams` |
| [Demultiplex versions](#demultiplex-versions) | `modules: demultiplex: swap_correction: versions` | as the swap correction file | the version column holds names, not `<tool>:<run_tag>` |
| [External donor labels](#external-donor-labels) | `modules: split_bams: split_by: external: file` | `split_bams` | `split_by: input: external` |
| [Pools table (bams.tsv)](#pools-table-bamstsv) | `modules: split_bams: split_by: external: pools` | `split_bams` | `start: split_bams` with bams outside the aligner's folders |
| [Split-bam donor-name converter](#split-bam-donor-name-converter) | `modules: split_bams: donor_name_converter` | `split_bams` | per-donor bams should carry other names |
| [Reference genotypes for MBV](#reference-genotypes-for-mbv) | `modules: identify_swaps: ref_vcf` | `identify_swaps` (QTLtools mbv) | `workflow: until: identify_swaps` |
| [MBV samples table (mbv_samples.tsv)](#mbv-samples-table-mbv_samplestsv) | `modules: identify_swaps: samples` | `identify_swaps` | `workflow: start: identify_swaps` |
| [WASP samples table (wasp_samples.tsv)](#wasp-samples-table-wasp_samplestsv) | `modules: wasp: samples` | `wasp` | `workflow: until: wasp` or `start: wasp` |
| [WASP sample names](#wasp-sample-names) | `modules: wasp: sample_names` | `wasp` | donors were swap-corrected (`final_donor`), or pools or donors aren't named as in the genotypes, and the samples table leaves `final_donor` / `vcfID` empty |
| [WASP genotype sets](#wasp-genotype-sets) | `modules: wasp: genotypes` | `wasp` | `workflow: until: wasp` or `start: wasp` |
| [WASP remap references](#wasp-remap-references) | `modules: wasp: rna: remap`, `atac: remap` | `wasp` | `start: wasp`; or a genome other than the aligner's |

General rules for the tables:

- **Separator by extension.** `.tsv` is tab-separated and `.csv` comma-separated. Where `.txt` is accepted, it is noted for that file (the pool info file reads `.txt` as space-separated; the external labels read it as tab-separated).
- **Header row.** Every table has one, except the [fastq list](#fastq-list) and `chrom_sizes`. Where the columns are found by position instead of name, the section says so.
- **Pool and donor names** must match the `{pool}` names of the run (the fastq list, or the pools of the labels) and can't contain `/`.
- **Paths** in tables are best given as absolute paths: jobs may run from another directory on the cluster.

### Column types

The "type" of a column in the tables below:

| Type | Meaning | Example |
|---|---|---|
| `str` | text, used as it is (case-sensitive unless the column says otherwise) | `P1` |
| `int` | a whole number | `6` |
| `float` | a number with decimals | `0.02` |
| `bool` | `True` / `False` (`yes` / `no` and `1` / `0` where noted) | `True` |
| `path` | a path to a file or folder that exists; absolute paths are safest | `/data/vcf/P1.vcf.gz` |
| `list[str]` | several values in one cell, with the separator the column names | `D1,D2,D3` |

```{note}
The pool info file, the wet-lab sheet and the two donor-name converters are read with pandas, which guesses each column's type. A name column holding only numbers (pools named `1`, `2`, ...) is read as integers and then doesn't match the run's `{pool}` or donor names, which are text. Give names at least one letter (`P1`), in every table. The other tables are read as text throughout.
```

## Fastq list

`experiment: inputs: select_fastqs`. Required with `workflow: start: align`; not read when the run starts at `split_bams`, `identify_swaps` or `wasp`.

A text file with **no header**, one pool per line. Columns are tab-separated and found by position. Lines starting with `#` and empty lines are skipped.

| column | type | required | description | example |
|---|---|---|---|---|
| 1 | `str` | yes | the pool, as `<pool>-cDNA` or `<pool>`: `-cDNA` is removed to get the `{pool}` name, which fills the aligner's `fold_struct` | `P1-cDNA` |
| 2 | `int` | no | RAM, in MB, that STAR needs for this pool. Empty, or no column: the default of `rules/resources.smk`. A value that isn't a whole number gives a warning and the default | `64000` |

```text
P1-cDNA
P2-cDNA	64000
# P3-cDNA	(skipped)
```

The YAML and directory forms of this list are still being reworked (see TODO).

## Fastq files

`experiment: inputs`. Read by `align`, and by `kite` for the hashtag (HTO) libraries. Each pool's fastqs are found by a pattern built from the config, not listed one by one:

| Library | Aligner | Pattern | With the example config and pool `P1` |
|---|---|---|---|
| cDNA | `STARsolo`, `cellranger` | `<fastqs_dir: cDNA><STARsolo fold_struct>*<R1_suffix>` and the same with `<R2_suffix>` | `projdir/fastq_files/Sample_P1-cDNA/P1-cDNA*R1*fastq.gz` |
| HTO | `STARsolo` (kite) | `<fastqs_dir: HTO><STARsolo fold_struct with -cDNA as -HTO>*<R1_suffix>` and `<R2_suffix>` | `projdir/fastq_files/Sample_P1-HTO/P1-HTO*R1*fastq.gz` |
| cDNA and ATAC | `cellranger_arc` | `<fastqs_dir: cDNA><STARsolo fold_struct>*<multiome_suffix>` and the same under `<fastqs_dir: ATAC>` | `projdir/fastq_files/Sample_P1-cDNA/P1-cDNA*.fastq.gz` |

| key (`experiment: inputs`) | type | description | example |
|---|---|---|---|
| `fastqs_dir: cDNA`, `HTO`, `ATAC` | `path` | the folder above each pool's fastq folder, per library; ends with `/` | `projdir/fastq_files/` |
| `R1_suffix`, `R2_suffix` | `str` (glob) | the end of the R1 and R2 file names | `R1*fastq.gz` |
| `multiome_suffix` | `str` | the end of every fastq of a multiome pool (R1, R2, R3, I1) | `.fastq.gz` |

- **Format:** gzipped (`.gz`) or plain fastq. STARsolo reads `.gz` files with `zcat`.
- **Several lanes** of a pool are all used: every file matching the pattern, in sorted order (R1 and R2 must sort alike).
- **cellranger count** also needs 10x's file names, `<sample>_S<n>_L<nnn>_R1_001.fastq.gz`: it takes its `--sample` from them.
- **cellranger-arc:** a fastq is ATAC when its path has `atac` in it and cDNA when it has `cdna` (any case), so the two folders must be named that way. All fastqs of one library of a pool are in one folder.
- `helper_sh_scripts/create_fastq_samp_links_general.bash` links each sample's fastqs into one folder (see [Helper scripts](helper_scripts.md)).

## Reference files

`references`, and the genome of each aligner. Mostly read by `align`; the stages after it reuse the same genome.

| File | Config key | type | Read by | Format | example |
|---|---|---|---|---|---|
| STAR index | `modules: STARsolo: genome_pick: genome` | `path` (folder) | STARsolo | made by `STAR --runMode genomeGenerate`, by a STAR compatible with `references: tools: star` | `references/STAR_genome_dirs/Hs_GRCh38/star_2710a_gencode44_89o` |
| Splice junction overhang | `modules: STARsolo: genome_pick: overhang` | `int` | STARsolo | read length − 1, as the index was built | `89` |
| Gene annotation | `modules: STARsolo: genome_pick: gtf` | `path` | STARsolo; WASP's cDNA remap | GTF, of the index | `references/gencode.v44.primary_assembly.annotation.gtf` |
| Genome fasta | the aligner's build: `modules: STARsolo: genome_pick: fasta`, or `modules: cellranger_arc` / `cellranger: ref: fasta` (see below) | `path` | Picard GC bias; the BED of `reg_chr_bed` | fasta, of the index | `references/GRCh38_gencode44.primary_assembly.genome.fa` |
| refFlat | the aligner's build: `modules: STARsolo: genome_pick: flat_ref`, or `modules: cellranger_arc` / `cellranger: ref: flat_ref` (see below) | `path` | Picard RNA-seq metrics | UCSC refFlat of the GTF | `gene_annotations/refFlat_v44.txt` |
| Gene info | the aligner's build: `modules: STARsolo: genome_pick: gene_info_file`, or `modules: cellranger_arc` / `cellranger: ref: gene_info_file` (see below) | `path` | every rule that writes an h5ad (gene names, mitochondrial genes) | a table, see below | `gene_annotations/all_genes_EnsemblInfo_110.csv` |
| cellranger reference | `modules: cellranger: ref: genome` | `path` (folder) | cellranger count | a 10x reference (`cellranger mkref`) | `references/refdata-gex-GRCh38-2024-A` |
| cellranger-arc reference | `modules: cellranger_arc: ref: genome` | `path` (folder) | cellranger-arc count; WASP's remaps by default | a 10x multiome reference (`cellranger-arc mkref`) | `references/cellranger_GRCh38_Gencode_44` |
| Barcode whitelist | `references: whitelist` | `path` | STARsolo, kite (`bustools correct`) | 10x's whitelist of the kit: one cell barcode per line, no header | `whitelists/3M-february-2018.txt` |
| Regular chromosomes | `references: reg_chr_bed` | `path` | `split_bams` (final bams: reads elsewhere are left out) | BED, no header: chromosome (`str`), start (`int`, 0), end (`int`, its length). Made from the genome fasta when the file doesn't exist | `references/Homo_sapiens_GRCh38_reg_chr.bed` |
| Chromosome prefix | `references: chr_prefix` | `str` or `null` | `split_bams` | the prefix of the bams' chromosome names | `chr` (`null` for `1`, `2`, ...) |
| Mitochondrial gene prefix | `references: mito_prefix` | `str` | QC of the h5ads; mito reads of `split_bams` | the start of the mitochondrial gene names | `MT-` |

**The aligner's genome build.** The fasta, refFlat and gene info are those of the build the reads were aligned to: `modules: STARsolo: genome_pick` with `aligner: STARsolo`, else `modules: cellranger_arc: ref` / `modules: cellranger: ref`. Those refs get them by merging their build of `references: genome_builds`, as the `STARsolo_genome_dir` entries do:

```yaml
  cellranger_arc_genome_dir:
    gencode38: &cellR_gen38
      <<: *gen38          # gtf, fasta, gene_info_file, flat_ref of the build
      genome: references/cellranger_GRCh38_Gencode_38
```

A cellranger / cellranger-arc ref without its build (configs from before) still takes the files from `modules: STARsolo: genome_pick`, which can be another build than the reference's. The cellranger / cellranger-arc reference's own `genes/genes.gtf.gz` is still the GTF of WASP's remap and `wasp_h5ad`.

**Gene info** (`gene_info_file`): `.csv` (comma-separated), or `.tsv` / `.txt` (tab-separated), with one header row, which is skipped. The first three columns are read by **position**, one row per gene:

| column | type | required | description | example |
|---|---|---|---|---|
| 1 | `str` | yes | the gene ID without its version: the count matrix's IDs lose theirs (`ENSG00000198888.2` → `ENSG00000198888`) before they're matched | `ENSG00000198888` |
| 2 | `str` | yes | the gene name, which becomes the h5ad's `var` name | `MT-ND1` |
| 3 | `str` | yes | the gene's chromosome; `1`–`22`, `X`, `Y` and `MT`, with or without `chr`, are the regular ones | `MT` |

```text
gene_id,gene_name,chromosome_name
ENSG00000198888,MT-ND1,MT
ENSG00000141510,TP53,17
```

## Wet-lab sheet

`experiment: inputs: wet_lab_info`. Read by the HTO stages: `kite` (the feature barcodes of each pool) and `hashsolo` demultiplexing (each hashtag's sample). Not needed for runs without HTOs.

**Tab-separated** (`.tsv`; kite reads it as tab-separated whatever its extension), one row per sample (hashtag) per pool. The column names are yours; the config says which column is which, by their order in two lists:

- `modules: kite: columns_to_pick`: pool, hashtag, hashtag barcode sequence
- `modules: hashsolo: columns_to_pick`: pool, hashtag, hashtag barcode sequence, sample ID

| column (default name) | type | required | description | example |
|---|---|---|---|---|
| pool (`unique_sample_ID`) | `str` | yes | the pool of the row, matched case-insensitively. kite looks for `<pool>_cDNA` with every `-` of the pool as `_`; hashsolo looks for the `{pool}` name itself. The two `columns_to_pick` lists can name different pool columns | `P1_cDNA` (kite), `P1` (hashsolo) |
| hashtag (`hashtag`) | `str` | yes | the hashtag's name, as it should appear in the HTO counts | `HTO1` |
| hashtag barcode (`ab_barcode`) | `str` | yes | the hashtag's barcode sequence (`A`, `C`, `G`, `T`), as long as `modules: kite: k_mer_length` | `GTCAACTCTTTAGCG` |
| sample ID (`SubID`) | `str` | hashsolo | the sample (donor) carrying the hashtag; names the cells' donor in the h5ad | `S001` |

```text
unique_sample_ID   pool   hashtag   ab_barcode        SubID
P1_cDNA            P1     HTO1      GTCAACTCTTTAGCG   S001
P1_cDNA            P1     HTO2      TGATGGCCTATTGGG   S002
```

with `modules: hashsolo: columns_to_pick: [pool, hashtag, ab_barcode, SubID]` and kite's default list.

- With two hashtags per sample, set `modules: hashsolo: hto_sep` to the separator in the hashtag and barcode columns, e.g. `HTO1_HTO2` and `AATCG..._ATCGG...`.
- `helper_py_scripts/create_wet_lab_info.py` can build this sheet from the wet-lab's files.

## Pool info (vcf_info)

`modules: gt_demux: vcf_info`. Read by genotype demultiplexing (`experiment: demultiplexing: method: vireo` or `both`). vireo always needs it, for the number of donors in each pool. Also read by STARsolo's WASP mode (`modules: STARsolo: wasp: true`), which needs its VCF column.

One header row, then one row per pool. The columns are found by **position**; their names in the header don't matter. The file has either 2 or 4 columns:

| column | type | required | description | example |
|---|---|---|---|---|
| 1 (pool) | `str` | yes | the `{pool}` name; each pool once | `P1` |
| 2 (number of donors) | `int` | yes | the donors pooled, vireo's `-N` | `6` |
| 3 (donors) | `list[str]`, `,`-separated | 4-column form | the pool's donors, as named in the VCF. Not read by the pipeline yet: a record for you, but the column must be there for the VCF to be the 4th | `D1,D2,D3` |
| 4 (VCF) | `path` | 4-column form | the pool's VCF with its donors' genotypes, bgzipped and indexed | `/data/vcf/P1.vcf.gz` |

**2 columns:** vireo runs without per-pool genotypes; a genotyped run gives vireo the [all-donor VCF](#all-donor-vcf) instead.

```text
pool    n_donors
P1      6
P2      8
```

**4 columns:** each pool has its own VCF.

```text
pool    n_donors   donors                     vcf
P1      3          D1,D2,D3                   /data/vcf/P1.vcf.gz
P2      2          D4,D5                      /data/vcf/P2.vcf.gz
```

- **What the VCF is used for:** `modules: gt_demux: pool_vcf_use` (default `[pileup, vireo]`) sets it. `pileup` makes it the sites of cellSNP's pileup, and `vireo` passes it to vireo as the donor genotypes.
- **STARsolo's WASP mode** needs the 4-column form: every pool aligned needs a VCF.
- **Separator:** `.tsv` is tab-separated, `.csv` comma-separated (quote the donors cell, e.g. `"D1,D2,D3"`) and `.txt` space-separated.
- **Multi-VCF runs** (`genotype: multi_vcf: true`) have one VCF column per run, named in `modules: gt_demux: vcf_info_columns: vcf`.

## All-donor VCF

`modules: gt_demux: donors_per_pool_file`. A single bgzipped (`.vcf.gz`), indexed VCF with the genotypes of all donors, on the chromosome names of the bams, with the FORMAT field of `modules: gt_demux: donor_genotype` (default `GT`). vireo reads it when the run is genotyped and the [pool info](#pool-info-vcf_info) has 2 columns. `null` otherwise.

## Reference SNP sites

`modules: gt_demux: genome_1k_ref`. A bgzipped VCF of common SNP sites, e.g. 1000 Genomes with MAF ≥ 5%, on the same chromosome names as the bams. cellSNP piles up these sites when there is no per-pool VCF to use: runs without genotypes, a 2-column pool info file, or `pool_vcf_use` without `pileup`.

## Vireo donor-name converter

`modules: gt_demux: donorName_conv`. Renames vireo's donors (the VCF sample IDs) in the demultiplexed h5ad, e.g. to the study's subject IDs. `file: null` keeps vireo's names.

`.csv`, or tab-separated `.tsv` / `.txt`. The config names the table and its columns:

| key | type | description | example |
|---|---|---|---|
| `file` | `path` or `null` | the table | `projdir/donor_names.csv` |
| `header_lev` | `int` | number of header rows (default 1) | `1` |
| `pool_col` | `str` | name of the pool column | `pool` |
| `donor_col` | `str` | name of the column with vireo's donor names | `vcf_id` |
| `convert_col` | `str` | name of the column with the new names | `SubID` |
| `new_h5ad_colname` | `str` | obs column of the h5ad that gets the new names | `SubID_vs` |

The table, one row per pool and donor:

| column (key) | type | required | description | example |
|---|---|---|---|---|
| pool (`pool_col`) | `str` | yes | the `{pool}` name, matched exactly | `P1` |
| donor (`donor_col`) | `str` | yes | the donor as vireo named it (the VCF sample ID) | `GENO_0001` |
| new name (`convert_col`) | `str` | yes | the name to give it; donors not in the table keep vireo's name | `S001` |

```text
pool,vcf_id,SubID
P1,GENO_0001,S001
P1,GENO_0002,S002
```

## Swap correction file

`modules: demultiplex: swap_correction`. A table of the confirmed donors of each pool, e.g. after checking the genotypes (`identify_swaps`). It is read for:

- **the final h5ad of each pool** (`demux_final`): which demultiplexing version to use, and the renamed or dropped donors
- **splitting by those h5ads** (`split_bams: split_by: input: final`)
- **`workflow: start: split_bams`**: its pools are the pools of the run

`.csv` or `.tsv`, one row per pool and donor. The column names are yours; the config names them (`file` is the table):

| column (key) | type | required | description | example |
|---|---|---|---|---|
| pool (`pool_column`) | `str` | yes | the `{pool}` name | `P1` |
| version (`version_column`) | `str` | yes | the pool's demultiplexing version: `<tool>:<run_tag>` (tool `solo`, `vireo` or `both`), two runs of two tools separated by `,`, or a name in [`versions`](#demultiplex-versions). One version per pool | `vireo:w_gt`, `solo:hto,vireo:w_gt`, `w_gt` |
| donor as demultiplexed (`donor_from`) | `str` | yes | the donor in the version's h5ad (e.g. the VCF ID, or `donor2` without genotypes) | `donor2` |
| confirmed donor (`donor_to`) | `str` | yes (may be empty) | its confirmed name; empty drops the donor (`Removed`) | `donA` |
| status (`status_column`) | `bool` | no | `True`, `yes` or `1` (any case) keeps the donor; any other value drops it. Pools with no donor kept aren't split | `True` |

Other columns (e.g. the statistics the decision was made on) are ignored.

```text
Sample   Donor_name  Solution  final_status  Version_used
P1       donor2      donA      True          w_gt
P1       donor3      donB      True          w_gt
P2       donor4                False         w_gt
```

The stand-alone `helper_py_scripts/donor_bams.py` reads the same kind of table to name per-donor bams. See [Per-donor bams named by the swap correction file](sub_workflows.md#per-donor-bams-named-by-the-swap-correction-file-stand-alone).

## Demultiplex versions

`modules: demultiplex: swap_correction: versions`. What the names in `version_column` mean, when they aren't `<tool>:<run_tag>`:

- **a JSON file** whose `demultiplex_paths` gives each name's `demux` (h5ad) dir and, optionally, its `info` (stats) dir, e.g. `demul_samples_annotate_h5ad_template.json`:

  ```json
  {"demultiplex_paths": {
      "w_gt": {"demux": "/data/demux/vireo_w_gt/", "info": "/data/info/vireo_w_gt/"},
      "wo_gt": {"demux": "/data/demux/vireo_wo_gt/"}}}
  ```

- **a map in the config**, from each name to `<tool>:<run_tag>` (a run of this pipeline) or to `{demux, info, tool}`:

  ```yaml
  versions:
    w_gt: "vireo:w_gt"
    old: {demux: /data/old_demux/, info: /data/old_info/, tool: vireo}
  ```

The fields of a version:

| field | type | required | description | example |
|---|---|---|---|---|
| name (the key) | `str` | yes | a value of `version_column` | `w_gt` |
| `demux` | `path` (folder) | yes | the dir with that version's h5ads; ends with `/` | `/data/demux/vireo_w_gt/` |
| `info` | `path` (folder) | no | the dir with its stats files | `/data/info/vireo_w_gt/` |
| `tool` | `str` | no (config map only) | `solo` or `vireo`; default: `split_bams: split_by: demux` | `vireo` |

In each version's dirs, the h5ad and stats file names follow the tool's `fold_struct` and `final_count_matrix_h5ad`.

## External donor labels

`modules: split_bams: split_by: external: file`, with `split_by: input: external`. Donor labels made outside the pipeline, used to split the bams instead of this run's demultiplexing: e.g. a pooled, annotated h5ad of many pools.

A pooled `.h5ad`, or a table (`.csv`, or tab-separated `.tsv` / `.txt`; optionally `.gz`), with one row per cell. The column names are yours; the config names them:

| column (key) | type | required | description | example |
|---|---|---|---|---|
| barcode (`barcode_column`) | `str` | tables; `null` in an h5ad takes the obs names | the cell's barcode, unique within its pool once `barcode_transformations` have made it the bam's `CB` tag | `NPSAD-P12_L1_AAACCTGAGC-1` |
| donor (`donor_column`, default `individualID`) | `str` | yes | the cell's donor, which names its per-donor bam. Cells labelled `Doublet`, `Negative`, `Not Present`, `doublet`, `unassigned` or `Removed`, or with no donor, are left out | `R1234567` |
| pool (`pool_column`) | `str` | yes | the cell's pool of origin; `pool_transformations` make it the `{pool}` name | `P12` |

Other columns (or obs columns) are ignored. Every value is read as text.

The other keys of `split_by: external`:

| key | type | description | example |
|---|---|---|---|
| `barcode_transformations` | list of steps | from the file's barcodes to the bam's `CB` tags | `[{type: pythonic, operation: split, by: "_"}, {type: pythonic, operation: select_index, index: -1}]` |
| `pool_transformations` | list of steps | from the file's pool names to the `{pool}` names | `[{type: regex, pattern: "^", replacement: "NPSAD-"}]` |
| `min_barcode_fraction` | `float` | least fraction of a bam's sampled reads with a `CB` tag that are from the labelled cells (default `0.02`); below it the run stops (`check_external_barcodes`) | `0.02` |

```text
barcode                     individualID   pool_of_origin
NPSAD-P12_L1_AAACCTGAGC-1   R1234567       P12
```

The run stops when the transformed barcodes don't look like the bam's CB tags. See [Splitting bams by external donor labels](sub_workflows.md#splitting-bams-by-external-donor-labels) for the transformation steps.

## Pools table (bams.tsv)

`modules: split_bams: split_by: external: pools`, with `workflow: start: split_bams`. The bam of each pool, when the bams aren't where the aligner's `bams_dir` and `fold_struct` put them. `null`: the aligner's folders.

Tab-separated, or comma-separated for `.csv`, one row per pool; the columns are found by these names:

| column | type | required | description | example |
|---|---|---|---|---|
| `pool` | `str` | yes | the `{pool}` name: the labels' pools after `pool_transformations`, or the swap correction file's pools. No `/`; each pool once | `samp1` |
| `bam` | `path` | yes | the pool's coordinate-sorted bam, with `CB` tags (multiome: the gex bam) | `/abs/root/dayA/samp1/samp1_Aligned.sortedByCoord.out.bam` |
| `bai` | `path` | no | its index; empty, or no column: `<bam>.bai` | `/abs/root/dayA/samp1/samp1_Aligned.sortedByCoord.out.bam.bai` |
| `atac_bam` | `path` | multiome (`cellranger_arc`) with `split_bams: modalities: [cDNA, ATAC]` | the pool's ATAC bam | `/abs/arc/samp1/outs/atac_possorted_bam.bam` |
| `atac_bai` | `path` | no | its index; empty, or no column: `<atac_bam>.bai` | `/abs/arc/samp1/outs/atac_possorted_bam.bam.bai` |

```text
pool    bam
samp1   /abs/root/dayA/samp1/samp1_Aligned.sortedByCoord.out.bam
samp3   /abs/root/dayB/samp3/samp3_Aligned.sortedByCoord.out.bam
```

- **Pools of the labels that aren't in the table** aren't split, with a warning. If none of them is in the table, the run stops.
- **A missing bam or bai** stops the run, with every missing file listed.
- **The bams are only read.** Derived bams go to `split_bams: temp_dir`.
- **Multiome** (`cellranger_arc`): `bam` is the gex bam; with ATAC in `split_bams: modalities`, every pool needs an `atac_bam` too (a missing one stops the run).

See [Bams outside the aligner's folders](sub_workflows.md#bams-outside-the-aligners-folders-pools-table) for a one-liner that builds the table.

## Split-bam donor-name converter

`modules: split_bams: donor_name_converter`. Renames the donors before the bams are split, so that each per-donor bam is named by the new name. `file: null` keeps the demultiplexed names.

A **comma-separated** table (read as CSV, whatever its extension), one row per donor. The column names are yours; the config names them:

| column (key) | type | required | description | example |
|---|---|---|---|---|
| from (`from_column`) | `str` | yes | the donor as demultiplexed or labelled | `GENO_0001` |
| to (`to_column`) | `str` | yes | the name its per-donor bam gets (no `/`) | `R1234567` |

With external labels, donors missing from the table keep their names.

```text
vcf_id,individualID
GENO_0001,R1234567
GENO_0002,R7654321
```

## Reference genotypes for MBV

`modules: identify_swaps: ref_vcf`. A bgzipped (`.vcf.gz`), indexed VCF with the genotypes of the expected donors, on the chromosome names of the bams. QTLtools mbv checks each per-donor bam against all of them, which shows sample swaps. The bams are the run's split bams (`mbv_inp: vireo_outs`); otherwise, `mbv_inp` is a path template of other bams. With `workflow: start: identify_swaps` they are the bams of the [MBV samples table](#mbv-samples-table-mbv_samplestsv).

## MBV samples table (mbv_samples.tsv)

`modules: identify_swaps: samples`. Required for `workflow: start: identify_swaps`: the bams QTLtools mbv checks as they are, with no split (bams of one donor each). Tab-separated, or comma-separated for `.csv`, with one row per bam; the columns are found by these names:

| column | type | required | description | example |
|---|---|---|---|---|
| `pool` | `str` | yes | pool or sample (no `/`) | `S1` |
| `bam` | `path` | yes | the bam, coordinate-sorted | `/path/to/S1/outs/gex_possorted_bam.bam` |
| `donor` | `str` | no | the donor (no `/`). Empty, or no column: the pool | `D1` |
| `modality` | `str` | no | `cDNA` or `ATAC` (any case). Empty, or no column: `cDNA` | `ATAC` |
| `bai` | `path` | no | the bam's index; empty, or no column: `<bam>.bai` | `/path/to/S1/outs/gex_possorted_bam.bam.bai` |

```text
pool	modality	bam
S1	cDNA	/path/to/S1/outs/gex_possorted_bam.bam
S1	ATAC	/path/to/S1/outs/atac_possorted_bam.bam
```

- One row per pool, donor and modality: each gives one output, `<mbv_out_dir><fold_struct><mbv_suffix>` (by default `S1_S1_cDNA.bamstat.txt`).
- ATAC rows take the options of `mbv_extra_opt_atac` (default `--filter-mapping-quality 30`) instead of `mbv_extra_opt`, so both modalities go in one table and one run.
- A missing bam or bai stops the run, with all of them listed.
- `helper_py_scripts/make_wasp_samples.py --mbv` writes the table from the bams' path patterns (see [Helper scripts](helper_scripts.md)).
- See [QTLtools-mbv on existing bams](sub_workflows.md#qtltools-mbv-on-existing-bams).

## WASP samples table (wasp_samples.tsv)

`modules: wasp: samples`. Required for `workflow: until: wasp` and `start: wasp`. It lists the per-donor bams to WASP-filter, and each donor's genotype ID. Tab-separated, or comma-separated for `.csv`, with one row per donor bam; the columns are found by these names (`helper_py_scripts/make_wasp_samples.py` writes it from per-donor bams, e.g. split bams, or from the bams of libraries that aren't multiplexed (STARsolo, cellranger, cellranger-arc), with the pool as the donor: see [Helper scripts](helper_scripts.md)):

| column | type | required | description | example |
|---|---|---|---|---|
| `pool` | `str` | yes | pool (no `/`) | `P1` |
| `donor` | `str` | yes | donor (no `/`) as the final demultiplexing named it: after `split_bams`, the split bam's donor (e.g. its VCF ID) | `D2` |
| `final_donor` | `str` | no | the donor after swap correction (no `/`); names the output bam in its pool's folder (`<wasp_dir><modality>/<pool>/<final_donor>.after_wasp.bam`), once per pool and modality. Swap corrections are only applied to the h5ad files so far, so the split bams keep the demultiplexed name. Empty, or no column: from the [sample names](#wasp-sample-names), else the donor. With no `final_donor` column in either table, a warning says no swap corrections are assumed | `D3` |
| `modality` | `str` | no | `cDNA` or `ATAC` (any case). Empty, or no column: with `start: wasp`, `cDNA`; after `split_bams`, every split modality of the donor (`split_bams: modalities`), unless the donor has a row of its own for that modality | `cDNA` |
| `vcfID` | `list[str]`, `;`-separated (or `,` in a tab-separated table) | no | the final donor's genotype sample ID(s) in its genotype set (as in the VCF; a `sample` column is read too), with no whitespace in an ID. They're written one per line to the file given as `--samples` to `find_intersecting_snps.py` (WASP takes a file, whose lines it reads up to the first whitespace, or a comma-separated string). Empty, or no column: from the [sample names](#wasp-sample-names), else the final donor's name | `GENO_0003` |
| `bam` | `path` | `start: wasp` | the per-donor bam (coordinate-sorted) | `/data/split/Sample_P1-cDNA/D2.bam` |
| `bai` | `path` | no | the bam's index; empty, or no column: `<bam>.bai` | `/data/split/Sample_P1-cDNA/D2.bam.bai` |
| `genotype_set` | `str` | with more than one set | the [genotype set](#wasp-genotype-sets) holding `vcfID`: a key of `modules: wasp: genotypes` | `wgs` |

```text
pool    donor   final_donor  vcfID       bam                                  genotype_set
P1      D1      D1           GENO_0001   /data/split/Sample_P1-cDNA/D1.bam    wgs
P1      D2      D3           GENO_0003   /data/split/Sample_P1-cDNA/D2.bam    array
```

Multiome samples (`start: wasp`): one row per bam, e.g. the gex and ATAC bams of a cellranger-arc run:

```text
pool    donor   final_donor  vcfID       modality  bam
S001    S001    S001         NDA_0001    cDNA      /data/arc/S001/outs/gex_possorted_bam.bam
S001    S001    S001         NDA_0001    ATAC      /data/arc/S001/outs/atac_possorted_bam.bam
```

**Checks:**

- Missing columns, an empty pool or donor, `/` in names, a modality other than `cDNA` or `ATAC`, and duplicated (pool, donor, modality) rows stop the run.
- So do two donors of a pool and modality with the same `final_donor` (an empty one counts as the donor).
- Both a `vcfID` and a `sample` column stop the run (keep `vcfID`).
- So does a `genotype_set` that isn't in `modules: wasp: genotypes`.
- Every `sample` must be in its set's genotypes. A rule checks this once, before any WASP job.
- After `split_bams`, split donors not in the table aren't filtered, with a warning. If none is in the table, the run stops.
- With `start: wasp`, a missing bam or bai stops the run, with all of them listed.

## WASP sample names

`modules: wasp: sample_names`. Optional. The final donor and genotype sample ID(s) of each demultiplexed donor (or of every donor of a pool). The bams are split by the final demultiplexing, but swap corrections are only applied to the h5ad files so far. So a donor whose labels were swapped needs its corrected name, which names its WASP outputs, and the VCF ID of that corrected donor. It also covers pools or donors not named as in the genotypes, e.g. one donor per pool, named after the pool. It fills the [samples table](#wasp-samples-table-wasp_samplestsv)'s rows with no `final_donor` or `vcfID`. Tab-separated, or comma-separated for `.csv`; the columns are found by these names:

| column | type | required | description | example |
|---|---|---|---|---|
| `pool` | `str` | yes | pool | `Pool_A` |
| `donor` | `str` | no | the donor, as the final demultiplexing named it; empty, or no column: every donor of the pool | `D2` |
| `final_donor` | `str` | no | the donor after swap correction (no `/`); empty: the donor | `D3` |
| `vcfID` | `list[str]`, `;`- or `,`-separated | yes | genotype sample ID(s) of the final donor, as in the VCF (no whitespace in an ID). A `sample` column, as in tables from before `vcfID`, is read too | `SUBJ_0103` |

```text
pool       donor   final_donor  vcfID
Pool_A     D1      D1           SUBJ_0101
Pool_A     D2      D3           SUBJ_0103
Pool_A     D3      D2           SUBJ_0102
Pool_B             Pool_B       SUBJ_0201
```

Here `Pool_A`'s `D2` and `D3` were swapped: `D2`'s split bam is WASP-filtered with `SUBJ_0103`'s genotypes and written as `<wasp_dir>cDNA/Pool_A/D3.after_wasp.bam`. As with the split bams, each pool has its own folder, so a final donor in several pools (e.g. a donor run in two pools) gets one bam per pool, none overwriting another; within a pool and modality a final donor can only be given once.

**No swap corrections:** without a `final_donor` column, here or in the samples table, a warning says that no swap corrections are assumed, and `final_donor` is copied from `donor`. Outputs are then named as before, so a run looks the same whether or not swaps were corrected:

```text
Warning: WASP samples table wasp_samples.tsv and sample names table names.tsv have no final_donor column: no swap corrections assumed (final_donor = donor)
```

Rows whose `final_donor` is empty while the column exists are listed in a warning too.

A row's `final_donor` and `vcfID`, in order: the samples table's; else the (pool, donor) row here; else the pool's row (empty donor); else the donor (for `vcfID`: the final donor's name). An empty `pool` or `vcfID`, `/` in `final_donor` and duplicated (pool, donor) rows stop the run. The IDs are checked against the genotypes like the table's.

## WASP genotype sets

`modules: wasp: genotypes`. Named sets, e.g. one for WGS and one for SNP arrays. Each set is one of:

- **`h5_dir`:** a folder with WASP's `snp_index.h5`, `snp_tab.h5` and `haps.h5`, made with WASP's `snp2h5`.
- **`vcf` and `chrom_sizes`:** per-chromosome VCFs, given as a path pattern with `{chrom}`, e.g. `/data/wgs/myVcf_{chrom}.vcf.gz`. `chrom_sizes` is a two-column file of chromosome and length, as for `snp2h5 --chrom`; `{chrom}` is filled with its names, so with files named `myVcf_chr1.vcf.gz` and a `chrom_sizes` naming `1`, `2`, ..., the pattern is `myVcf_chr{chrom}.vcf.gz`. Chromosomes of `chrom_sizes` with no file (e.g. `chrM`, alt contigs) are left out, with a warning; no file at all stops the run. Rule `wasp_snp2h5` converts the set once to `<wasp_dir>genotypes/<set>/` with WASP's `snp2h5`, which keeps every sample and site of the VCFs (WASP picks each donor's sample and its heterozygous sites).

  `snp2h5` reads each file as one chromosome (the CHROM of its first record), and only text VCF: the files must be `.vcf.gz` or `.vcf`, one chromosome each, no BCF. Split or convert other VCFs first, e.g. `bcftools view -r chr1 -Oz -o myVcf_chr1.vcf.gz all.bcf` (and `-S samples.txt` to keep only your samples; `helper_py_scripts/wasp_check_inputs.py set-samples` lists them).

The keys of a set:

| key | type | required | description | example |
|---|---|---|---|---|
| name (the key) | `str` | yes | the set's name, as in the samples table's `genotype_set` | `wgs` |
| `h5_dir` | `path` (folder) | this, or `vcf` with `chrom_sizes` | the folder with `snp_index.h5`, `snp_tab.h5` and `haps.h5` | `/data/wasp_h5/wgs/` |
| `vcf` | `str` (path pattern with `{chrom}`) | with `chrom_sizes`, instead of `h5_dir` | the per-chromosome VCFs, ending in `.vcf.gz` or `.vcf` | `/data/array/myVcf_{chrom}.vcf.gz` |
| `chrom_sizes` | `path` | with `vcf` | the chromosomes' names and lengths | `/data/hg38.chrom.sizes` |

`chrom_sizes` has **no header**; its columns are separated by tabs or spaces and found by position. Lines starting with `#` and empty lines are skipped:

| column | type | required | description | example |
|---|---|---|---|---|
| 1 | `str` | yes | the chromosome's name, which fills `{chrom}` | `chr1` |
| 2 | `int` | yes | its length, in bases | `248956422` |

```text
chr1	248956422
chr2	242193529
```

```yaml
modules:
  wasp:
    genotypes:
      wgs: {h5_dir: /data/wasp_h5/wgs/}
      array: {vcf: '/data/array/myVcf_{chrom}.vcf.gz', chrom_sizes: /data/hg38.chrom.sizes}
```

**Chromosome names:** WASP matches a bam's chromosome to the genotypes' as it is or with the `chr` prefix added or stripped, so `chr1` bams work with genotypes naming `1` (and the other way round); other differences, e.g. `chrM` vs `MT`, leave that chromosome without SNPs. Each job checks that the bam and the genotypes have chromosomes in common this way before it starts.

## WASP remap references

The references the reads over SNPs are remapped to. They must be those the bams were aligned to.

| key (`modules: wasp`) | type | required | description | example |
|---|---|---|---|---|
| `rna: remap: genome` | `path` (folder) or `null` | `start: wasp` with cDNA rows | the STAR index; `null` after `split_bams`: the aligner's reference | `/path/to/STAR_index/` |
| `rna: remap: gtf` | `path` or `null` | no | the GTF, plain or gzipped; `null`: STARsolo's `genome_pick` gtf when the genome is the aligner's | `/path/to/genes.gtf.gz` |
| `atac: remap: bwa_index` | `path` or `null` | `start: wasp` with ATAC rows | the bwa-indexed fasta; `null` after `split_bams`: the cellranger-arc reference's `fasta/genome.fa` | `/path/to/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa` |

- **cDNA:** `modules: wasp: rna: remap`: the STAR index (`genome`) and, optionally, the GTF (`gtf`, plain or gzipped: a `.gz` one is unzipped into the donor's `work_dir` folder for STAR and removed when STAR is done, also if the job fails). After `split_bams`, `null` takes the aligner's reference: STARsolo's `genome_pick`, or the `star` folder of the cellranger / cellranger-arc reference. The STAR that remaps is its own env module, `references: tools: wasp_star` (`null`: `star`, the aligner's), since an index loads only in a STAR compatible with the one that built it: a cellranger / cellranger-arc reference's `star` folder was built by that cellranger's STAR, so set `wasp_star` to a STAR that reads it (without it, those aligners give a warning), or rebuild the index (see [config caveats](config_caveats.md)).
- **ATAC:** `modules: wasp: atac: remap: bwa_index`: the bwa-indexed fasta. After `split_bams`, `null` takes the cellranger-arc reference's `fasta/genome.fa` (`cellranger-arc mkref` indexes it for bwa).
- **With `start: wasp`:** each modality of the samples table needs its own (`genome` for cDNA rows, `bwa_index` for ATAC rows).

See [WASP filtering of per-donor bams](sub_workflows.md#wasp-filtering-of-per-donor-bams) for the jobs, outputs and usage.
