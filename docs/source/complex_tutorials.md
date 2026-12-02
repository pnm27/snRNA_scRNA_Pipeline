# Demultiplex pooled snRNA seq datasets

This setup shows one complex workflow that will be simplified and streamlined by this pipeline. 

To make it more interesting, this tutorial will annotate individual samples through genotype based demultiplexing (using cellSNP-vireoSNP workflow) as well as HTO based demultiplexing (using kite-hashsolo workflow).

## Pipeline overwiew

The pipeline can be visualized as:

```{mermaid}
   %%{ 
      init: {
         "theme":"neutral",
         "themeVariables": {
           "fontSize":20,
           "primaryColor":"#BB2528",
           "primaryTextColor":"#fff",
           "primaryBorderColor":"#7C0000",
           "lineColor":"#F8B229",
           "secondaryColor":"#006100",
           "tertiaryColor":"#fff"
         },
         "flowchart": { "wrap": true, "width": 300 }
      }
   }%%

   flowchart TB
      subgraph cDNA
         direction TB
         id1[/cDNA fastqs/]-->|align|id2(STARsolo)-->|"filter cells"|id3("cellSNP (cellsnp-lite)")
         id3-->id6{"all genotypes<br/>available?"}
         subgraph PICARD
            direction LR
            A(CollectGcBiasMetrics)
            B(CollectRnaSeqMetrics)
         end
      end
      subgraph genotype-based
         id6-->|yes|id8("vireoSNP<br/>without<br/>genotypes")-->|identify<br/>swaps|id9(QTLtools-mbv)
         id9-->|"rectify<br/>swaps"|id11(vireoSNP)
         subgraph SNPs
            direction LR
            id4[("External Genotypes <br/>(SNParray or WGS)")]
            id5[("1000 Genomes Project")]
            style id4 fill:#348ceb,stroke:#333,stroke-width:4px
            style id5 fill:#348ceb,stroke:#333,stroke-width:4px
         end
      end
      subgraph demultiplex
         direction TB
         id12(custom scripts)-->id13[/"final count<br/>matrix"/]
      end
      subgraph kite
         direction TB
         id14[/HTO fastqs/]-->id18("run kallisto")
         id16("create feature<br/>barcode file")-->|"create mismatch<br/>FASTA<br/> and t2g files"|id17("featuremap<br/>(pachter/kite lab)")
         id17-->|mismatch<br/>FASTA|id15("build kallisto index")
         id15-->id18
         id18-->|"run bustools"|id19("correct, sort<br/>and<br/>count")
         id19-->|"hashing<br/>count<br/>matrix"|id20(hashsolo)
      end
      id2-->|"collect read stats"|PICARD
      SNPs-->|"common SNPs"|id3
      id4-->id9
      id4-->|"correct<br/>donors"|id11
      id11-->id12
      id2-->|"filter cells"|id20
      id20-->id12
      id6-->|no|kite
```

## Preparing target files

Firstly, we need a list of the pools to run (derived from our fastq files): the [fastq list](optional_inputs.md#fastq-list), from which `rules/input_processing.smk` reads the `{pool}` wildcard.

## Configuration File

Any use of this pipeline starts with the configuration file *new_config.yaml* (`new_config.example.yaml` has every key, with comments). It has five sections:

| Section | What it holds |
|---|---|
| `references` | genomes, barcode whitelists, regions and the tools' env modules |
| `workflow` | what to run: `aligner`, `start`, `until`, `picard_metrics`, `gt_check` (see {ref}`selectable modules <sub_workflows:Selectable Modules>`) |
| `experiment` | what was sequenced and how it's multiplexed: the fastq inputs, HTOs, the demultiplexing method and its `run_tag`, QC thresholds |
| `modules` | one block per tool or stage: its parameters, output dirs and folder structures (`fold_struct*`) |
| `execution` | per-rule overrides of the resources in `rules/resources.smk` |

The config is checked against `schema/config.schema.yaml` at the start of every run; [Config caveats](config_caveats.md) lists the keys that depend on each other. A config with the earlier flat layout (`last_step`) is converted by `helper_py_scripts/migrate_config.py`.
