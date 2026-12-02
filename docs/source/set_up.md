# Executing the Pipeline

## Installing dependencies

- **Snakemake.** The pipeline needs Snakemake 8.25 or newer and Python 3.10 or newer. `requirements/new_snakemake.yaml` is the conda env it is run from.
- **Rule envs.** The conda envs of the rules are in `envs/` (run with `--use-conda`); the other tools (e.g. STAR, cellranger, QTLtools, WASP) are env modules, named in `references: tools` of the config (run with `--use-envmodules`).
- **pip.** `current_pip_req.txt` lists the python packages of the env the helper scripts were written with.

## Setting up profiles

The info for setting up profiles for different workload managers is mentioned [here](https://github.com/Snakemake-Profiles). `workflow_profile/config.yaml` has the pipeline's own settings (e.g. the limit on WASP jobs running at once).

## Executing Pipeline

Check the run first with a dry run:

```bash
snakemake -n --configfile new_config.yaml
```

`run_snakemake.sh` activates the env and starts Snakemake with a cluster profile and the workflow profile. Its header is for LSF; set its account, queue, log paths, conda env and profile for your cluster, then submit it:

```bash
bsub < run_snakemake.sh
```
