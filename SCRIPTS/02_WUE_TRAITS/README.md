# 02_WUE_TRAITS: phenotype preparation

Takes PlantCV outputs and watering data from each experiment and generates phenotype files for GWA mapping.

## Usage

Single experiment:

```bash
Rscript 1.pheno_prep.R -p /path/to/pcv_file -w /path/to/water_file -c projectcode
```

| Argument | Description |
|---|---|
| `-p`, `--pcvfile` | PlantCV output file |
| `-w`, `--waterdata` | Watering and weighing data file |
| `-c`, `--projectcode` | Experiment code, used as the prefix for output files |

All experiments: fill in the `DATASETS` list in `run_pheno_prep.sh`, then run it from this folder:

```bash
 ./run_pheno_prep.sh
```

## Data

| Input | Source |
|---|---|
| PlantCV outputs | Generated in [`01_PLANTCV`](../01_PLANTCV), or download from <!-- TODO: link --> |
| Watering data | <!-- TODO: link --> |
