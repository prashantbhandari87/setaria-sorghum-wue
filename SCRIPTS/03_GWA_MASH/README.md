# 03_GWA_MASH: GWA mapping and meta-analysis

`2.run_GWAS.R` runs genome-wide association mapping with `bigsnpr` for every trait in a phenotype file. `3.run_MASH2.R` combines the GWA results for one trait across experiments, treatments and days using MASH (`mashr`).

## Usage

### GWA mapping

Single dataset:

```bash
Rscript 2.run_GWAS.R -b /path/to/bedfile -f /path/to/famfile\
  -p /path/to/phenotypefile.csv -s 7 -c no/of/phenotype/columns -o projectcode
```

| Argument | Description |
|---|---|
| `-b`, `--bedfile` | PLINK `.bed` genotype file |
| `-f`, `--famfile` | PLINK `.fam` file |
| `-p`, `--phenofile` | Phenotype CSV from `02_WUE_TRAITS`. The first column must be the genotype ID |
| `-s`, `--startcols` | First trait column to map. Phenotypes are appended after the 6 standard `.fam` columns, so the first trait is column `7` |
| `-c`, `--phenocols` | Last trait column to map. Columns beyond the last trait are skipped with an error message |
| `-o`, `--projectcode` | Prefix for output files |

All datasets: fill in `DATASETS` in `run_gwas.sh`, then run it from this folder:

```bash
bash run_gwas.sh dryrun   # print the commands without running them
bash run_gwas.sh
```

Each trait produces `<projectcode><trait>_gwas.arrow` containing chromosome, position, effect estimate, standard error, and −log₁₀ p-value.

> **Note on the genotype `.rds` file:** this step is semi-automated and assumes a fixed data structure. The script does not read the `.bed` file directly. It looks for a `bigsnpr` `.rds` backing file in the same folder as the `.bed` file. Create it once beforehand with `bigsnpr::snp_readBed("TM021.bed")`. The script finds the folder by removing a file name matching `TM*.bed` from the `-b` path, and that folder must contain exactly one `.rds` file. or update the string pattern to mirror your directory structure.

### MASH

Single trait:

```bash
Rscript 3.run_MASH2.R -d /path/to/gwas_outputs -f "height.*_gwas.arrow$" \
  -o mash_height -c 10 -r /path/to/snps_random.csv
```

| Argument | Description |
|---|---|
| `-d`, `--csv_dir` | Folder containing the `.arrow` outputs from `2.run_GWAS.R` |
| `-f`, `--filepattern` | Regular expression matching the GWA files for one trait. Each matched file is one condition |
| `-o`, `--outname` | Prefix for output files |
| `-c`, `--chromosomes` | Number of chromosomes |
| `-r`, `--randomsnps` | CSV with a column `x` of random SNP IDs (`CHR:POS`) used to fit the MASH model | this randomsnps is a set of genomewide snps was generated prior to MASH by clumping all SNPs (regardless of pvalue) and is intended to include both null and non-null tests.

All traits: fill in `TRAITS` in `run_mash.sh`, then run it from this folder:

```bash
bash run_mash.sh dryrun   # print the commands without running them
bash run_mash.sh
```

For each chromosome, the outputs are `<outname><chr>.rds` (strong-signal SNP set), `<outname><chr>m.rds` (fitted MASH model), and `<outname><chr>m2.rds` (posterior results for the strong SNPs). Alternatively, all chromosomes can also be run together. Both approach led to the same result, however extensively hasnt been tested. chromosome wide maybe more suitable when dataset is too big and model fitting takes too long. 

## Data

| Input | Source |
|---|---|
| Genotypes (`.bed` / `.fam`) | Setaria: Mamidi et al. (2020); Sorghum BAP: Brenton et al. (2016); Sorghum Gates: Morris et al. (2026).
| Phenotype files | Generated in [`02_WUE_TRAITS`](../02_WUE_TRAITS) |
| Random SNP list | [*Setaria*]() [*Sorghum*]()
