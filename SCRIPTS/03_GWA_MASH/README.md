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
 ./run_gwas.sh dryrun   # print the commands without running them
./run_gwas.sh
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
 ./run_mash.sh dryrun   # print the commands without running them
./run_mash.sh
```

For each chromosome, the outputs are `<outname><chr>.rds` (strong-signal SNP set), `<outname><chr>m.rds` (fitted MASH model), and `<outname><chr>m2.rds` (posterior results for the strong SNPs). Alternatively, all chromosomes can also be run together. Both approach led to the same result, however extensively hasnt been tested. chromosome wide maybe more suitable when dataset is too big and model fitting takes too long. 

## Data

| Input | Source |
|---|---|
| Genotypes (`.bed` / `.fam`) | Setaria: Mamidi et al. (2020); Sorghum BAP: Brenton et al. (2016); Sorghum Gates: Morris et al. (2026).
| Phenotype files | Generated in [`02_WUE_TRAITS`](../02_WUE_TRAITS) |
| Random SNP list | [*Setaria*]() [*Sorghum*]()


## Session info
 
<details>
<summary><code>2.run_GWAS.R</code> and <code>3.run_MASH2.R</code></summary>
 
```
R version 4.3.0
 
attached base packages:
[1] parallel  stats     graphics  grDevices utils     datasets  methods  
[8] base
 
other attached packages:
 [1] furrr_0.3.1       future_1.33.0     memoise_2.0.1     doParallel_1.0.17
 [5] iterators_1.0.14  foreach_1.5.2     mashr_0.2.69      ashr_2.2-54
 [9] tictoc_1.2        modelr_0.1.11     pcvr_0.1.0        data.table_1.17.8
[13] bigsnpr_1.12.21   bigstatsr_1.6.2   arrow_12.0.1      lubridate_1.9.4
[17] forcats_1.0.1     stringr_1.6.0     dplyr_1.1.4       purrr_1.2.0
[21] readr_2.1.5       tidyr_1.3.1       tibble_3.3.0      ggplot2_4.0.2
[25] tidyverse_2.0.0   optparse_1.7.4
 
loaded via a namespace (and not attached):
 [1] abind_1.4-5          assertthat_0.2.1     backports_1.5.0
 [4] bigassertr_0.1.7     bigparallelr_0.3.2   bigsparser_0.7.3
 [7] bit_4.6.0            bit64_4.6.0-1        boot_1.3-28.1
[10] broom_1.0.11         cachem_1.1.0         car_3.1-2
[13] carData_3.0-5        cli_3.6.5            cluster_2.1.4
[16] codetools_0.2-19     compiler_4.3.0       cowplot_1.2.0
[19] digest_0.6.31        doRNG_1.8.6.2        DT_0.34.0
[22] emmeans_1.8.7        estimability_1.4.1   FactoMineR_2.8
[25] farver_2.1.2         fastmap_1.2.0        flashClust_1.01-2
[28] flock_0.7            generics_0.1.4       getopt_1.20.4
[31] ggpubr_0.6.0         ggrepel_0.9.3        ggridges_0.5.4
[34] ggsignif_0.6.4       globals_0.16.2       glue_1.8.0
[37] grid_4.3.0           gridExtra_2.3        gtable_0.3.6
[40] hms_1.1.4            htmltools_0.5.8.1    htmlwidgets_1.6.4
[43] igraph_1.5.0         invgamma_1.1         irlba_2.3.5.1
[46] jsonlite_2.0.0       lattice_0.21-8       leaps_3.1
[49] lifecycle_1.0.5      listenv_0.9.0        lme4_1.1-33
[52] magrittr_2.0.4       MASS_7.3-60          Matrix_1.5-4.1
[55] minqa_1.2.5          mixsqp_0.3-48        multcomp_1.4-28
[58] multcompView_0.1-9   mvtnorm_1.2-2        nlme_3.1-162
[61] nloptr_2.0.3         parallelly_1.45.1    patchwork_1.3.2
[64] pillar_1.11.1        pkgconfig_2.0.3      plyr_1.8.8
[67] R6_2.6.1             RColorBrewer_1.1-3   Rcpp_1.1.0
[70] rlang_1.1.6          rmeta_3.0            rmio_0.4.0
[73] rngtools_1.5.2       rstatix_0.7.2        S7_0.2.0
[76] sandwich_3.1-1       scales_1.4.0         scatterplot3d_0.3-44
[79] splines_4.3.0        SQUAREM_2021.1       stringi_1.8.7
[82] survival_3.5-5       TH.data_1.1-4        tidyselect_1.2.1
[85] timechange_0.3.0     tools_4.3.0          truncnorm_1.0-9
[88] tzdb_0.5.0           vctrs_0.6.5          viridis_0.6.5
[91] viridisLite_0.4.3    withr_3.0.2          xtable_1.8-4
[94] zoo_1.8-14
```