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

Both PlantCV outputs and watering data have been deposited in [online](<link/>)

## Session info
 
<details>
<summary><code>1.pheno_prep.R</code></summary>
 
```
R version 4.3.0
 
attached base packages:
[1] parallel  stats     graphics  grDevices utils     datasets  methods
[8] base
 
other attached packages:
 [1] dtwclust_5.5.12   dtw_1.23-1        proxy_0.4-27      furrr_0.3.1
 [5] future_1.33.0     memoise_2.0.1     doParallel_1.0.17 iterators_1.0.14
 [9] foreach_1.5.2     mashr_0.2.69      ashr_2.2-54       tictoc_1.2
[13] modelr_0.1.11     pcvr_0.1.0        data.table_1.17.8 bigsnpr_1.12.21
[17] bigstatsr_1.6.2   arrow_12.0.1      lubridate_1.9.4   forcats_1.0.1
[21] stringr_1.6.0     dplyr_1.1.4       purrr_1.2.0       readr_2.1.5
[25] tidyr_1.3.1       tibble_3.3.0      ggplot2_4.0.2     tidyverse_2.0.0
[29] optparse_1.7.4
 
loaded via a namespace (and not attached):
  [1] RColorBrewer_1.1-3   jsonlite_2.0.0       magrittr_2.0.4
  [4] TH.data_1.1-4        estimability_1.4.1   modeltools_0.2-23
  [7] farver_2.1.2         nloptr_2.0.3         vctrs_0.6.5
 [10] minqa_1.2.5          SQUAREM_2021.1       rstatix_0.7.2
 [13] mixsqp_0.3-48        htmltools_0.5.8.1    truncnorm_1.0-9
 [16] broom_1.0.11         parallelly_1.45.1    htmlwidgets_1.6.4
 [19] plyr_1.8.8           sandwich_3.1-1       emmeans_1.8.7
 [22] zoo_1.8-14           cachem_1.1.0         igraph_1.5.0
 [25] mime_0.13            lifecycle_1.0.5      pkgconfig_2.0.3
 [28] Matrix_1.5-4.1       R6_2.6.1             fastmap_1.2.0
 [31] shiny_1.12.0         clue_0.3-65          digest_0.6.31
 [34] colorspace_2.1-0     patchwork_1.3.2      RSpectra_0.16-2
 [37] irlba_2.3.5.1        rmio_0.4.0           ggpubr_0.6.0
 [40] invgamma_1.1         timechange_0.3.0     abind_1.4-5
 [43] compiler_4.3.0       rngtools_1.5.2       bit64_4.6.0-1
 [46] withr_3.0.2          S7_0.2.0             backports_1.5.0
 [49] carData_3.0-5        viridis_0.6.5        bigassertr_0.1.7
 [52] ggsignif_0.6.4       MASS_7.3-60          scatterplot3d_0.3-44
 [55] flashClust_1.01-2    tools_4.3.0          otel_0.2.0
 [58] httpuv_1.6.16        flexclust_1.4-1      FactoMineR_2.8
 [61] glue_1.8.0           promises_1.5.0       nlme_3.1-162
 [64] bigparallelr_0.3.2   grid_4.3.0           reshape2_1.4.4
 [67] cluster_2.1.4        generics_0.1.4       gtable_0.3.6
 [70] bigsparser_0.7.3     tzdb_0.5.0           class_7.3-22
 [73] flock_0.7            hms_1.1.4            car_3.1-2
 [76] ggrepel_0.9.3        pillar_1.11.1        later_1.4.4
 [79] splines_4.3.0        getopt_1.20.4        lattice_0.21-8
 [82] survival_3.5-5       bit_4.6.0            tidyselect_1.2.1
 [85] gridExtra_2.3        stats4_4.3.0         DT_0.34.0
 [88] stringi_1.8.7        boot_1.3-28.1        codetools_0.2-19
 [91] multcompView_0.1-9   cli_3.6.5            RcppParallel_5.1.7
 [94] xtable_1.8-4         Rcpp_1.1.0           rmeta_3.0
 [97] globals_0.16.2       leaps_3.1            assertthat_0.2.1
[100] doRNG_1.8.6.2        lme4_1.1-33          listenv_0.9.0
[103] viridisLite_0.4.3    mvtnorm_1.2-2        scales_1.4.0
[106] ggridges_0.5.4       rlang_1.1.6          cowplot_1.2.0
[109] multcomp_1.4-28      shinyjs_2.1.0
```
 
</details>