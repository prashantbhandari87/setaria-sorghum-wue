# 06_eQTL_MAPPING: cis-eQTL mapping

Maps expression QTL for genes in scQTL, using gene expression as the phenotype, to help prioritize candidate genes.


`1.prep_expression.R` turns RNA-seq TPM values into phenotype files for mapping. For each species and treatment, expression is quantile-normalized across samples, and the median value per genotype per treatment is used as the phenotype for each gene.


Each gene's expression is mapped with the same GWA script used for the plant traits ([`03_GWA_MASH`](../03_GWA_MASH)). A gene is considered to have a cis-eQTL when a significant SNP lies near the gene (150kb and 500kb from the gene in Sorghum and Setaria, respectively).

## Session info
 
| Step | Package |
|---|---|
| `1.prep_expression.R` | `preprocessCore` 1.74.0 |
| Mapping | Same session as GWA mapping (below) |
 
<details>
<summary><code>2.run_GWAS.R</code></summary>
 
```
R version 4.3.0
 
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base
 
other attached packages:
 [1] tictoc_1.2        modelr_0.1.11     pcvr_0.1.0        data.table_1.17.8
 [5] bigsnpr_1.12.21   bigstatsr_1.6.2   arrow_12.0.1      lubridate_1.9.4
 [9] forcats_1.0.1     stringr_1.6.0     dplyr_1.1.4       purrr_1.2.0
[13] readr_2.1.5       tidyr_1.3.1       tibble_3.3.0      ggplot2_4.0.2
[17] tidyverse_2.0.0   optparse_1.7.4
 
loaded via a namespace (and not attached):
 [1] tidyselect_1.2.1     viridisLite_0.4.3    farver_2.1.2
 [4] viridis_0.6.5        S7_0.2.0             fastmap_1.2.0
 [7] TH.data_1.1-4        bigassertr_0.1.7     flock_0.7
[10] digest_0.6.31        estimability_1.4.1   timechange_0.3.0
[13] lifecycle_1.0.5      cluster_2.1.4        multcompView_0.1-9
[16] survival_3.5-5       magrittr_2.0.4       compiler_4.3.0
[19] rlang_1.1.6          rngtools_1.5.2       tools_4.3.0
[22] igraph_1.5.0         ggsignif_0.6.4       doRNG_1.8.6.2
[25] htmlwidgets_1.6.4    bit_4.6.0            scatterplot3d_0.3-44
[28] RColorBrewer_1.1-3   rmio_0.4.0           abind_1.4-5
[31] multcomp_1.4-28      bigsparser_0.7.3     withr_3.0.2
[34] grid_4.3.0           ggpubr_0.6.0         xtable_1.8-4
[37] ggridges_0.5.4       emmeans_1.8.7        scales_1.4.0
[40] iterators_1.0.14     MASS_7.3-60          flashClust_1.01-2
[43] cli_3.6.5            mvtnorm_1.2-2        generics_0.1.4
[46] tzdb_0.5.0           getopt_1.20.4        minqa_1.2.5
[49] splines_4.3.0        assertthat_0.2.1     parallel_4.3.0
[52] vctrs_0.6.5          boot_1.3-28.1        Matrix_1.5-4.1
[55] sandwich_3.1-1       jsonlite_2.0.0       carData_3.0-5
[58] car_3.1-2            patchwork_1.3.2      hms_1.1.4
[61] bit64_4.6.0-1        ggrepel_0.9.3        rstatix_0.7.2
[64] FactoMineR_2.8       foreach_1.5.2        bigparallelr_0.3.2
[67] glue_1.8.0           nloptr_2.0.3         codetools_0.2-19
[70] cowplot_1.2.0        DT_0.34.0            stringi_1.8.7
[73] gtable_0.3.6         lme4_1.1-33          pillar_1.11.1
[76] htmltools_0.5.8.1    R6_2.6.1             doParallel_1.0.17
[79] lattice_0.21-8       backports_1.5.0      leaps_3.1
[82] broom_1.0.11         Rcpp_1.1.0           gridExtra_2.3
[85] nlme_3.1-162         zoo_1.8-14           pkgconfig_2.0.3
```
 
</details>
 