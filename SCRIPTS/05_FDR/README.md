# 05_FDR: permutation-based FDR for syntenic SNPs

`permutation_fdr.R` estimates how many syntenic SNPs would be expected by random chance for each trait.


For each trait, the script shuffles genomic positions in Sorghum and Setaria, matching the number of significant SNPs in each species. Each random position goes through the same workflow as the real SNPs. 
This is repeated 1,000 times per trait, giving a null distribution of syntenic SNP counts. 

For each trait, the false discovery rate is calculated as the mean number of syntenic SNPs across permutations divided by the observed number


## Session info
 
<details>
<summary><code>permutation_fdr.R</code></summary>
 
```
R version 4.3.0
 
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base
 
other attached packages:
 [1] furrr_0.3.1       future_1.33.0     data.table_1.17.8 collapse_2.0.10
 [5] lubridate_1.9.4   forcats_1.0.1     stringr_1.6.0     dplyr_1.1.4
 [9] purrr_1.2.0       readr_2.1.5       tidyr_1.3.1       tibble_3.3.0
[13] ggplot2_4.0.2     tidyverse_2.0.0
 
loaded via a namespace (and not attached):
 [1] gtable_0.3.6       compiler_4.3.0     tidyselect_1.2.1   Rcpp_1.1.0
 [5] parallel_4.3.0     globals_0.16.2     scales_1.4.0       R6_2.6.1
 [9] generics_0.1.4     pillar_1.11.1      RColorBrewer_1.1-3 tzdb_0.5.0
[13] rlang_1.1.6        stringi_1.8.7      S7_0.2.0           timechange_0.3.0
[17] cli_3.6.5          withr_3.0.2        magrittr_2.0.4     digest_0.6.31
[21] grid_4.3.0         hms_1.1.4          lifecycle_1.0.5    vctrs_0.6.5
[25] glue_1.8.0         listenv_0.9.0      farver_2.1.2       codetools_0.2-19
[29] parallelly_1.45.1  tools_4.3.0        pkgconfig_2.0.3
```
 
</details>