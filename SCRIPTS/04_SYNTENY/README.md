# 04_SYNTENY: syntenically conserved QTL

Runs GENESPACE to find syntenic regions between genomes, then intersects the MASH results from both species with the Setaria–Sorghum synteny to identify syntenically conserved QTL (scQTL).


## Files

| File | Description |
|---|---|
| `genespace_dec18.R` | GENESPACE run for Setaria (v4.1) and Sorghum (v5.1) |was not written as executable scripts and run in aws. filepaths need to be altered accordingly|
| `genespace-all-geno-together.R` | Joint GENESPACE run across 19 genomes, used to test whether scQTL are conserved beyond Setaria and Sorghum |was not written as executable scripts and run in aws. filepaths need to be altered accordingly|
| `referencing-sbicolor-vs-others.R` | Pairwise GENESPACE runs, one genome against a reference at a time |optional. used only for cross-checking|was not written as executable scripts and run in aws. filepaths need to be altered accordingly|
| `snps-to-genes-exploratory.qmd` | For each trait, filters MASH results, finds genes near significant SNPs, and keeps those with a syntenic partner in the other species |was not written as executable scripts and run in local computer. filepaths need to be altered accordingly and has many dependencies. 

## Usage

GENESPACE runs:

```bash
Rscript genespace_dec18.R
Rscript genespace-all-geno-together.R
```

scQTL detection:

```bash
quarto render snps-to-genes-exploratory.qmd
```

## Requirements

- R packages: `GENESPACE`, `mashr`, `base R`, `tidyverse`, `data.table`, `furrr`, `collapse`, `kableExtra`, `tinytable`
- External tools: OrthoFinder, MCScanX
- Quarto, to render the `.qmd`

## Data

| Input | Source |
|---|---|
| Genome assemblies and annotations | Phytozome. Versions are listed in the paper |
| MASH results (`*m2.rds`) | Generated in [`03_GWA_MASH`](../03_GWA_MASH) |
| Gene coordinates (`sorghum_biomart.txt`, `setaria_biomart.txt`) | Phytozome BioMart export |
| `setaria_vs_sorghum.synHits.txt`, `combBed.txt` | GENESPACE outputs from `genespace_dec18.R` |
| Syntenic block coordinates (19 genomes) | Supplementary Data 3 |

## Session info
 
| Tool | Version |
|---|---|
| GENESPACE | 1.3.1 |
| OrthoFinder | <!-- TODO --> |
| MCScanX | <!-- TODO --> |
 
<details>
<summary>GENESPACE R session</summary>
 
```
R version 4.3.1
 
other attached packages:
[1] GENESPACE_1.3.1
 
loaded via a namespace (and not attached):
 [1] utf8_1.2.3                  generics_0.1.3
 [3] bitops_1.0-7                lattice_0.21-8
 [5] magrittr_2.0.3              grid_4.3.1
 [7] Matrix_1.6-1                R.oo_1.25.0
 [9] R.utils_2.13.0              restfulr_0.0.15
[11] GenomeInfoDb_1.36.1         fansi_1.0.4
[13] scales_1.2.1                XML_3.99-0.14
[15] Biostrings_2.68.1           codetools_0.2-19
[17] abind_1.4-5                 cli_3.6.1
[19] rlang_1.1.1                 crayon_1.5.2
[21] XVector_0.40.0              Biobase_2.60.0
[23] R.methodsS3_1.8.2           munsell_0.5.0
[25] DelayedArray_0.26.7         yaml_2.3.7
[27] S4Arrays_1.0.5              tools_4.3.1
[29] parallel_4.3.1              BiocParallel_1.34.2
[31] dplyr_1.1.4                 colorspace_2.1-0
[33] ggplot2_3.4.3               GenomeInfoDbData_1.2.10
[35] Rsamtools_2.16.0            SummarizedExperiment_1.30.2
[37] BiocGenerics_0.46.0         vctrs_0.6.5
[39] R6_2.5.1                    matrixStats_1.0.0
[41] BiocIO_1.10.0               stats4_4.3.1
[43] lifecycle_1.0.3             rtracklayer_1.60.1
[45] zlibbioc_1.46.0             S4Vectors_0.38.1
[47] dbscan_1.1-11               IRanges_2.34.1
[49] pkgconfig_2.0.3             pillar_1.9.0
[51] gtable_0.3.4                data.table_1.14.8
[53] glue_1.6.2                  Rcpp_1.0.11
[55] tibble_3.2.1                GenomicRanges_1.52.0
[57] GenomicAlignments_1.36.0    tidyselect_1.2.0
[59] MatrixGenerics_1.12.3       rjson_0.2.21
[61] igraph_1.5.1                compiler_4.3.1
[63] RCurl_1.98-1.12
```
 
</details>
 