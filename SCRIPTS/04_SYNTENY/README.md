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