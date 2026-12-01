

**Code and data for:** *Tag-teaming to map a tough trait: Multiple syntenically conserved QTL underlie water use efficiency in Setaria and Sorghum*
 
---
 
## Overview
 
This repository contains the code and data links used to map plant-level water use efficiency (WUE) traits in *Setaria viridis* and *Sorghum bicolor*. Phenotypes come from 10 experiments on the Bellwether Phenotyping Facility (Donald Danforth Plant Science Center) under well-watered and water-limited conditions.
 
Four traits are analyzed: **height**, **biomass**, **water used**, and **WUE.resid**. The scripts perform image analysis, trait derivation, GWA mapping, MASH meta-analysis, GENESPACE synteny, permutation-based FDR, and cis-eQTL mapping.
 
---
 
## Repository structure
 
```
wue-plant/
├── R/                   # Shared R functions sourced by the analysis scripts
├── SCRIPTS/             # Analysis pipeline, run in numbered order
│   ├── 00_MISC/             # Helpers, setup, and miscellaneous utilities
│   ├── 01_PLANTCV/          # Image analysis: height and pixel area from Bellwether images
│   ├── 02_WUE_TRAITS/       # Trait derivation, WUE.resid, outlier filtering, heritability
│   ├── 03_GWA_MASH/         # GWA mapping (bigsnpr) and meta-analysis (mashr)
│   ├── 04_SYNTENY/          # GENESPACE synteny: Setaria–Sorghum and 19-genome comparison
│   ├── 05_FDR/              # Permutation-based FDR and odds ratios for syntenic QTL
│   └── 06_eQTL_MAPPING/     # cis-eQTL mapping of genes within scQTL
├── RAW-DATA/            # Input data (see "Data availability")
├── PLOTS/               # Figures produced by the scripts
├── citation.cff         # Citation metadata
├── LICENSE
└── sorghumWUE.Rproj     # RStudio project file
```
 
---
 
## Pipeline
 
The scripts in `SCRIPTS/` are numbered by analysis order. Each stage reads the outputs of the stage before it.
 
### `01_PLANTCV`: image analysis
Plant height and biomass accumulation are extracted from plant images with **PlantCV v4.0**.
 
### `02_WUE_TRAITS`: trait derivation
- Cumulative biomass and water use are smoothed with `loess`, then converted to daily (24 h) increments.
- **WUE.resid** is the genotype-specific residual from a linear model of daily biomass gain on daily water used (Feldman et al. 2018).
- In Sorghum, within-genotype growth-curve outliers are removed by dynamic time warping clustering (`dtwclust`, with the number of clusters chosen by `NbClust`).
- Broad-sense heritability is computed on a genotype-mean basis.
- Scaled per-genotype medians are exported as GWA phenotypes.
### `03_GWA_MASH`: association mapping and meta-analysis
- Mixed linear model GWA with `bigsnpr::big_univLinReg`, genomic control, and Bonferroni correction (α = 0.05).
- Population structure covariates: 3 fixed PCs in Setaria; 4 fixed PCs plus up to 6 phenotype-correlated PCs in Sorghum.
- Summary statistics are combined with **MASH** (`mashr`) using canonical and data-driven covariance matrices.
- Significance: lfsr < 0.05 and log₁₀ Bayes factor ≥ 5 (Setaria) or ≥ 3 (Sorghum). The Setaria threshold is stricter because of its slower LD decay.
- Significant SNPs are clumped at r² = 0.2 to define QTL.
- `big_univLinReg` and MASH workflow check: rerun on Brenton et al. (2016) phenotypes, including pericarp color (*yellowseed1*).
### `04_SYNTENY`: syntenically conserved QTL
- **GENESPACE** (which runs OrthoFinder and MCScanX) is run on *S. viridis* v4.1 and *S. bicolor* v5.1 from Phytozome.
- A QTL counts as an scQTL when a significant QTL for the same trait exists at the syntenic position in both species.
- A second GENESPACE run across 19 genomes tests whether each scQTL (representative Sorghum SNP ± 300 kb) lies in a syntenic block shared with other monocots and dicots.
### `05_FDR`: permutation testing
For each trait, 1,000 permutations of the synteny workflow are run, each using random markers equal in number to the MASH-significant set. These give the FDR and odds ratio for syntenic associations.
 
### `06_eQTL_MAPPING`: candidate gene prioritization
- Leaf RNA-seq comes from 91 Setaria (SDP) and 89 Sorghum (BAP) genotypes under both water treatments (JGI).
- Expression is quantile-normalized (`preprocessCore`), and per-genotype medians are used as phenotypes.
- Mapping uses the same mixed-model workflow as the GWA stage. A cis-eQTL is called significant at −log₁₀ P > 7 within 150 kb (Sorghum) or 500 kb (Setaria) of the gene.
---
 

 
### Requirements
 
**R (≥ 4.2)** with the following packages:
 
| Purpose | Packages |
|---|---|
| Data handling | `base R`,`tidyverse`, `future` / futureverse, `modelr`, `pcvr` |
| Outlier clustering | `dtwclust`, `NbClust` |
| Heritability | `lme4` |
| GWA mapping | `bigsnpr` (v1.12.2) |
| Meta-analysis | `mashr` |
| Synteny | `GENESPACE` (requires OrthoFinder and MCScanX on `PATH`) |
| eQTL normalization | `preprocessCore` (Bioconductor) |
 
**External tools:** PlantCV v4.0 (Python), bwa 0.7.17, Samtools 1.19.2, minimap2, transanno, PopLDdecay v3.42, OrthoFinder, MCScanX.
 

 
## Data availability
 
| Data | Location |
|---|---|
| Phenotype data (processed) | `RAW-DATA/` <!-- TODO: confirm what is included --> |
| Bellwether images and raw weights | <!-- TODO: e.g. Zenodo / CyVerse / Danforth DOI --> |
| Setaria genotypes (SDP) | Mamidi et al. (2020) |
| Sorghum genotypes (BAP) | Brenton et al. (2016) |
| Sorghum genotypes (Gates) | Morris et al. (2026) |
| RNA-seq | JGI Genome Portal, Project ID **1255697** |
| Reference genomes | Phytozome: *S. viridis* v4.1, *S. bicolor* v5.1 |
| Syntenic block coordinates | Supplementary Data 3 |
 
---
 
## Citation
 
If you use this code or data, please cite:
 
> Author list TBD. *Tag-teaming to map a tough trait: Multiple syntenically conserved QTL underlie water use efficiency in Setaria and Sorghum.* Journal, Year. DOI: TBD
 
Machine-readable citation metadata is in [`citation.cff`](citation.cff). GitHub's **"Cite this repository"** button will use it.
 
---
 
## License
 
See [`LICENSE`](LICENSE). <!-- TODO: state license name, e.g. MIT / GPL-3 -->
 
## Contact
 
Prashant Bhandari: <!-- TODO: email --> · Issues and questions: please open a [GitHub issue](../../issues).