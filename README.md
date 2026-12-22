# Setaria–Sorghum WUE

Code for *Tag-teaming to map a tough trait: Multiple syntenically conserved QTL underlie water use efficiency in Setaria and Sorghum*.

Height, biomass, water used and WUE.resid were measured in *Setaria viridis* and *Sorghum bicolor* across 10 experiments on the Bellwether Phenotyping Facility (Donald Danforth Plant Science Center), mapped by GWA and MASH, and compared across species using synteny.

[preprint](https://www.biorxiv.org/content/10.64898/2026.12.18.774929v1)

## Pipeline

| Step | Description |
|---|---|
| [`01_PLANTCV`](SCRIPTS/01_PLANTCV) | Image analysis with PlantCV |
| [`02_WUE_TRAITS`](SCRIPTS/02_WUE_TRAITS) | Phenotype preparation for GWA mapping |
| [`03_GWA_MASH`](SCRIPTS/03_GWA_MASH) | GWA mapping (`bigsnpr`) and meta-analysis (`mashr`) |
| [`04_SYNTENY`](SCRIPTS/04_SYNTENY) | GENESPACE synteny and syntenically conserved QTL |
| [`05_FDR`](SCRIPTS/05_FDR) | Permutation-based FDR for syntenic SNPs |
| [`06_eQTL_MAPPING`](SCRIPTS/06_eQTL_MAPPING) | cis-eQTL mapping of genes in scQTL |

Shared R functions are in `R/`.



## Data

| Data | Source |
|---|---|
| Bellwether images | https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD4637 |
| Setaria genotypes (SDP) | [Mamidi et al. (2020)](https://doi.org/10.1038/s41587-020-0681-2)
| Sorghum genotypes (BAP / Gates) | [Brenton et al. (2016)](https://doi.org/10.1534/genetics.115.183947); [Morris et al. (2026)](https://doi.org/10.1038/s41586-026-10229-9) |
| RNA-seq | https://data.jgi.doe.gov/, JGI Project IDs - 1255697, 1260374, 1260376, 1260378, 1260380, 1260382, 1260384, 1260386 |
| Reference genomes | [Phytozome](https://phytozome-next.jgi.doe.gov/): *S. viridis* v4.1, *S. bicolor* v5.1 |

## Citation

See [`citation.cff`](citation.cff), or use GitHub's **Cite this repository** button.

## License

See [`LICENSE`](LICENSE).
