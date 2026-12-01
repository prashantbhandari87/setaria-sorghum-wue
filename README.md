# Tag-teaming to map a tough trait: Multiple syntenically conserved QTL underlie water use efficiency in *Setaria* and *Sorghum*

This file contains the code for the [paper](<insert-link/>)

doi: 

## Phenotyping

In this study, we phenotyped 11,400 *Setaria* and *Sorghum* plants under well-watered and water-limited conditions in a controlled environment and generated >300,000 images and >200,000 weight/watering measurements:
1. [*Setaria* plant images](<insert-link/>)

2. [*Sorghum* plant images](<insert-link/>)


We then used [plantcv](https://github.com/danforthcenter/plantcv) to generate traits like biomass accumulation, height, and many more. 

1. [*Setaria* plantcv traits](<insert-link/>) generated from [this script]()

2. [*Sorghum* plantcv traits](<insert-link/>) generated from [this script]()


We then added automated watering-and weighing data from Danforth's Bellwether 
Phenotyping facility to estimate plant water use efficiency at population scale.

## Temporal genome-wide association mapping

To dissect the genetic basis of water use efficiency traits, we linked these phenotypes to genotype data obtained from previously published mapping panels. Specifically, [Setaria diversity panel](10.1038/s41587-020-0681-2) for Setaria and [Sorghum Bioenergy Association panel](https://doi.org/10.1534/genetics.115.183947) for Sorghum. 
Despite combining this unprecedented scale of data and running 712 temporal genome-wide association study, we identified limited set of polymorphisms that were significant after bonferroni correction. See [Supplementary tables ](<link/>), generated from [a gwas script](https://github.com/prashantbhandari87/wue-plant/blob/main/SCRIPTS/2.run_GWAS.R) run in an aws cluster.

## MASH, Bayesian-meta analysis
To aggregate effects across conditions, we used [MASH](https://pmc.ncbi.nlm.nih.gov/articles/PMC6309609/#:~:text=10.1038/s41588%2D018%2D0268%2D8), a bayesian meta-analysis method, as explained in [Stephens 2023](https://stephenslab.github.io/mashr/articles/eQTL_outline.html), using this [script](https://github.com/prashantbhandari87/wue-plant/blob/main/SCRIPTS/3.run_MASH2.R).




