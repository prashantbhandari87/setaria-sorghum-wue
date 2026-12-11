# 06_eQTL_MAPPING: cis-eQTL mapping

Maps expression QTL for genes in scQTL, using gene expression as the phenotype, to help prioritize candidate genes.

## Expression phenotypes

`1.prep_expression.R` turns RNA-seq TPM values into phenotype files for mapping. For each species and treatment, expression is quantile-normalized across samples, and the median value per genotype is used as the phenotype for each gene.


Each gene's expression is mapped with the same GWA script used for the plant traits ([`03_GWA_MASH`](../03_GWA_MASH)). A gene is considered to have a cis-eQTL when a significant SNP lies near the gene (150kb and 500kb from the gene in Sorghum and Setaria, respectively).

