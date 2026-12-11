# 05_FDR: permutation-based FDR for syntenic SNPs

`permutation_fdr.R` estimates how many syntenic SNPs would be expected by chance for each trai.


For each trait, the script draws random genomic positions in Sorghum and Setaria, matching the number of significant SNPs in each species. Each random position goes through the same workflow as the real SNPs. 
This is repeated 1,000 times per trait, giving a null distribution of syntenic SNP counts. 

For each trait, **FDR:** is calcualted as mean number of syntenic SNPs across permutations divided by the observed number


