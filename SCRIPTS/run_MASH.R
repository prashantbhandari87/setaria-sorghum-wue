set.seed(1)
library(mashr)
library(arrow)
library(tidyverse)



data.temp = mash_set_data(Bhat=bhat_random,
                          Shat=shat_random)

Vhat = estimate_null_correlation_simple(data.temp)
rm(data.temp)


data.random = mash_set_data(Bhat = bhat_random,Shat=shat_random,V=Vhat
                            )

data.strong = mash_set_data(Bhat=bhat_strong,Shat = shat_strong, V=Vhat)

U.pca = cov_pca(data.strong,5)
U.ed = cov_ed(data.strong, U.pca)


U.c = cov_canonical(data.random)
m = mash(data.random, Ulist = c(U.ed,U.c), outputlevel = 1)
m2 = mash(data.strong, g=get_fitted_g(m), fixg=TRUE)

lfsr <- cbind(paste0(strong_subset$CHR, ":",strong_subset$POS),
      get_lfsr(m2))

pm <-  cbind(paste0(strong_subset$CHR, ":",strong_subset$POS),
             get_pm(m2))

sig_res <-  cbind(paste0(strong_subset$CHR, ":",strong_subset$POS),
                  get_significant_results(m2))

print(get_pairwise_sharing(m2)) 

outname <- outname

write.csv(lfsr,paste0(outname,"_","lsfr.csv"), row.names = FALSE )
write.csv(pm,paste0(outname,"_","pm.csv"), row.names = FALSE )
write.csv(sig_res,paste0(outname,"_","sig_res.csv"), row.names = FALSE )




