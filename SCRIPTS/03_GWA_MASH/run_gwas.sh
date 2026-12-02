#!/bin/bash
## BEGIN PBS SETTINGS: Note PBS lines MUST start with #
#PBS -N tm021_pcvr
#PBS -V -j oe -o gwas.qlog
#PBS -P baxter
#PBS -q normal
#PBS -l nodes=1,instance_type=t3.xlarge,spot_price=auto
#PBS -l system_metrics=true
## END PBS SETTINGS
## BEGIN ACTUAL CODE


micromamba activate sorghum-env
Rscript 2.run_GWAS.R  -b "/shares/baxter/users/pbhandari/TM_SORGHUM/TM021/gwas/rawdata/TM021.bed" -f "/shares/baxter/users/pbhandari/TM_SORGHUM/TM021/gwas/rawdata/TM021.fam" -p "/scratch/myFolder/shares/baxter/users/pbhandari/TM_SORGHUM/TM021/CSV/TM021_T30_median_traits.csv" -c 300 -o "TM021_T30_nov"


## END ACTUAL CODE

