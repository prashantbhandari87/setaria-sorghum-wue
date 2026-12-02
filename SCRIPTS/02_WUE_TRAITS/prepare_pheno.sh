#!/bin/bash
## BEGIN PBS SETTINGS: Note PBS lines MUST start with #
#PBS -N tm021_pcvr
#PBS -V -j oe -o tm021_pcvr.qlog
#PBS -P baxter
#PBS -q normal
#PBS -l nodes=1,instance_type=t3.xlarge,spot_price=auto
#PBS -l system_metrics=true
## END PBS SETTINGS
## BEGIN ACTUAL CODE


micromamba activate sorghum-env
Rscript prepare_pheno.R > output.txt 2> errors.txt

## END ACTUAL CODE

