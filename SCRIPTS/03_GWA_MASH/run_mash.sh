#!/bin/bash
## BEGIN PBS SETTINGS: Note PBS lines MUST start with #
#PBS -N mash
#PBS -V -j oe -o mash.qlog
#PBS -P baxter
#PBS -q normal
#PBS -l nodes=1,instance_type=t3.xlarge,spot_price=auto
#PBS -l system_metrics=true
## END PBS SETTINGS
## BEGIN ACTUAL CODE


micromamba activate sorghum-env
Rscript 3.run_MASH2.R --csv_dir "/shares/baxter/users/pbhandari/MASH_FILES" --filepattern "*.arrow$" --outname "mash_height" -c 10 -r "snps_random.csv"


## END ACTUAL CODE

