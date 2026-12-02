#!/bin/bash


micromamba activate sorghum-env

DATASETS=(
  "TM021   /path/to/TM021_pcv_file   /path/to/TM021_water_file"
  "TM022   /path/to/TM022_pcv_file   /path/to/TM022_water_file"
  "TM026   /path/to/TM026_pcv_file   /path/to/TM026_water_file"
  "IB009   /path/to/IB009_pcv_file   /path/to/IB009_water_file"
  "TM027   /path/to/TM027_pcv_file   /path/to/TM027_water_file"
  "TM028   /path/to/TM028_pcv_file   /path/to/TM028_water_file"
)

echo '1+2'
for dataset in "${DATASETS[@]}"; do
  read -r code pcv water <<< "$dataset"
  Rscript 1.pheno_prep.R -p "$pcv" -w "$water" -c "$code" > "${code}_output.txt" 2> "${code}_errors.txt"
done

echo '1+2'

## END ACTUAL CODE

