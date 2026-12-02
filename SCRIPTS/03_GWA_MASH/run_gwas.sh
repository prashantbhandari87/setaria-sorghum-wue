#!/bin/bash

micromamba activate sorghum-env

DATASETS=(
  "TM021_T100   /path/to/TM021.bed   /path/to/TM021.fam   /path/to/TM021_T100_median_traits.csv"
  "TM021_T30    /path/to/TM021.bed   /path/to/TM021.fam   /path/to/TM021_T30_median_traits.csv"
  "TM022_T100   /path/to/TM022.bed   /path/to/TM022.fam   /path/to/TM022_T100_median_traits.csv"
  "TM022_T30    /path/to/TM022.bed   /path/to/TM022.fam   /path/to/TM022_T30_median_traits.csv"
)

for dataset in "${DATASETS[@]}"; do
  read -r code bed fam pheno <<< "$dataset"
  if [ "$1" = "dryrun" ]; then
    echo Rscript 2.run_GWAS.R -b "$bed" -f "$fam" -p "$pheno" -s 7 -c 300 -o "$code"
  else
    Rscript 2.run_GWAS.R -b "$bed" -f "$fam" -p "$pheno" -s 7 -c 300 -o "$code" > "${code}_output.txt" 2> "${code}_errors.txt"
  fi
done
