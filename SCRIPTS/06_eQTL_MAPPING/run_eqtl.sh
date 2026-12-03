#!/bin/bash

micromamba activate sorghum-env

DATASETS=(
  "sorghum_trt100     /path/to/sorghum.bed   /path/to/sorghum.fam   sorghum_trt100_qn_genotype_median.csv"
  "sorghum_trtWL      /path/to/sorghum.bed   /path/to/sorghum.fam   sorghum_trtWL_qn_genotype_median.csv"
  "setaria_trt100     /path/to/setaria.bed   /path/to/setaria.fam   setaria_trt100_qn_genotype_median.csv"
  "setaria_trtWL      /path/to/setaria.bed   /path/to/setaria.fam   setaria_trtWL_qn_genotype_median.csv"
)

for dataset in "${DATASETS[@]}"; do
  read -r code bed fam pheno <<< "$dataset"
  last=$(( $(head -1 "$pheno" | awk -F, '{print NF}') + 5 ))
  if [ "$1" = "dryrun" ]; then
    echo Rscript ../03_GWA_MASH/2.run_GWAS.R -b "$bed" -f "$fam" -p "$pheno" -s 7 -c "$last" -o "$code"
  else
    Rscript ../03_GWA_MASH/2.run_GWAS.R -b "$bed" -f "$fam" -p "$pheno" -s 7 -c "$last" -o "$code" > "${code}_output.txt" 2> "${code}_errors.txt"
  fi
done
