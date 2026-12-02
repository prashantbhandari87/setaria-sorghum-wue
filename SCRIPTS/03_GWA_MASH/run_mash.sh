#!/bin/bash

micromamba activate sorghum-env

TRAITS=(
  "mash_height      /path/to/gwas_outputs   height.*_gwas.arrow$"
  "mash_biomass     /path/to/gwas_outputs   biomass.*_gwas.arrow$"
  "mash_water_used  /path/to/gwas_outputs   water.*_gwas.arrow$"
  "mash_wue_resid   /path/to/gwas_outputs   WUE.*_gwas.arrow$"
)

for trait in "${TRAITS[@]}"; do
  read -r outname dir pattern <<< "$trait"
  if [ "$1" = "dryrun" ]; then
    echo Rscript 3.run_MASH2.R -d "$dir" -f "$pattern" -o "$outname" -c 10 -r /path/to/snps_random.csv
  else
    Rscript 3.run_MASH2.R -d "$dir" -f "$pattern" -o "$outname" -c 10 -r /path/to/snps_random.csv > "${outname}_output.txt" 2> "${outname}_errors.txt"
  fi
done

