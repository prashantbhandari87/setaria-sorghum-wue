#!/bin/bash

awk '$1~/^#/ {print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf >header.vcf &

cp header.vcf chr01.vcf
cp header.vcf chr02.vcf
cp header.vcf chr03.vcf
cp header.vcf chr04.vcf
cp header.vcf chr05.vcf
cp header.vcf chr06.vcf
cp header.vcf chr07.vcf
cp header.vcf chr08.vcf
cp header.vcf chr09.vcf
cp header.vcf chr10.vcf


awk '$1~/^Chr01/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr01.vcf
awk '$1~/^Chr02/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr02.vcf
awk '$1~/^Chr03/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr03.vcf
awk '$1~/^Chr04/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr04.vcf
awk '$1~/^Chr05/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr05.vcf
awk '$1~/^Chr06/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr06.vcf
awk '$1~/^Chr07/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr07.vcf
awk '$1~/^Chr08/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr08.vcf
awk '$1~/^Chr09/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr09.vcf
awk '$1~/^Chr10/{print}' TM026_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf  >>chr10.vcf


# Function to get the number of available cores
get_num_cores() {
    echo $(nproc --all)
}

# Function to process each fileñ
process_file() {
    local input_file="$1"
    local output_prefix="$2"

    # Run PopLDdecay
    "/shares/baxter/users/pbhandari/PopLDdecay/bin/PopLDdecay" \
        -InVCF "${input_file}.vcf" \
        -MaxDist 1000 \
        -OutStat "${output_prefix}.${input_file}.stat.gz"

    # Run Plot_OnePop.pl
    perl /shares/baxter/users/pbhandari/PopLDdecay/bin/Plot_OnePop.pl \
        -inFile "${output_prefix}.${input_file}.stat.gz" \
        -output "${output_prefix}.${input_file}.ld"
}

# List of files
files=("chrChr01_tm026" "chrChr02_tm026" "chrChr03_tm026" "chrChr04_tm026" "chrChr05_tm026" "chrChr06_tm026" "chrChr07_tm026" "chrChr08_tm026" "chrChr09_tm026" "chrChr10_tm026")

# Number of parallel processes based on available cores minus one
parallel_processes=$(($(get_num_cores) - 1))

# Export the function so that parallel can recognize it
export -f process_file

# Execute commands in parallel
parallel --jobs "${parallel_processes}" --eta "process_file {} 'tm026'" ::: "${files[@]}"

ls `pwd`/tm026*.stat.gz > chr.list
perl /shares/baxter/users/pbhandari/PopLDdecay/bin/Plot_OnePop.pl -inList chr.list -output allchr_plot_tm026.jan17
perl /shares/baxter/users/pbhandari/PopLDdecay/bin/Plot_MultiPop.pl -inList chr.list -output allchr_plot_tm028.multi


