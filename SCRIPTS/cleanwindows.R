library(GENESPACE)
library(data.table)
library(Biostrings)
library(parallel)

st <- "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/"
sorghum.url <- file.path(
  st,
  "000/003/195/GCA_000003195.3_Sorghum_bicolor_NCBIv3/GCA_000003195.3_Sorghum_bicolor_NCBIv3_genomic.fna.gz")
setaria.url <- file.path(
  st,"005/286/985/GCA_005286985.1_Setaria_viridis_v2.0/GCA_005286985.1_Setaria_viridis_v2.0_genomic.fna.gz"
)
wd <- getwd()
sorghum.file <- file.path(wd, "sorghum.fa.gz")
sorghum.file <- file.path(wd, "Sbicolor_730_v5.0.fa.gz")
setaria.file <- file.path(wd, "setaria.fa.gz")

if(!dir.exists(wd))
  dir.create(wd)
options(timeout=1000)
download.file(url = sorghum.url, destfile = sorghum.file)
download.file(url = setaria.url, destfile = setaria.file)

# List of chromosome numbers
chromosome_numbers <- c(1, 2,3,4,5,6,7,8,9,10)

# Define a function to read and concatenate sequences for a given chromosome
read_and_concatenate <- function(chr_num, input_file) {
  tmp <- readDNAStringSet(input_file)[chr_num]
  names(tmp) <- paste0("chr", chr_num)
  return(tmp)
}

# Parallel processing using mclapply
num_cores <- detectCores() -1  


sorghum_combined <- mclapply(chromosome_numbers, read_and_concatenate, 
                             input_file = sorghum.file, mc.cores = num_cores)

setaria_combined <- mclapply(chromosome_numbers, read_and_concatenate, 
                             input_file = setaria.file, mc.cores = num_cores)



output_file <- "sorghum_combined_oct17.fa.gz"

for (i in 1:length(sorghum_combined)) {
  writeXStringSet(sorghum_combined[[i]], filepath = output_file, 
                  append = (i > 1), compress = TRUE)
}

output_file2 <- "setaria_combined_oct17.fa.gz"

for (i in 1:length(setaria_combined)) {
  writeXStringSet(setaria_combined[[i]], filepath = output_file2, 
                  append = (i > 1), compress = TRUE)
}

test <- clean_windows(
  wd = wd,
  nCores = num_cores,
  faFiles = c(output_file, output_file2))
