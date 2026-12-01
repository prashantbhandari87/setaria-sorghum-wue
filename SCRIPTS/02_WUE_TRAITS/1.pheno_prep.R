#!/usr/bin/env Rscript

library(optparse)

option_list = list(
  make_option(c("-p", "--pcvfile"), type="character", help="Path to pcv file"),
  make_option(c("-w", "--waterdata"), type="character", help="Path to water data file"),
  make_option(c("-c", "--projectcode"), type="character", help="Project code")
)

opt <- parse_args(OptionParser(option_list=option_list))

pcvfile <- opt$pcvfile
waterdata <- opt$waterdata
projectcode <- opt$projectcode

scratch <- Sys.getenv("scratch")
outmain <-  Sys.getenv("outmain")

library(tidyverse)
library(arrow)
library(bigsnpr)
library(data.table)
library(pcvr)
library(modelr)

# Set the path to the folder containing your R script files
folder_path <- "/shares/baxter/users/pbhandari/CUSTOM_FUNCTIONS"

# Source all files in the folder
lapply(list.files(folder_path, pattern = "\\.R$", full.names = TRUE), source)

# List all functions in the global environment
all_functions <- ls()
print(all_functions)


#createProjectFolders(getwd())

#here::here()  #make sure here is consistent with relative path
#clean plant CV data 

dat1 <- clean_pcv(pcvfile,
                  projectCode)

dat1.100 <- dat1 %>% filter(treatment=="100" & DAP>=0)
dat1.30 <- dat1 %>% filter(treatment=="30" & DAP>=0)

dat1.100_subset <- dat1.100 %>%
  select(plantbarcode,DAP,area.pixels)

#clustering based on shape of area.
dat1.100_pivoted <- pivot_wider(dat1.100_subset, names_from = DAP, 
                                values_from = area.pixels,
                                values_fn = list(area.pixels = mean))

dat1.100_pivoted <- na.omit(dat1.100_pivoted)
dat1.100_pivoted_geno <- dat1.100_pivoted %>% select(plantbarcode)
dat1.100_pivoted <- dat1.100_pivoted %>% select(-plantbarcode)

ndtw <- function(x, y, ...) {
  dtw(x, y, ...,
      step.pattern = asymmetric,
      distance.only = TRUE)$normalizedDistance
}

proxy::pr_DB$set_entry(FUN = ndtw, names = c("nDTW"),
                       loop = TRUE, type = "metric", distance = TRUE,
                       description = "Normalized, asymmetric DTW")
library(dtwclust)
library(furrr)

hc_sbd.100 <- tsclust(dat1.100_pivoted, type = "h", k = 10L,
                      preproc = zscore, seed = 899,
                      distance = "ndtw", centroid = shape_extraction,
                      control = hierarchical_control(method = "average"))

#save hc_sbd.100 as rds
saveRDS(hc_sbd.100,file = paste0(projectcode,"hc_sbd.100.rds"),compress = TRUE)
pdf(paste0(projectcode,"hc_sbd.100.pdf"))
plot(hc_sbd.100, type = "sc")
dev.off()


clusters.100 <- performCluster(hc_sbd.100, dat1.100_pivoted_geno, dat1.100, k = 10)


filtered_clusters <- clusters.100[sapply(clusters.100, function(cluster) nrow(cluster) > 50)]

dat1.100_mod <- do.call(rbind, filtered_clusters)


dat1.30_subset <- dat1.30 %>%
  select(plantbarcode,DAP,area.pixels)

#clustering based on shape of area.
dat1.30_pivoted <- pivot_wider(dat1.30_subset, names_from = DAP, 
                               values_from = area.pixels,
                               values_fn = list(area.pixels = mean))

dat1.30_pivoted <- na.omit(dat1.30_pivoted)
dat1.30_pivoted_geno <- dat1.30_pivoted %>% select(plantbarcode)
dat1.30_pivoted <- dat1.30_pivoted %>% select(-plantbarcode)



hc_sbd.30 <- tsclust(dat1.30_pivoted, type = "h", k = 10L,
                     preproc = zscore, seed = 899,
                     distance = "ndtw", centroid = shape_extraction,
                     control = hierarchical_control(method = "average"))

#save hc_sbd.30 as rds
saveRDS(hc_sbd.30,file = paste0(projectcode,"hc_sbd.30.rds"),compress = TRUE)
pdf(paste0(projectcode,"hc_sbd.30.pdf"))
plot(hc_sbd.30, type = "sc")
dev.off()


clusters.30 <- performCluster(hc_sbd.30, dat1.30_pivoted_geno, dat1.30, k = 10)

dat1.30_mod <- clusters.30[[3]]

dat1_mod <- rbind(dat1.100_mod,dat1.30_mod)

dat2 <- clean_water(waterdata,
                    projectcode)

#clean, merge plantcv with water data. 
dat3 <- merge_pcv_water(dat1_mod,
                        dat2,projectcode)
#melt the data 
dat4 <- processTraits(projectcode,dat3)

