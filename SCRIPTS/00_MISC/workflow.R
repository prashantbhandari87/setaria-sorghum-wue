#!/usr/bin/env Rscript

library(here)
library(sorghumWUE)
library(tidyverse)
library(arrow)
library(bigsnpr)
library(data.table)


processTraits2 <- function(project_code, x) {
  
  
  # Check if the input is a data frame
  if (is.data.frame(x)) {
    x_df <- x
  } else if (is.character(x)) {
    # Check if the input is a CSV file
    if (tools::file_ext(x) == "csv") {
      x_df <- fread(x, data.table = FALSE, sep = ",", header = TRUE)
    } else {
      message("Error: Unsupported file format")
      return(NULL)
    }
  } else {
    message("Error: Invalid input")
    return(NULL)
  }
  
  # Remove day 12 from data frame x
  x_df <- x_df %>% filter(day != 12)
  
  # Remove plantbarcode column from data frame x
  x_df <- x_df %>% select(-c(plantbarcode))
  
  # Cast the data frame x using dcast function
  castedLT <- dcast(melt(x_df, id.vars = c("genotype", "treatment", "day", "replicate")),
                    ... ~ day + variable)
  
  # Filter castedLT for treatment 30 and treatment 100
  castedLT_30 <- castedLT %>% filter(treatment == 30)
  castedLT_100 <- castedLT %>% filter(treatment == 100)
  
  # Write the results to CSV files
  write.csv(castedLT, file = paste(project_code, "preblup_traits", sep = "_"), row.names = FALSE)
  write.csv(castedLT_30, file = paste(project_code, "T30_preblup_traits", sep = "_"), row.names = FALSE)
  write.csv(castedLT_100, file = paste(project_code, "T100_preblup_traits", sep = "_"), row.names = FALSE)
  
  # Calculate median values
  median.x <- x_df %>%
    group_by(genotype, day, treatment) %>%
    summarise(across(where(is.numeric), median))
  
  
  median.x <- median.x %>% select(-c(replicate))
  
  # Cast the median.x data frame
  median.x.LT <- dcast(melt(median.x, id.vars = c("genotype", "treatment", "day")),
                       ... ~ day + variable)
  
  # Filter median.x.LT for treatment 30 and treatment 100
  median.x.LT.30 <- median.x.LT %>% filter(treatment == 30)
  median.x.LT.100 <- median.x.LT %>% filter(treatment == 100)
  
  # Write the results to CSV files
  write.csv(median.x.LT, file = paste(project_code, "median_traits.csv", sep = "_"), row.names = FALSE)
  write.csv(median.x.LT.30, file = paste(project_code, "T30_median_traits.csv", sep = "_"), row.names = FALSE)
  write.csv(median.x.LT.100, file = paste(project_code, "T100_median_traits.csv", sep = "_"), row.names = FALSE)
  print("Files written out!")
}


runGWASAnalysisEfficient4 <- function (bedfile, famFile, phenoFile, phenoCols, projectCode) {





  G <- obj.bigSNP$genotypes
  CHR <- obj.bigSNP$map$chromosome
  POS <- obj.bigSNP$map$physical.pos
  ind.excl <- snp_indLRLDR(infos.chr = CHR, infos.pos = POS)
  ind.keep <- snp_clumping(G, infos.chr = CHR, exclude = ind.excl,
                           ncores = nb_cores())
  obj.svd <- big_randomSVD(G, fun.scaling = snp_scaleBinom(),
                           ind.col = ind.keep, ncores = nb_cores())
  PC <- predict(obj.svd)
  covar <- PC[, 1:10]
  pheno <- read.csv(phenoFile, header = TRUE)
  colnames(pheno)[1] <- "genotype"
  pheno <- pheno %>% select_if(~n_distinct(.) >= 5)
  read_tab_or_space_sep <- function(file_path) {
    con <- file(file_path, "r")
    first_line <- readLines(con, n = 1)
    close(con)
    if (grepl("\t", first_line)) {
      data <- read.table(file_path, sep = "\t", header = FALSE,
                         fill = TRUE)
    }
    else if (grepl(" ", first_line)) {
      data <- read.table(file_path, sep = " ", header = FALSE,
                         fill = TRUE)
    }
    else {
      stop("File is not separated by either tabs or spaces.")
    }
    return(data)
  }
  fam <- read_tab_or_space_sep(famFile)
  colnames(fam)[2] <- "genotype"
  fam <- fam %>% select(genotype)
  pheno <- left_join(fam, pheno, by = "genotype")
  ord <- match(obj.bigSNP$fam$sample.ID, pheno$genotype)
  pheno2 <- pheno[ord, ]
  obj.bigSNP$fam <- cbind(obj.bigSNP$fam, pheno[-c(1, 2)])
  for (col in phenoCols) {
    y <- obj.bigSNP$fam[[col]]
    ind.gwas <- which(!is.na(y) & complete.cases(covar))
    pcs_to_include = c(1, 2, 3, 4)
    for (j in 5:10) {
      if (cor.test(y, covar[, j])[3] < 0.05) {
        pcs_to_include = c(pcs_to_include, j)
      }
    }

    print(paste0(length(pcs_to_include),"PCS added for column number",col, sep=" "))

    #covar <- PC[, pcs_to_include]
    gwas <- big_univLinReg(G, scale(y[ind.gwas]), ind.train = ind.gwas,
                           covar.train = PC[, pcs_to_include][ind.gwas, ],
                           ncores = nb_cores())
    obj.gwas.gc <- snp_gc(gwas)
    res_file <- paste0(projectCode, colnames(pheno2)[col],
                       "_gwas.csv")
    rds_file <- paste0(projectCode, colnames(pheno2)[col],
                       "_gwas.arrow")

    out <- as.data.frame(cbind(CHR, POS, obj.gwas.gc))
    out$id <- paste0(CHR,":",POS)
    out$trait <- colnames(pheno2)[col]
    order1 <- order(CHR, POS)
    out$pvalue <- stats::predict(obj.gwas.gc)[order1]
    out1 <- arrow_table(out)
    write_dataset(out1, rds_file, partitioning = c("CHR"))


  }


  print("Files written out!")
}



#createProjectFolders(getwd())

#here::here()  #make sure here is consistent with relative path
#clean plant CV data 
#dat1 <- processData(here("pcvr/rawdata/TM021_F_112816.csv"),
#                    "TM021")
#smooth the data at a genotype level
#dat2 <- runPredictionAnalysis(dat1)
#clean, merge plantcv with water data. 
#dat3 <- analyzeWaterDataFixed(here("pcvr/rawdata/TM021_F_112816.water.data.csv"),
#                         dat2,"TM021")
#melt the data 
#dat4 <- processTraits("TM021",dat3)

#code for converting vcf to bed for gwas. 
#run this plink part separately before running GWAS. 
#i.e. must have bed files ready prior to GWAS

 plink <- download_plink()
 system(glue::glue(
   "{plink} --vcf TM027_028_rmdup_name_Ionomic_maf.05_Chrall.snp.imputed.vcf",
   " --make-bed --out TM027_28"
 ))
 
#gwas for all traits for wet treatment
#[7:200 are phenoCols number]
library(bigsnpr)
#bedfile =here("gwas/rawdata/TM021.bed")

#snp_readBed(bedfile, backingfile =  sub_bed(bedfile))


#runGWASAnalysisEfficient4(here("gwas/rawdata/TM021.bed"),
#                        "gwas/rawdata/TM021.fam",
#                         "TM021_T100_median_traits.csv",
#                         7:270,
#                         "TM021_T100")


#for dry treatment
#runGWASAnalysisEfficient4(here("gwas/rawdata/TM021.bed"),
#                         "gwas/rawdata/TM021.fam",
#                         "TM021_T30_median_traits.csv",
#                         7:270,
#                         "TM021_T30")



#cum
#runGWASAnalysisEfficient4(here("gwas/rawdata/TM021.bed"),
#                         "gwas/rawdata/TM021.fam",
#                         "TM021_cum.water.daily.csv",
#                         7:20,
#                         "TM021_T100")

library(bigsnpr)
bedfile =here("gwas/rawdata/TM026.bed")

snp_readBed(bedfile, backingfile =  sub_bed(bedfile))


runGWASAnalysisEfficient4(here("gwas/rawdata/TM026.bed"),
                        "gwas/rawdata/TM026.fam",
                         "IB009_T100_median_traits.csv",
                         7:270,
                         "IB009_T100")


bedfile <- "/shares/baxter/users/pbhandari/TM_SORGHUM/TM026/gwas/rawdata/TM026.bed"
  famFile <-"/shares/baxter/users/pbhandari/TM_SORGHUM/TM026/gwas/rawdata/TM026.fam" 
  phenoFile <-"IB009_T100_median_traits.csv"
  phenoCols <- 7:270
  projectCode <-  "IB009_T100"
  
runGWASAnalysisEfficient4(bedfile,famFile,phenoFile,phenoCols,projectCode)
