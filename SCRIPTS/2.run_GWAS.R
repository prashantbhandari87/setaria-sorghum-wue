#!/usr/bin/env Rscript

library(optparse)
library(tidyverse)
library(arrow)
library(bigsnpr)
library(data.table)
library(pcvr)
library(modelr)
library(tictoc)


# Parse command-line arguments
option_list = list(
  make_option(c("-b", "--bedfile"), type="character", help="Path to BED file"),
  make_option(c("-f", "--famfile"), type="character", help="Path to FAM file"),
  make_option(c("-p", "--phenofile"), type="character", help="Path to phenotype file"),
  make_option(c("-s", "--startcols"), type="integer", help="Column numbers of starting pheno col in phenotype file"),
  make_option(c("-c", "--phenocols"), type="integer", help="Column numbers of phenotypes in phenotype file"),
  make_option(c("-o", "--projectcode"), type="character", help="Project code")
)




opt <- parse_args(OptionParser(option_list=option_list))

bedfile <- opt$bedfile
famfile <- opt$famfile
projectcode <- opt$projectcode
phenofile <- opt$phenofile
startcols <- opt$startcols
phenocols <- opt$phenocols


scratch <- Sys.getenv("scratch")
outmain <-  Sys.getenv("outmain")


runGWASAnalysisEfficient4 <- function (bedfile, famFile, phenoFile, phenoCols, projectCode) {
  
  tryCatch({
    obj.bigSNP <- snp_attach(list.files(str_remove(bedfile, "TM\\w+\\.bed"),
                                        pattern = "\\.rds$",
                                        full.names = TRUE))
    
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
    fam <- read_tab_or_space_sep(famFile)
    colnames(fam)[2] <- "genotype"
    fam <- fam %>% select(genotype)
    pheno <- left_join(fam, pheno, by = "genotype")
    ord <- match(obj.bigSNP$fam$sample.ID, pheno$genotype)
    pheno2 <- pheno[ord, ]
    obj.bigSNP$fam <- cbind(obj.bigSNP$fam, pheno2[-c(1)])
    
    for (col in phenoCols) {
      tryCatch({
        y <- obj.bigSNP$fam[[col]]
        ind.gwas <- which(!is.na(y) & complete.cases(covar))
        pcs_to_include = c(1, 2, 3, 4)
        for (j in 5:10) {
          if (cor.test(y, covar[, j])[3] < 0.05) {
            pcs_to_include = c(pcs_to_include, j)
          }
        }
        
        print(paste0(length(pcs_to_include),"PCS added for column number",col, sep=" "))
        
        tic()
        gwas <- big_univLinReg(G, scale(y[ind.gwas]), ind.train = ind.gwas,
                               covar.train = PC[, pcs_to_include][ind.gwas, ],
                               ncores = nb_cores())
        toc()
        
        obj.gwas.gc <- snp_gc(gwas)
        res_file <- paste0(projectCode, colnames(obj.bigSNP$fam)[col],
                           "_gwas.csv")
        rds_file <- paste0(projectCode, colnames(obj.bigSNP$fam)[col],
                           "_gwas.arrow")
        
        out <- as.data.frame(cbind(CHR, POS, obj.gwas.gc))
        out$id <- paste0(CHR,":",POS)
        out$trait <- colnames(obj.bigSNP$fam)[col]
        order1 <- order(CHR, POS)
        out$pvalue <- stats::predict(obj.gwas.gc)[order1]
        out1 <- arrow_table(out)
        write_dataset(out1, rds_file)
        
      }, error = function(e) {
        message(paste("Error occurred for phenotype column", col, ": ", e$message))
        # Continue execution or handle the error as needed
      })
    }

    print("Files written out!")
    
  }, error = function(e) {
    stop("An error occurred: ", e$message)
  })
}




runGWASAnalysisEfficient4(bedfile,
                          famfile,
                          phenofile,
                          startcols:phenocols,
                          projectCode =projectcode)

