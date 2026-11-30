#!/usr/bin/env Rscript

scratch <- Sys.getenv("scratch")
outmain <-  Sys.getenv("outmain")

library(arrow)
library(tidyverse)
library(data.table)
library(mashr)
library(parallel)
library(doParallel)
library(memoise)
library(furrr)
library(optparse)

option_list = list(
  make_option(c("-d", "--csv_dir"), type="character", default=".", 
              help="Path to directory containing CSV files"),
  make_option(c("-f", "--filepattern"), type="character", default=NULL, 
              help="Pattern to match CSV files"),
  make_option(c("-o", "--outname"), type="character", default="outname", 
              help="Prefix for output file names"),
  make_option(c("-c", "--chromosomes"), type="integer", default=10, 
              help="starts with 1:specified chr argument"),
  make_option(c("-r", "--randomsnps"), type="character", default="snps_random.csv", 
              help="Path to the file containing random SNPs")
)

opt <- parse_args(OptionParser(option_list=option_list))

csv_dir <- opt$csv_dir
pattern <- opt$filepattern
chromosomes <- opt$chromosomes
randomsnps <- opt$randomsnps
outname <- opt$outname




mash_1by1_parallel <- function(data, alpha = 0, ...) {
  Bhat <- data$Bhat
  Shat <- data$Shat
  post_mean = post_sd = lfsr = matrix(nrow = nrow(Bhat), ncol= ncol(Bhat))
  loglik = 0
  
  if (nrow(Bhat) != nrow(Shat)) {
    stop("Error: The number of rows in Bhat and Shat must be the same.")
  }
  
  cl <- makeCluster(detectCores()-1,outfile="")
  
  ash_results <- parLapply(cl, 1:ncol(Bhat), function(i) {
    ashres <- ashr::ash(Bhat[, i], Shat[, i], mixcompdist = "normal", alpha = alpha, ...)
    list(post_mean = ashr::get_pm(ashres),
         post_sd = ashr::get_psd(ashres),
         lfsr = ashr::get_lfsr(ashres),
         loglik = ashr::get_loglik(ashres))
  })
  
  stopCluster(cl)
  
  post_mean <- do.call(cbind, lapply(ash_results, function(res) res$post_mean))
  post_sd <- do.call(cbind, lapply(ash_results, function(res) res$post_sd))
  lfsr <- do.call(cbind, lapply(ash_results, function(res) res$lfsr))
  loglik <- sum(sapply(ash_results, function(res) res$loglik))
  
  colnames(post_mean) <- colnames(post_sd) <- colnames(lfsr) <- colnames(Bhat)
  rownames(post_mean) <- rownames(post_sd) <- rownames(lfsr) <- rownames(Bhat)
  
  posterior_matrices <- list(
    PosteriorMean = post_mean,
    PosteriorSD = post_sd,
    lfsr = lfsr
  )
  
  output_list <- list(result = posterior_matrices, loglik = loglik)
  
  class(output_list) <- "mash_1by1"
  
  return(output_list)
}

run_preMASH_sigsnps <- function(csv_dir, pattern, outname) {
  arrow_files <- list.files(csv_dir, pattern = pattern, full.names = TRUE)
  
  data_list <- list()
  for (file in arrow_files) {
    dataset <- arrow::open_dataset(file)
    data_list <- c(data_list, list(dataset))
  }
  
  print("Pattern:"); print(pattern)
  print("Reading:"); print(arrow_files)
  
  
  random_list <- list()
  
  manipulate_data <- function(data) {
    dat <- data %>%
      as.data.frame() %>%
      mutate(snp = id) %>%
      select(-c(id,trait,score)) %>%
      arrange(POS,CHR,estim,std.err,pvalue,snp) %>%
      filter(-pvalue>4)%>%
      collect()
    
    return(dat)
  }
  
  num_cores <- parallel::detectCores()-1  
  random_list <- mclapply(data_list, manipulate_data, mc.cores = num_cores)

  random_df <- do.call(rbind, random_list)
  
  return(random_df)
}

run_preMASH_filtered <- function(csv_dir, pattern, outname) {
  arrow_files <- list.files(csv_dir, pattern = pattern, full.names = TRUE)
  
  data_list <- list()
  for (file in arrow_files) {
    dataset <- arrow::open_dataset(file)
    dataset <- dataset %>% mutate(id=paste0(CHR,":",POS))
    dataset <- dataset %>% filter(id %in%hsp$x | id %in%randomsnps$x)
    data_list <- c(data_list, list(dataset))
  }
  
  print("Pattern:"); print(pattern)
  print("Reading:"); print(arrow_files)
  
  
  
  random_list <- list()
  
  manipulate_data <- function(data) {
    dat <- data %>%
      as.data.frame() %>%
      mutate(snp = id) %>%
      select(-c(id,trait,pvalue)) %>%
      arrange(POS,CHR,estim,std.err,score,snp) %>%
      collect()
    
    return(dat)
  }
  
  num_cores <- parallel::detectCores()-1  
  random_list <- mclapply(data_list, manipulate_data, mc.cores = num_cores)
  random_subset <- random_list  %>% as.data.frame() %>% arrange(snp)
  
  rm(random_list)
  
  create_subset <- function(random_subset, start_index, end_index, days) {
    subset <- random_subset[, start_index:end_index]
    colnames(subset)[6] <- "snp" 
    return(subset)
  }
  
  for (i in 1:length(arrow_files)) {
    start_index <- 6 * (i - 1) + 1
    end_index <- 6 * i
    subset <- create_subset(random_subset, start_index, end_index, days)
    assign(paste0("random_subset.", i), subset)
  }
  
  
  df_list <- list()
  
  for (object in objects(pattern = "random_subset\\..")) {
    df <- get(object)
    df_list[[object]] <- df
  }
  
  merged_data_random <- purrr::reduce(df_list, left_join, by = "snp")
  merged_data_random <- na.omit(merged_data_random)
  
 
  
  rm(df_list,df)
  rm(list = objects(pattern = "random_subset\\.."))                               
  rm(random_subset)  
  rm(subset)
  
  return(merged_data_random)
}



input <- run_preMASH_sigsnps(csv_dir, pattern,outname)

test1 <- input %>%
  count(snp) %>%
  arrange(desc(n)) %>%
  filter(n>1)

input <- input %>% filter(snp %in% test1$snp)

hsp <- input
hsp$x <- paste0(hsp$CHR,":",hsp$POS)

randomsnps <- read.csv(randomsnps, header = TRUE)

input <- run_preMASH_filtered(csv_dir, pattern,outname)




set.seed(1)
process_chromosome <- function(chr) {
  tryCatch(
    {
      current_input <- input %>% filter(CHR == chr)
      
      if (nrow(current_input) == 0) {
        print(paste0("No results for chromosome ", chr, ". Skipping..."))
        return(NULL)
      }
      
      shat_random <- current_input %>% select(contains("std.err")) %>% as.matrix()
      standardization.factor <- 1 # 
      print(paste0("Standardization factor used was:", standardization.factor))
      shat_random <- shat_random / standardization.factor
      row.names(shat_random) <- current_input$snp
      bhat_random <- current_input %>% select(contains("estim")) %>% as.matrix()
      bhat_random <- bhat_random / standardization.factor
      row.names(bhat_random) <- current_input$snp
      bhat_random <- bhat_random / standardization.factor
      row.names(bhat_random) <- current_input$snp
      print(paste0("Starting to run MASH for chromosome ", chr, "..."))
      start.time <- Sys.time()
      data <- mash_set_data(bhat_random, shat_random)
      m.1by1 = mash_1by1_parallel(data)
      strong.subset = get_significant_results(m.1by1, 0.05)
      saveRDS(strong.subset, paste0(outname, chr, ".rds"), compress = TRUE)
      random.subset = sample(1:nrow(bhat_random), dim(bhat_random)[1])
      end.time <- Sys.time()
      time.taken <- end.time - start.time
      print(paste0("Time taken for generating strong signals for chromosome ", chr, ": ", time.taken))
      U.pca = cov_pca(data, 5, subset = strong.subset)
      U.ed = cov_ed(data, U.pca, subset = strong.subset)
      data.temp = mash_set_data(bhat_random[random.subset,], shat_random[random.subset,])
      Vhat = estimate_null_correlation_simple(data.temp)
      data.random = mash_set_data(bhat_random[random.subset,], shat_random[random.subset,], V = Vhat)
      data.strong = mash_set_data(bhat_random[strong.subset,], shat_random[strong.subset,], V = Vhat)
      U.c = cov_canonical(data.random)
      meme <- memoise(mash)
      m = meme(data.random, Ulist = c(U.ed, U.c), outputlevel = 1, algorithm.version = "Rcpp")
      saveRDS(m, paste0(outname, chr, "m.rds"), compress = TRUE)
      m2 = meme(data.strong, g = get_fitted_g(m), fixg = TRUE, algorithm.version = "Rcpp")
      saveRDS(m2, paste0(outname, chr, "m2.rds"), compress = TRUE)
    },
    error = function(e) {
      print(paste0("Error processing chromosome ", chr, ": ", conditionMessage(e)))
    }
  )
}


options(future.globals.maxSize = 1000 * 1024^2)

future_map(chromosomes, process_chromosome)




