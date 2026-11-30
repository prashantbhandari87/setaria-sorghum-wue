#!/usr/bin/env Rscript
source("mash_viz_myversion.R")

library(mashr)
library(tidyverse)
library(collapse)
library(data.table)
library(tictoc)
library(future)
library(furrr)
library(purrr)


#' Process Biomart data for a given position
#'
#' This function processes a Biomart file, filtering genes based on a position
#' value, linkage disequilibrium (LD) range, and chromosome.
#'
#' @param file_path Path to the Biomart file (CSV format).
#' @param pos_value Numeric position value to filter genes around.
#' @param ld Numeric value for the LD range to include genes within.
#' @param chrstring value representing the chromosome to filter on.not really a string but kept string to be cognizant of "Chr_", "Chr", etc 
#'
#' @return A dataframe containing filtered Biomart data, or NULL if filtering
#'   results in empty data or an error occurs.
#'
#' @import data.table dplyr stringr glue rlang
#'
#' @export
#'
process_biomart_for_pos <- function(file_path, pos_value, ld, chrstring) {
  
  process_biomart <- function(file_path, filter_conditions) {
    tryCatch({
      # Read the data from the file
      data <- fread(file_path, data.table = FALSE, sep = ",")
      data <- data %>%
        mutate(`Chromosome Name` =
                 as.numeric(str_extract(`Chromosome Name`, "\\d+")))
      # Apply the filter conditions
      filtered_data <- data %>%
        filter(!!rlang::parse_expr(filter_conditions))
      
      # Check if the filtered data is empty
      if (is.null(filtered_data) || nrow(filtered_data) == 0) {
        warning("Filtered data is empty. Check your filter conditions.")
        return(NULL)
      }
      
      # Select relevant columns and arrange the data
      selected_data <- filtered_data %>%
        select(`Organism Name`, `Chromosome Name`, `Gene Name`,
               `Gene Start (bp)`, `Gene End (bp)`, Description) %>%
        arrange(`Organism Name`, `Chromosome Name`, `Gene Name`,
                `Gene Start (bp)`, `Gene End (bp)`, Description) 
      
      selected_data$queried_snp <- paste0(chrstring, ":", pos_value)
      return(selected_data)
    }, error = function(e) {
      cat("An error occurred:", conditionMessage(e), "\n")
      return(NULL)
    })
  }
  
  
  pos_value1 <- as.numeric(pos_value) - ld
  pos_value1 <- ifelse(pos_value1 <= 0, 1, pos_value1)
  
  pos_value2 <- as.numeric(pos_value) + ld
  filter_conditions <- glue::glue("`Gene Start (bp)` >= {pos_value1} & 
                                  `Gene End (bp)` <= {pos_value2} & 
                                  `Chromosome Name` == {chrstring}")
  return(process_biomart(file_path, filter_conditions))
}


#' Find overlaps between genespace and  datasets
#'
#' This function identifies overlaps between genespace data and 
#' datasets for sorghum and setaria, based on gene names.
#'
#' @param genespace_file Path to the genespace file (.txt format) i.e. one of the output of genespace
#' @param combBed_file Path to the combBed file (.txt format).i.e. one of the output of genespace
#' @param sorghum_data Dataframe containing sorghum data, with a column named
#'   "Gene Name". created by process_biomart_for_pos()
#' @param setaria_data Dataframe containing setaria data, with a column named
#'   "Gene Name". created by process_biomart_for_pos
#'
#' @return A list containing three dataframes:
#'   \itemize{
#'     \item overlap1: Dataframe with overlaps between genespace_sorghum and
#'       genespace_setaria.
#'     \item overlap_sorghum: Dataframe with overlapping genes from sorghum_data.
#'     \item overlap_setaria: Dataframe with overlapping genes from setaria_data.
#'   }
#'
#' @import data.table dplyr
#'
#' @export
#'

find_overlaps <- function(genespace_file, combBed_file, sorghum_data, setaria_data) {
  tryCatch({
    # Read data
    genespace <- fread(genespace_file, data.table = FALSE)
    combBed <- fread(combBed_file, data.table = FALSE) %>%
      select(id, genome, ofID) %>%
      rename(genename = id)
    
    # Join data
    sorghum_combined <- sorghum_data %>%
      rename(genename = `Gene Name`) %>%
      left_join(combBed, by = "genename")
    setaria_combined <- setaria_data %>%
      rename(genename = `Gene Name`) %>%
      left_join(combBed, by = "genename")
    
    # Filter genespace data
    genespace_sorghum <- genespace %>%
      filter(id2 %in% sorghum_combined$genename)
    genespace_setaria <- genespace %>%
      filter(id1 %in% setaria_combined$genename)
    
    # Find overlaps
    overlap1 <- genespace_sorghum %>%
      filter(id2 %in% genespace_setaria$id2)
    
    
    overlap_sorghum <- sorghum_combined %>%
      filter(genename %in% overlap1$id2)
    overlap_setaria <- setaria_combined %>%
      filter(genename %in% overlap1$id1)
    
    # Return results
    return(list(overlap1 = overlap1,
                overlap_sorghum = overlap_sorghum,
                overlap_setaria = overlap_setaria))
    
  }, error = function(e) {
    message("Error: ", e)
    return(NULL)
  })
}



findSyntenyBlock_clean_windows <- function(snp, chr, bp, source_file, target_chromosome) {
  if (is.data.frame(source_file)) {
    dat1 <- source_file
  } else if (is.character(source_file)) {
    
    dat1 <- fread(source_file, header = TRUE, sep = "\t", data.table = FALSE)
  }
  if (target_chromosome == "sorghum") {
    df <- dat1 %>% filter(chr1 == chr)
    matching.df <- rep(bp, nrow(df))
    id <- as.integer(which(dplyr::between(matching.df, df$start1, df$end1) == TRUE))
    
    if (length(id) > 0) {
      result <- snp
      out <- list()
      out$snp<- result
      out$synteny <- df[id, ]
      return(out)
      
    } else {
      cat(paste0(snp, " has no matches in sorghum.")) 
      return(NULL)  
    }
    
  } else if (target_chromosome == "setaria") {
    df <- dat1 %>% filter(chr2 == chr)
    matching.df <- rep(bp, nrow(df))
    id <- as.integer(which(dplyr::between(matching.df, df$start2, df$end2) == TRUE))
    
    if (length(id) > 0) {
      result <- snp
      out <- list()
      out$snp<- result
      out$synteny <- df[id, ]
      return(out)
      
    } else {
      message(paste0(snp, " has no matches in setaria.")) 
      return(NULL)  
    }
    
  } else {
    stop("Invalid target_chromosome. Use 'sorghum' or 'setaria'.")
  }
}

library(collapse)
#set_collapse(mask = "manip") # version >= 2.0.0 

process_biomart_for_pos2 <- function(file_path, pos_value, ld, chrstring) {
  
  process_biomart <- function(file_path, filter_conditions) {
    tryCatch({
      # Read the data from the file
      data <- fread(file_path, data.table = FALSE, sep = ",")
      data <- data %>%
        fmutate(`Chromosome Name` =
                  as.numeric(str_extract(`Chromosome Name`, "\\d+")))
      # Apply the filter conditions
      filtered_data <- data %>%
        filter(!!rlang::parse_expr(filter_conditions))
      
      # Check if the filtered data is empty
      if (is.null(filtered_data) || nrow(filtered_data) == 0) {
        warning("Filtered data is empty. Check your filter conditions.")
        return(NULL)
      }
      
      # Select relevant columns and arrange the data
      selected_data <- filtered_data %>%
        fselect(`Organism Name`, `Chromosome Name`, `Gene Name`,
                `Gene Start (bp)`, `Gene End (bp)`, Description) %>%
        fmutate(queried_snp = paste0(chrstring, ":", pos_value))
      
      return(selected_data)
    }, error = function(e) {
      cat("An error occurred:", conditionMessage(e), "\n")
      return(NULL)
    })
  }
  
  
  pos_value1 <- as.numeric(pos_value) - ld
  pos_value1 <- ifelse(pos_value1 <= 0, 1, pos_value1)
  
  pos_value2 <- as.numeric(pos_value) + ld
  filter_conditions <- glue::glue("`Gene Start (bp)` >= {pos_value1} & 
                                  `Gene End (bp)` <= {pos_value2} & 
                                  `Chromosome Name` == {chrstring}")
  return(process_biomart(file_path, filter_conditions))
}


process_chromosome_by_pos <- function(data) {
  if (!inherits(data, "data.frame") || is.null(data$Pos) || is.null(data$log10BayesFactor) || is.null(data$Chr)) {
    stop("Input data must be a data frame with 'Pos', 'log10BayesFactor', and 'Chr' columns.")
  }
  
  # Determine the range of positions for this chromosome
  min_pos <- min(data$Pos)
  max_pos <- max(data$Pos)
  
  # Initialize a new dataframe for keeping results
  results <- tibble()
  
  # Iterate over rows of data by every 100000 nucleotides
  for (start_pos in seq(min_pos, max_pos, by = 75000)) {
    end_pos <- start_pos + 75000 - 1 # Define end position
    subset <- data %>% 
      filter(Pos >= start_pos & Pos <= end_pos) # Subset the data by position
    
    if (nrow(subset) > 0) {
      # Find the highest log10BayesFactor within the range
      highest <- subset %>%
        filter(log10BayesFactor == max(log10BayesFactor)) %>%
        slice(1)
      
      # Save the result
      results <- bind_rows(results, highest)
    }
  }
  
  return(results) # Output result for this chromosome
}

process_chromosome_by_pos_set <- function(data) {
  if (!inherits(data, "data.frame") || is.null(data$Pos) || is.null(data$log10BayesFactor) || is.null(data$Chr)) {
    stop("Input data must be a data frame with 'Pos', 'log10BayesFactor', and 'Chr' columns.")
  }
  
  # Determine the range of positions for this chromosome
  min_pos <- min(data$Pos)
  max_pos <- max(data$Pos)
  
  # Initialize a new dataframe for keeping results
  results <- tibble()
  
  # Iterate over rows of data by every 100000 nucleotides
  for (start_pos in seq(min_pos, max_pos, by = 150000)) {
    end_pos <- start_pos + 150000 - 1 # Define end position
    subset <- data %>% 
      filter(Pos >= start_pos & Pos <= end_pos) # Subset the data by position
    
    if (nrow(subset) > 0) {
      # Find the highest log10BayesFactor within the range
      highest <- subset %>%
        filter(log10BayesFactor == max(log10BayesFactor)) %>%
        slice(1)
      
      # Save the result
      results <- bind_rows(results, highest)
    }
  }
  
  return(results) # Output result for this chromosome
}


#set.seed(1)

run_code <- function(num_sorghum_markers, num_setaria_markers) {
  chrLengths <- fread("chr_lengths.csv", data.table = FALSE)
  
  sorghum_df <- data.frame(marker = character(),
                           chr.sorgh = numeric(),
                           pos = numeric(),
                           stringsAsFactors = FALSE)
  
  for (i in 1:num_sorghum_markers) {  # Use the argument value
    chr.sorgh <- sample(1:10, 1)
    sorgh <- chrLengths %>% filter(species == "sorghum" & chr == chr.sorgh) %>% select(length)
    pos <- sample(1:sorgh$length, 1)
    marker <- paste0(chr.sorgh, ":", pos)
    sorghum_df <- rbind(sorghum_df, data.frame(marker = marker, chr.sorgh = chr.sorgh, pos = pos))
  }
  
  setaria_df <- data.frame(marker = character(),
                           chr.sorgh = numeric(),
                           pos = numeric(),
                           stringsAsFactors = FALSE)
  
  for (i in 1:num_setaria_markers) {  # Use the argument value
    chr.sorgh <- sample(1:9, 1)
    sorgh <- chrLengths %>% filter(species == "sorghum" & chr == chr.sorgh) %>% select(length)
    pos <- sample(1:sorgh$length, 1)
    marker <- paste0(chr.sorgh, ":", pos)
    setaria_df <- rbind(setaria_df, data.frame(marker = marker, chr.sorgh = chr.sorgh, pos = pos))
  }
  
  dat1 <- sorghum_df
  dat2 <- setaria_df
  
  result_list1 <- future_map(1:nrow(dat1), function(i) {
    process_biomart_for_pos2(file_path="sorghum_biomart.txt",
                             pos_value = dat1[i, 3],
                             ld=75000, 
                             chrstring = dat1[i, 2])
  })
  
  sorghum_biomart_allsnps <- do.call(rbind, compact(result_list1)) %>% distinct()
  
  result_list2 <- future_map(1:nrow(dat2), function(i) {
    process_biomart_for_pos2(file_path="setaria_biomart.txt",
                             pos_value = dat2[i, 3],
                             ld=150000, 
                             chrstring = dat2[i, 2])
  })
  
  setaria_biomart_allsnps <- do.call(rbind, compact(result_list2)) %>% distinct()
  
  results <- find_overlaps(
    genespace_file = "setaria_vs_sorghum.synHits.txt",
    combBed_file = "combBed.txt",
    sorghum_data = sorghum_biomart_allsnps,
    setaria_data = setaria_biomart_allsnps
  )
  
  overlap1_data <- results$overlap1
  overlap1_data <- overlap1_data %>% filter(sameOG=="TRUE")
  overlap_sorghum_data <- results$overlap_sorghum %>% 
    select(queried_snp) %>% unique()
  
  overlap_sorghum_data <- dim(overlap_sorghum_data)[1]
  
  overlap_setaria_data <- results$overlap_setaria %>%
    select(queried_snp) %>% unique() 
  
  overlap_setaria_data <- dim(overlap_setaria_data)[1]
  
  snps <- cbind(overlap_setaria_data,overlap_sorghum_data) %>% as.data.frame()
  return(rowSums(snps))
  
}


## height
plan(multisession)
tic()
iter <- 1000
future_results <- lapply(1:iter, function(i) {
  future(run_code(15, 118))
})

toc()

results_df <- unlist(lapply(future_results, value))

results_dataframe <- data.frame(dim_overlap = results_df)

write.csv(results_dataframe, file = "height_perm.csv", row.names = FALSE)

# ## dailywue
# plan(multisession)
# tic()
# future_results <- lapply(1:iter, function(i) {
#   future(run_code(19, 165))
# })
# 
# toc()
# 
# results_df <- unlist(lapply(future_results, value))
# 
# results_dataframe <- data.frame(dim_overlap = results_df)
# 
# write.csv(results_dataframe, file = "dailywue_perm.csv", row.names = FALSE)
# 
# ## daily.area.diff.pred
# plan(multisession)
# tic()
# future_results <- lapply(1:iter, function(i) {
#   future(run_code(46, 143))
# })
# 
# toc()
# 
# results_df <- unlist(lapply(future_results, value))
# 
# results_dataframe <- data.frame(dim_overlap = results_df)
# 
# write.csv(results_dataframe, file = "daily.area.diff.pred_perm.csv", row.names = FALSE)
# 
# ## water.amount.plus.dap
# plan(multisession)
# tic()
# future_results <- lapply(1:iter, function(i) {
#   future(run_code(31, 68))
# })
# 
# toc()
# 
# results_df <- unlist(lapply(future_results, value))
# 
# results_dataframe <- data.frame(dim_overlap = results_df)
# 
# write.csv(results_dataframe, file = "water.amount.plus.dap_perm.csv", row.names = FALSE)
# 
# ## wue.resid
# 
# plan(multisession)
# tic()
# future_results <- lapply(1:iter, function(i) {
#   future(run_code(16, 171))
# })
# 
# toc()
# 
# results_df <- unlist(lapply(future_results, value))
# 
# results_dataframe <- data.frame(dim_overlap = results_df)
# 
# write.csv(results_dataframe, file = "wue.resid_perm.csv", row.names = FALSE)

