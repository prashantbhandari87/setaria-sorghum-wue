#!/usr/bin/env Rscript

library(tidyverse)
library(collapse)
library(data.table)
library(future)
library(furrr)

# ---- Settings ----------------------------------------------------------------

run_permutations <- FALSE   # FALSE: use the permutation results in data/ (published values)
iter    <- 1000
workers <- 6

chr_lengths_file <- "path/to/chr_lengths.csv"
sorghum_ld_file  <- "path/to/sorgh_permb_lookup_sliding.csv"
setaria_ld_file  <- "path/to/set_permb_lookup_sliding.csv"
sorghum_biomart  <- "/path/to/to/sorghum_biomart.txt"
setaria_biomart  <- "/path/to/setaria_biomart.txt"
synhits_file     <- "/path/to/setaria_vs_sorghum.synHits.txt"
combbed_file     <- "/path/to/combBed.txt"
perm_dir         <- "data"

# Number of thinned SNPs per species and observed syntenic SNPs, per trait
traits <- tribble(
  ~trait,       ~perm_file,                         ~n_sorghum, ~n_setaria, ~observed,
  "Height",     "height_perm.csv",                  15,         163,        14,
  "Biomass",    "daily.area.diff.pred_perm.csv",    57,         79,         18,
  "Water used", "water.amount.plus.dap_perm.csv",   19,         25,         4,
  "WUE.resid",  "wue.resid_perm.csv",               11,         96,         9
)

chrLengths <- fread(chr_lengths_file, data.table = FALSE)

# ---- Functions ---------------------------------------------------------------

# Genes within the LD window around a position
process_biomart_for_pos4 <- function(file_path, pos_value, ld_per_mb_df, chrstring) {
  if (is.character(ld_per_mb_df)) {
    ld_per_mb_df <- fread(ld_per_mb_df, data.table = FALSE)
  }
  
  pos_mb <- as.numeric(pos_value) / 1e6
  
  ld_row <- ld_per_mb_df %>%
    fsubset(chromosome == chrstring) %>%
    fmutate(ref = abs(mb - pos_mb)) %>%
    slice_min(ref)
  
  ld <- if (nrow(ld_row) > 0) ld_row$distance else 1e6
  
  pos_value1 <- as.numeric(pos_value) - ld / 2
  pos_value1 <- ifelse(pos_value1 <= 0, 1, pos_value1)
  pos_value2 <- as.numeric(pos_value) + ld / 2
  
  filter_conditions <- rlang::expr(
    (`Gene Start (bp)` >= !!pos_value1) &
      (`Gene End (bp)` <= !!pos_value2) &
      (`Chromosome Name` == !!chrstring)
  )
  
  tryCatch({
    data <- fread(file_path, data.table = FALSE, sep = ",") %>%
      fmutate(`Chromosome Name` = as.numeric(str_extract(`Chromosome Name`, "\\d+")))
    
    filtered_data <- data %>% filter(!!filter_conditions)
    if (nrow(filtered_data) == 0) return(NULL)
    
    selected_data <- filtered_data %>%
      fselect(`Organism Name`, `Chromosome Name`, `Gene Name`,
              `Gene Start (bp)`, `Gene End (bp)`, Description) %>%
      arrange(`Organism Name`, `Chromosome Name`, `Gene Name`,
              `Gene Start (bp)`, `Gene End (bp)`, Description)
    
    selected_data$queried_snp <- paste0(chrstring, ":", pos_value)
    selected_data
  }, error = function(e) NULL)
}

# Sorghum and Setaria genes with a syntenic partner in the other species' gene set
find_overlaps <- function(genespace_file, combBed_file, sorghum_data, setaria_data) {
  tryCatch({
    genespace <- fread(genespace_file, data.table = FALSE)
    combBed <- fread(combBed_file, data.table = FALSE) %>%
      select(id, genome, ofID) %>%
      rename(genename = id)
    
    sorghum_combined <- sorghum_data %>%
      rename(genename = `Gene Name`) %>%
      left_join(combBed, by = "genename")
    setaria_combined <- setaria_data %>%
      rename(genename = `Gene Name`) %>%
      left_join(combBed, by = "genename")
    
    genespace_sorghum <- genespace %>% filter(id2 %in% sorghum_combined$genename)
    genespace_setaria <- genespace %>% filter(id1 %in% setaria_combined$genename)
    
    overlap1 <- genespace_sorghum %>% filter(id2 %in% genespace_setaria$id2)
    
    list(overlap1        = overlap1,
         overlap_sorghum = sorghum_combined %>% filter(genename %in% overlap1$id2),
         overlap_setaria = setaria_combined %>% filter(genename %in% overlap1$id1))
  }, error = function(e) NULL)
}

# One permutation: random positions in each species, then count syntenic SNPs
run_code <- function(num_sorghum_markers, num_setaria_markers) {
  
  sorghum_df <- data.frame(marker = character(), chr.sorgh = numeric(), pos = numeric())
  for (i in 1:num_sorghum_markers) {
    chr.sorgh <- sample(1:10, 1)
    sorgh <- chrLengths %>% fsubset(species == "sorghum" & chr == chr.sorgh) %>% fselect(length)
    pos <- sample(1:sorgh$length, 1)
    sorghum_df <- rbind(sorghum_df, data.frame(marker = paste0(chr.sorgh, ":", pos), chr.sorgh = chr.sorgh, pos = pos))
  }
  
  setaria_df <- data.frame(marker = character(), chr.sorgh = numeric(), pos = numeric())
  for (i in 1:num_setaria_markers) {
    chr.sorgh <- sample(1:9, 1)
    sorgh <- chrLengths %>% fsubset(species == "sorghum" & chr == chr.sorgh) %>% fselect(length)
    pos <- sample(1:sorgh$length, 1)
    setaria_df <- rbind(setaria_df, data.frame(marker = paste0(chr.sorgh, ":", pos), chr.sorgh = chr.sorgh, pos = pos))
  }
  
  sorghum_genes <- future_map(1:nrow(sorghum_df), function(i) {
    process_biomart_for_pos4(sorghum_biomart, sorghum_df$pos[i], sorghum_ld_file, sorghum_df$chr.sorgh[i])
  }) %>% compact() %>% bind_rows() %>% distinct()
  
  setaria_genes <- future_map(1:nrow(setaria_df), function(i) {
    process_biomart_for_pos4(setaria_biomart, setaria_df$pos[i], setaria_ld_file, setaria_df$chr.sorgh[i])
  }) %>% compact() %>% bind_rows() %>% distinct()
  
  results <- find_overlaps(synhits_file, combbed_file, sorghum_genes, setaria_genes)
  
  n_distinct(results$overlap_sorghum$queried_snp) +
    n_distinct(results$overlap_setaria$queried_snp)
}

# ---- Permutations ------------------------------------------------------------

if (run_permutations) {
  plan(multisession, workers = workers)
  for (i in seq_len(nrow(traits))) {
    futures <- lapply(1:iter, function(k) future(run_code(traits$n_sorghum[i], traits$n_setaria[i])))
    perm <- unlist(lapply(futures, value))
    write.csv(data.frame(dim_overlap = perm),
              file.path(perm_dir, traits$perm_file[i]), row.names = FALSE)
  }
}

# ---- FDR ---------------------------------------------------------------------

fdr <- traits %>%
  rowwise() %>%
  mutate(
    perm      = list(fread(file.path(perm_dir, perm_file))$dim_overlap),
    mean_perm = mean(perm),
    FDR       = mean_perm / observed,
    p_value   = (sum(perm >= observed) + 1) / (length(perm) + 1)
  ) %>%
  ungroup() %>%
  select(trait, n_sorghum, n_setaria, observed, mean_perm, FDR, p_value)

print(fdr)
write.csv(fdr, "fdr_summary.csv", row.names = FALSE)