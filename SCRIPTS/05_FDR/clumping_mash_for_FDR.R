library(dplyr)
library(purrr)

dat1 <- fread("~/Downloads/mash_snps.csv",
              data.table = FALSE)

dat2 <- fread("~/Desktop/workflow/set_permb_lookup_sliding.csv",data.table = FALSE)

dat3 <- fread("~/Desktop/workflow/sorgh_permb_lookup_sliding.csv",
              data.table = FALSE)

# Function to process each chromosome by position
process_chromosome_by_pos <- function(data, window_size) {
  # Determine the range of positions
  min_pos <- min(data$Position)
  max_pos <- max(data$Position)
  
  # Create a tibble with window intervals
  windows <- tibble(
    start = seq(min_pos, max_pos, by = window_size),
    end = start + window_size - 1
  )
  
  # Perform the sliding window operation
  results <- windows %>%
    mutate(subset = map2(start, end, ~{
      data %>%
        filter(Position >= .x & Position <= .y)
    })) %>%
    mutate(highest = map(subset, ~{
      if (nrow(.x) > 0) {
        .x %>%
          slice_max(log10BayesFactor, n = 1, with_ties = FALSE)
      } else {
        tibble()
      }
    })) %>%
    select(-subset) %>%
    unnest(highest)
  
  return(results)
}

# Function to perform the sliding window operation on the entire dataset
perform_sliding_window <- function(dat, species, window_size) {
  mash.sorgh <- dat %>%
    filter(Species == species) %>%
    select(Species, Phenotype, Marker, Chromosome, Position, log10BayesFactor) %>%
    mutate(Position = as.numeric(gsub(",", "", Position))) %>%
    group_by(Phenotype, Chromosome) %>%
    group_split() %>%
    map_dfr(~process_chromosome_by_pos(., window_size))
  
  return(mash.sorgh)
}

# Example usage
window_size <- 55000
mash.sorgh <- perform_sliding_window(dat1, "Sorghum", window_size)

mash.sorgh2 <- mash.sorgh %>%
  group_by(Phenotype,Chromosome) %>%
  mutate(diff=Position-lag(Position,1))%>%
  mutate(Pos2=round(as.numeric(Position)/1e5,0)) %>%
  group_by(Phenotype,Chromosome,Pos2) %>%
  slice_max(log10BayesFactor) %>%
  sample_n(1) %>%
  ungroup() %>%
  filter(is.na(diff) | diff >= 55000)



window_size <- 544400
mash.setaria <- perform_sliding_window(dat1, "Setaria", window_size)

mash.setaria2 <- mash.setaria %>%
  group_by(Phenotype,Chromosome) %>%
  mutate(diff=Position-lag(Position,1))%>%
  mutate(Pos2=round(as.numeric(Position)/1e5,0)) %>%
  group_by(Phenotype,Chromosome,Pos2) %>%
  slice_max(log10BayesFactor) %>%
  sample_n(1) %>%
  ungroup() %>%
  filter(is.na(diff) | diff >= 544400)


mash.setaria2 %>% group_by(Phenotype) %>%
  summarise(count=length(Marker))

mash.sorgh2 %>% group_by(Phenotype) %>%
  summarise(count=length(Marker))
