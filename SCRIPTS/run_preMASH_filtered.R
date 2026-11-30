run_preMASH_filtered <- function(csv_dir, pattern, outname) {
  arrow_files <- list.files(csv_dir, pattern = pattern, full.names = TRUE)
  
  data_list <- list()
  for (file in arrow_files) {
    dataset <- arrow::open_dataset(file)
    dataset <- dataset %>% filter(id %in%hsp$x | id %in%randomsnps$x)
    data_list <- c(data_list, list(dataset))
  }
  
  print("Pattern:"); print(pattern)
  print("Reading:"); print(arrow_files)
  
  
  if (length(arrow_files) >9) {
    # Only continue if there are more than one arrow file.
    break
  }
  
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
  
  # Using mclapply to perform the manipulation in parallel
  num_cores <- parallel::detectCores()-1  # Adjust the number of cores as needed
  random_list <- mclapply(data_list, manipulate_data, mc.cores = num_cores)
  ## here please make sure it is a multiple of six.
  random_subset <- random_list  %>% as.data.frame() %>% arrange(snp)
  
  rm(random_list)
  
  # Create a function to create a subset of the data frame and rename the columns
  create_subset <- function(random_subset, start_index, end_index, days) {
    subset <- random_subset[, start_index:end_index]
    colnames(subset)[6] <- "snp" #for some reason t30 has 5 colums
    return(subset)
  }
  
  # Create the 9 subsets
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
  
  # # ## generated merged_data_random_clumped here
  # random_snps <- fread("snps_random.csv",
  #                      header = TRUE, data.table = FALSE)
  # # 
  # merged_data_random_clumped <- merged_data_random %>%
  #   filter(snp %in% random_snps$x)
  # # 
  # merged_data_random_clumped <- na.omit(merged_data_random_clumped)
  
  rm(df_list,df)
  rm(list = objects(pattern = "random_subset\\.."))                               
  rm(random_subset)  
  rm(subset)
  
  return(merged_data_random)
}
