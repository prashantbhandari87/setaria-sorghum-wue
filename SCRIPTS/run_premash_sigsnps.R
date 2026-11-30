run_preMASH_sigsnps <- function(csv_dir, pattern, outname) {
  arrow_files <- list.files(csv_dir, pattern = pattern, full.names = TRUE)
  
  data_list <- list()
  for (file in arrow_files) {
    dataset <- arrow::open_dataset(file)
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
      select(-c(id,trait,score)) %>%
      arrange(POS,CHR,estim,std.err,pvalue,snp) %>%
      filter(-pvalue>4)%>%
      collect()
    
    return(dat)
  }
  
  # Using mclapply to perform the manipulation in parallel
  num_cores <- parallel::detectCores()-1  # Adjust the number of cores as needed
  random_list <- mclapply(data_list, manipulate_data, mc.cores = num_cores)
  ## here please make sure it is a multiple of six.

random_df <- do.call(rbind, random_list)

  return(random_df$snp)
}
