{

  
  prepare_blocks <- function(blocks.file, species, phenotype, snp) {
    tryCatch({
      blocks <- fread(blocks.file, data.table = FALSE)
      
      if (species == "Sorghum") {
        sorgh.bp <- as.numeric(strsplit(snp, ":")[[1]][2])
        sorgh.chr <- paste0("Chr0", as.numeric(strsplit(snp, ":")[[1]][1]))
        
        blocks.sorgh <- blocks %>% filter(chr1 == sorgh.chr)
        
        if (nrow(blocks.sorgh) == 0) {
          warning("No matching blocks found for Sorghum chromosome: ", sorgh.chr)
          return(NULL)
        }
        
        matching.df <- rep(sorgh.bp, nrow(blocks.sorgh))
        id <- as.integer(which(dplyr::between(matching.df, blocks.sorgh$start1, blocks.sorgh$end1) == TRUE))
        
        if (length(id) == 0) {
          warning("No matching blocks found for Sorghum SNP: ", snp)
          return(NULL)
        }
        
        out1 <- blocks.sorgh[id, ]
        out1$sorgh.snp <- snp
        out1$phenotype <- phenotype
        
        return(out1)
      }
      
      if (species == "Setaria") {
        set.bp <- as.numeric(strsplit(snp, ":")[[1]][2])
        set.chr <- paste0("Chr_0", as.numeric(strsplit(snp, ":")[[1]][1]))
        
        blocks.set <- blocks %>% filter(chr2 == set.chr)
        
        if (nrow(blocks.set) == 0) {
          warning("No matching blocks found for Setaria chromosome: ", set.chr)
          return(NULL)
        }
        
        matching.df <- rep(set.bp, nrow(blocks.set))
        id <- as.integer(which(dplyr::between(matching.df, blocks.set$start2, blocks.set$end2) == TRUE))
        
        if (length(id) == 0) {
          warning("No matching blocks found for Setaria SNP: ", snp)
          return(NULL)
        }
        
        out2 <- blocks.set[id, ]
        out2$set.snp <- snp
        out2$phenotype <- phenotype
        
        return(out2)
      }
      
      stop("Invalid species. Please specify either 'Sorghum' or 'Setaria'.")
    }, error = function(e) {
      warning("An error occurred: ", e$message)
      return(NULL)
    })
  }
  
  # Define the S4 class
  setClass("SyntenicRegion",
           slots = c(paf = "data.frame",
                     sorgh.snp = "character",
                     set.snp = "character",
                     sorgh.ld = "numeric",
                     set.ld = "numeric",
                     phenotype = "character"))
  
  # Constructor function
  SyntenicRegion <- function(paf, sorgh.snp, set.snp, sorgh.ld = 75000, set.ld = 150000, phenotype = "test.pheno") {
    if (is.character(paf)) {
      paf <- fread(paf, data.table = FALSE)
    } else if (!is.data.frame(paf)) {
      stop("'paf' must be either a character representing the file path or a data frame.")
    }
    new("SyntenicRegion", paf = paf, sorgh.snp = sorgh.snp, set.snp = set.snp,
        sorgh.ld = sorgh.ld, set.ld = set.ld, phenotype = phenotype)
  }
  
  # Define the get_syntenic_regions method
  setGeneric("get_syntenic_regions", function(object, block.id) standardGeneric("get_syntenic_regions"))
  
  setMethod("get_syntenic_regions", "SyntenicRegion", function(object, block.id) {
    sorgh.bp <- as.numeric(strsplit(object@sorgh.snp, ":")[[1]][2])
    sorgh.chr <- paste0("Chr0", as.numeric(strsplit(object@sorgh.snp, ":")[[1]][1]))
    set.bp <- as.numeric(strsplit(object@set.snp, ":")[[1]][2])
    set.chr <- paste0("Chr_0", as.numeric(strsplit(object@set.snp, ":")[[1]][1]))
    
    block.paf <- object@paf[object@paf$blkID == block.id, ]
    
    # Calculate the lower bound for Sorghum
    sorgh.lower <- sorgh.bp - object@sorgh.ld
    sorgh.lower <- ifelse(sorgh.lower < 1, 1, sorgh.lower)
    
    # Calculate the upper bound for Sorghum
    sorgh.upper <- sorgh.bp + object@sorgh.ld
    
    # Calculate the lower bound for Setaria
    set.lower <- set.bp - object@set.ld
    set.lower <- ifelse(set.lower < 1, 1, set.lower)
    
    # Calculate the upper bound for Setaria
    set.upper <- set.bp + object@set.ld
    
    region <- block.paf[block.paf$start1 >= set.lower &
                          block.paf$end1 <= set.upper &
                          as.numeric(block.paf$start2) >= sorgh.lower &
                          as.numeric(block.paf$end2) <= sorgh.upper, ]
    
    if (nrow(region) > 0) {
      region <- region %>% distinct()
      region$sorgh.snp <- object@sorgh.snp
      region$set.snp <- object@set.snp
      region$phenotype <- object@phenotype
    }
    
    return(region)
  })
  
}

#Create an instance of SyntenicRegion

sorgh.ld.values <- c("1" = 191800/2, "2" = 229600/2, "3" = 172300/2,
                     "4" = 169400/2, "5" = 118500/2, "6" = 166400/2,
                     "7" = 132800/2, "8" = 131900/2, "9" = 175600/2,
                     "10" = 115200/2)


set.ld.values <- c("1" = 149336/2, "2" = 158153/2, "3" = 184879/2,
                   "4" = 129019/2, "5" = 181546/2, "6" = 142764/2,
                   "7" = 124048/2, "8" = 144714/2, "9" = 201464/2
)


sr <- SyntenicRegion(paf.file,set.ld = 75000,sorgh.ld=37500, "", "")

results <- list()

results4 <- results3

for (i in 1:nrow(results4)) {
  tryCatch({
    # Update the sorgh.snp and set.snp slots for each iteration
    slot(sr, "sorgh.snp") <- results4[i, 15]
    slot(sr, "set.snp") <- results4[i, 17]
    slot(sr, "phenotype") <- results4[i, 16]
  
    

    # Call the get_syntenic_regions method
    results[[i]] <- get_syntenic_regions(sr,
                                         results4[i, 5])

    # Update the phenotype slot if needed
    slot(sr, "phenotype") <- results4[i, 16]
  }, error = function(e) {
    warning(paste0("Error occurred for index ", i, ": ", e$message))
  })
}


results_filtered <- lapply(results, function(result) {
  if (nrow(result)>0) {
    result
  } else {
    NULL
  }
})

results_filtered <- results_filtered[!sapply(results_filtered, is.null)]

my_df <- do.call(rbind, lapply(results_filtered, data.frame))
my_df <- my_df %>% distinct()

