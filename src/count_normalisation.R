################################################################################
# RNA-seq Read Count Normalisation
################################################################################

# Takes a parquet file containing expression data from extract_data.R as input  
# and normalises each library using the DESeq2 shrinkage estimate model. Also
# facilitates the extraction of genes by user-supplied .csv 

################################################################################
# Environment Setup
################################################################################

setwd(dir = "./")

libs = (c('BiocManager', 
          'DESeq2', 
          'dplyr',
          'arrow'))

if (requireNamespace(libs, 
                     quietly = TRUE)) {
  install.packages(libs)
}

invisible(lapply(libs, 
                 library, 
                 character.only = TRUE))

################################################################################
# User-defined variables
################################################################################

input_file = c("demo.parquet") # name of parquet from extract_data.R

gene_list = c("STM_AS1") # list of desired genes to extract

output_file_name = c("demo_norm") # name of the generated normalised output file

norm_input_file = c("demo_norm.parquet") # name of norm file if just for gene 
                                         # extraction

################################################################################
# Function to normalise reads
################################################################################

normalise = function(input_file, output_file_name) {
  
  norm_func = function(expre_data) {
    
    countData = as.data.frame(expre_data)
    
    rownames(countData) = countData$gene
  
    countData$gene = NULL
    
    colData = data.frame(
      condition = rep("unknown", ncol(countData)),
      row.names = colnames(countData))
    
    dds = DESeqDataSetFromMatrix(countData = countData, 
                                 colData = colData, 
                                 design = ~ 1) # Design ~ 1 means no contrast
    
    dds = estimateSizeFactors(dds)
    
    sizeFactors(dds)
    
    normalised_counts = counts(dds, 
                               normalized = TRUE)
    
    normalised_counts = as.data.frame(normalised_counts)
    
    normalised_counts$id = as.data.frame(expre_data)$gene
    
    normalised_counts = normalised_counts %>% select(id, everything())
    
    return(normalised_counts)
}
  
  if (exists("data_set") == TRUE) {
    normalised_counts = norm_func(data_set[["expre_data"]])
    }
  else {
    expre_data = read_parquet(paste0("data/", input_file))
    normalised_counts = norm_func(expre_data)
    }
  
  write_parquet(as.data.frame(
    normalised_counts), paste0("data/", output_file_name, ".parquet"))
  
  return(normalised_counts)
}

################################################################################
# Function to extract genes of interest
################################################################################

gene_extract = function(gene_list) {
  
  gene_list = read.csv(paste0("data/", gene_list, ".csv"), header = TRUE)
  
  extract = function(normalised_counts, gene_list) {
    
    GRN_genes = as.data.frame(normalised_counts) %>%
      #tibble::rownames_to_column(., var = "id") %>%
      filter(id %in% gene_list$id)
    
  }

  if (exists("normalised_counts") == TRUE) {
    extract(normalised_counts, gene_list)
    } 
  else {
    normalised_counts = read_parquet(paste0("data/", norm_input_file))
    extract(normalised_counts, gene_list)}
}
  
################################################################################
# Using functions
################################################################################

normalised_counts = normalise(input_file, output_file_name)

extracted = gene_extract(gene_list)

################################################################################
# Write out file
################################################################################

write_parquet(as.data.frame(
  extracted), paste0("data/extracted_", gene_list, ".parquet"))
