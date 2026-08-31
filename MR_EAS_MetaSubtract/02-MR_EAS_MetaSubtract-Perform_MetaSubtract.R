library(MetaSubtract)
library(data.table)
library(readr)
library(dplyr)

# Set directory paths
data_dir <- "MR_EAS_MetaSubtract/MetaSubtract" 


# T2D
# Run meta.subtract
corrected_results <- meta.subtract(
  metafile = file.path(data_dir, "T2D_EASMeta_GWAS_MetaSubtractInput.txt.gz"),  
  cohortfiles = c(file.path(data_dir, "T2D_BBJ_GWAS_MetaSubtractInput.txt.gz")), 
  metamethod = "FIV",                                          # Fixed IVW
  dir = data_dir,                    
  savefile = NA
)

# Rename columns
corrected_results <- corrected_results %>%
  rename(
    EA = EFFECTALLELE,
    NEA = OTHERALLELE,
  )


# Save the data
file_name <- file.path(data_dir, "T2D_EASMeta_minus_BBJ_corrected.txt.gz")
write_tsv(corrected_results, gzfile(file_name))



# PrCa
# Run meta.subtract
corrected_results <- meta.subtract(
  metafile = file.path(data_dir, "PrCa_EASMeta_GWAS_MetaSubtractInput.txt.gz"),  
  cohortfiles = c(file.path(data_dir, "PrCa_BBJ_GWAS_MetaSubtractInput.txt.gz")), 
  metamethod = "FIV",                                          # Fixed IVW
  dir = data_dir,                    
  savefile = NA
)

# Rename columns
corrected_results <- corrected_results %>%
  rename(
    EA = EFFECTALLELE,
    NEA = OTHERALLELE,
  )


# Save the data
file_name <- file.path(data_dir, "PrCa_EASMeta_minus_BBJ_corrected.txt.gz")
write_tsv(corrected_results, gzfile(file_name))