library(tidyverse)
library(vroom)

set.seed(0)

exposure <- "PrCa"
outcome <- "T2D"
populations <- c("EUR", "EAS", "AFR", "AMR")

mr_results_dir <- "ReverseMR/Results"
mrlap_results_file <- file.path(mr_results_dir, "MRlap/Results/all_populations_mr_results.tsv")
steiger_results_dir <- file.path(mr_results_dir, "SteigerFiltering")


# Method names
method_map <- c(
  "Inverse variance weighted" = "IVW",
  "MR Egger" = "MR-Egger",
  "Weighted median" = "Weighted median"
)

combined_data <- data.frame()

# Load MR results
for (pop in populations) {
  
  mr_file_path <- paste0(mr_results_dir, "/MR/", pop, "_", exposure, "_", outcome, "_MR.txt")
  
  mr_data <- vroom(mr_file_path) %>%
    mutate(method = method_map[method]) %>%
    select(method, beta, se, beta_per_doubling, se_per_doubling, or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)
  
  
  mrlap_all_results <- vroom(mrlap_results_file)
  
  mrlap_data_pop <- mrlap_all_results %>%
    filter(population == pop) %>%
    mutate(method = "MRlap") %>%
    select(method, beta, se, beta_per_doubling, se_per_doubling, or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)
  
  steiger_ivw_file_path <- paste0(steiger_results_dir, "/MR/", pop, "_", exposure, "_prev0.1_", outcome, "_prev0.1_SteigerFilteringMR.txt")
    
  steiger_ivw <- vroom(steiger_ivw_file_path) %>%
    mutate(method = "Steiger filtered IVW") %>%
    select(method, beta, se, beta_per_doubling, se_per_doubling, or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)
  
  
  combined_data_pop <- bind_rows(mr_data, mrlap_data_pop, steiger_ivw) %>%
    mutate(population = pop, .before = 1)
  
  combined_data <- bind_rows(combined_data, combined_data_pop)
}

write.table(combined_data, 
            file = file.path(mr_results_dir, "MR_Results_Summary.tsv"), 
            sep='\t', quote=F, row.names=F)
