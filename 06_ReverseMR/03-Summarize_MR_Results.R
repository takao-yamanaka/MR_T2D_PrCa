library(tidyverse)
library(vroom)


exposure <- "PrCa"
outcome <- "T2D"
populations <- c("EUR", "EAS", "AFR", "AMR")

mr_results_dir <- "06_ReverseMR/Results"


# Method names
method_map <- c("Inverse variance weighted" = "IVW")

combined_data <- data.frame()

# Load MR results
for (pop in populations) {

  mr_file_path <- paste0(mr_results_dir, "/MR/", pop, "_", exposure, "_", outcome, "_MR.txt")

  mr_data <- vroom(mr_file_path) %>%
    mutate(method = method_map[method]) %>%
    select(method, beta, se, beta_per_doubling, se_per_doubling, or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)


  combined_data_pop <- mr_data %>%
    mutate(population = pop, .before = 1)

  combined_data <- bind_rows(combined_data, combined_data_pop)
}

write.table(combined_data,
            file = file.path(mr_results_dir, "MR_Results_Summary.tsv"),
            sep='\t', quote=F, row.names=F)
