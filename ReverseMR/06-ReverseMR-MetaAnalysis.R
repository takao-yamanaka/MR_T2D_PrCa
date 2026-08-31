library(vroom)
library(tidyverse)
library(meta)

set.seed(0)

# Variable and directory settings
exposure <- "PrCa"
outcome <- "T2D"

mr_results_dir <- "ReverseMR/Results/"
mr_results_file <- file.path(mr_results_dir, "MR_Results_Summary.tsv")


# Population codes and corresponding full names
populations <- c("EUR", "EAS", "AFR", "AMR")
pop_names <- c(
  "EUR" = "European",
  "EAS" = "East Asian",
  "AFR" = "African",
  "AMR" = "Admixed American")


methods <- c(
  "IVW",
  "MR-Egger",
  "Weighted median",
  "MRlap",
  "Steiger filtered IVW"
)


# ==============================
# Input data for meta-analysis #
# ==============================
mr_results <- vroom(mr_results_file)

meta_results <- data.frame()

for (met in methods) {
  
  mr_results_met <- mr_results %>% 
    filter(method == met) %>%
    mutate(population = pop_names[population])
  
  meta <- metagen(TE = beta,
                  seTE = se,
                  studlab = population,
                  data = mr_results_met,
                  sm = "OR",
                  common = TRUE,
                  random = TRUE,
                  method.tau = "REML") 
  
  # Save the results
  meta_result_met <- data.frame(
    method = met,
    beta_fixed = meta$TE.fixed,
    se_fixed = meta$seTE.fixed,
    beta_per_doubling_fixed = meta$TE.fixed * log(2),
    se_per_doubling_fixed = meta$seTE.fixed * log(2),
    or_per_doubling_fixed = exp(meta$TE.fixed * log(2)),
    or_lci95_per_doubling_fixed = exp(meta$TE.fixed * log(2) - 1.96 * meta$seTE.fixed * log(2)),
    or_uci95_per_doubling_fixed = exp(meta$TE.fixed * log(2) + 1.96 * meta$seTE.fixed * log(2)),
    pval_fixed = meta$pval.fixed,
    beta_random = meta$TE.random,
    se_random = meta$seTE.random,
    beta_per_doubling_random = meta$TE.random * log(2),
    se_per_doubling_random = meta$seTE.random * log(2),
    or_per_doubling_random = exp(meta$TE.random * log(2)),
    or_lci95_per_doubling_random = exp(meta$TE.random * log(2) - 1.96 * meta$seTE.random * log(2)),
    or_uci95_per_doubling_random = exp(meta$TE.random * log(2) + 1.96 * meta$seTE.random * log(2)),
    pval_random = meta$pval.random,
    Q_pval = meta$pval.Q,
    I2 = meta$I2
  )
  
  meta_results <- bind_rows(meta_results, meta_result_met)
  
}

write_tsv(meta_results,
          file = file.path(mr_results_dir, "MR_MetaAnalysis.tsv"))

