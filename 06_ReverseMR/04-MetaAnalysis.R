library(vroom)
library(tidyverse)
library(meta)

# Variable and directory settings
exposure <- "PrCa"
outcome <- "T2D"

mr_results_dir <- "06_ReverseMR/Results/"
mr_results_file <- file.path(mr_results_dir, "MR_Results_Summary.tsv")


# Population codes and corresponding full names
populations <- c("EUR", "EAS", "AFR", "AMR")
pop_names <- c(
  "EUR" = "European",
  "EAS" = "East Asian",
  "AFR" = "African",
  "AMR" = "Admixed American")


# ===================================================
# Random-effects meta-analysis of the IVW estimates #
# ===================================================
mr_results_ivw <- vroom(mr_results_file) %>%
  filter(method == "IVW") %>%
  mutate(population = pop_names[population])

meta <- metagen(TE = beta,
                seTE = se,
                studlab = population,
                data = mr_results_ivw,
                sm = "OR",
                common = FALSE,
                random = TRUE,
                method.tau = "REML")

meta_results <- data.frame(
  method = "IVW",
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

write_tsv(meta_results,
          file = file.path(mr_results_dir, "MR_MetaAnalysis.tsv"))
