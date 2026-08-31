library(vroom)
library(tidyverse)
library(meta)

set.seed(0)


# Variable and directory settings
exposure <- "T2D"
outcome <- "PrCa"

original_mr_results_file <- "MR/Results/MR_Results_Summary.tsv"
eas_subtracted_mr_file <- "MR_EAS_MetaSubtract/Results/MR/EASMeta_minus_BBJ_T2D_PrCa_MR.txt"
results_dir <- "MR_EAS_MetaSubtract/Results"

population_results_file <- file.path(
  results_dir,
  "MR_IVW_Results_Summary_EASMeta_minus_BBJ.tsv"
)
meta_results_file <- file.path(
  results_dir,
  "MR_IVW_MetaAnalysis_EASMeta_minus_BBJ.tsv"
)

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)


# Population codes and corresponding full names
populations <- c("EUR", "EAS", "AFR", "AMR")
pop_names <- c(
  "EUR" = "European",
  "EAS" = "East Asian",
  "AFR" = "African",
  "AMR" = "Admixed American")


# ==============================
# Input data for meta-analysis #
# ==============================
original_mr_results <- vroom(original_mr_results_file, show_col_types = FALSE)

eas_subtracted_ivw <- vroom(eas_subtracted_mr_file, show_col_types = FALSE) %>%
  filter(method == "Inverse variance weighted")

if (nrow(eas_subtracted_ivw) != 1) {
  stop("Expected exactly one IVW row in: ", eas_subtracted_mr_file)
}

required_cols <- c(
  "beta", "se", "beta_per_doubling", "se_per_doubling",
  "or_per_doubling", "or_lci95_per_doubling",
  "or_uci95_per_doubling", "pval"
)

missing_cols <- setdiff(required_cols, names(eas_subtracted_ivw))
if (length(missing_cols) > 0) {
  stop("Required columns missing from BBJ-subtracted EAS MR result: ",
       paste(missing_cols, collapse = ", "))
}

eas_replacement <- eas_subtracted_ivw %>%
  transmute(
    population = "EAS",
    method = "IVW",
    beta,
    se,
    beta_per_doubling,
    se_per_doubling,
    or_per_doubling,
    or_lci95_per_doubling,
    or_uci95_per_doubling,
    pval
  )

mr_results_ivw <- original_mr_results %>%
  filter(method == "IVW", population != "EAS") %>%
  bind_rows(eas_replacement) %>%
  mutate(population = factor(population, levels = populations)) %>%
  arrange(population) %>%
  mutate(population = as.character(population))

write_tsv(mr_results_ivw, population_results_file)


# =================
# Meta-analysis
# =================
mr_results_meta <- mr_results_ivw %>%
  mutate(population = pop_names[population])

meta_ivw <- metagen(TE = beta,
                    seTE = se,
                    studlab = population,
                    data = mr_results_meta,
                    sm = "OR",
                    common = TRUE,
                    random = TRUE,
                    method.tau = "REML")

meta_results <- data.frame(
  method = "IVW",
  beta_fixed = meta_ivw$TE.fixed,
  se_fixed = meta_ivw$seTE.fixed,
  beta_per_doubling_fixed = meta_ivw$TE.fixed * log(2),
  se_per_doubling_fixed = meta_ivw$seTE.fixed * log(2),
  or_per_doubling_fixed = exp(meta_ivw$TE.fixed * log(2)),
  or_lci95_per_doubling_fixed = exp(meta_ivw$TE.fixed * log(2) - 1.96 * meta_ivw$seTE.fixed * log(2)),
  or_uci95_per_doubling_fixed = exp(meta_ivw$TE.fixed * log(2) + 1.96 * meta_ivw$seTE.fixed * log(2)),
  pval_fixed = meta_ivw$pval.fixed,
  beta_random = meta_ivw$TE.random,
  se_random = meta_ivw$seTE.random,
  beta_per_doubling_random = meta_ivw$TE.random * log(2),
  se_per_doubling_random = meta_ivw$seTE.random * log(2),
  or_per_doubling_random = exp(meta_ivw$TE.random * log(2)),
  or_lci95_per_doubling_random = exp(meta_ivw$TE.random * log(2) - 1.96 * meta_ivw$seTE.random * log(2)),
  or_uci95_per_doubling_random = exp(meta_ivw$TE.random * log(2) + 1.96 * meta_ivw$seTE.random * log(2)),
  pval_random = meta_ivw$pval.random,
  Q_pval = meta_ivw$pval.Q,
  I2 = meta_ivw$I2
)

write_tsv(meta_results, meta_results_file)

message("Saved IVW population results with BBJ-subtracted EAS: ", population_results_file)
message("Saved IVW meta-analysis results: ", meta_results_file)
