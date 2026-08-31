library(vroom)
library(tidyverse)
library(meta)

set.seed(0)

# Variable and directory settings
exposure <- "T2D"
outcome <- "PrCa"

mr_results_dir <- "MR/Results"
mr_results_file <- file.path(mr_results_dir, "MR_Results_Summary.tsv")

leave_one_out_file <- file.path(mr_results_dir, "MR_LeaveOneAncestryOut.tsv")
principal_contributor_file <- file.path(
  mr_results_dir,
  "MR_LeaveOneAncestryOut_PrincipalContributor.tsv"
)

# Population codes and corresponding full names
populations <- c("EUR", "EAS", "AFR", "AMR")
pop_names <- c(
  "EUR" = "European",
  "EAS" = "East Asian",
  "AFR" = "African",
  "AMR" = "Admixed American"
)

# Ancestry-specific MR estimates used for the cross-ancestry meta-analysis.
mr_estimator <- "IVW"


# ==============================
# Input data for meta-analysis #
# ==============================
mr_results <- vroom(mr_results_file, show_col_types = FALSE)

required_cols <- c("population", "method", "beta", "se")
missing_cols <- setdiff(required_cols, colnames(mr_results))
if (length(missing_cols) > 0) {
  stop(
    "Missing required column(s) in ",
    mr_results_file,
    ": ",
    paste(missing_cols, collapse = ", ")
  )
}

mr_results_ivw <- mr_results %>%
  filter(method == mr_estimator, population %in% populations) %>%
  mutate(
    population = as.character(population),
    population_name = unname(pop_names[population])
  ) %>%
  arrange(factor(population, levels = populations))

missing_populations <- setdiff(populations, mr_results_ivw$population)
if (length(missing_populations) > 0) {
  stop(
    "Missing ",
    mr_estimator,
    " MR result(s) for population(s): ",
    paste(missing_populations, collapse = ", ")
  )
}

duplicated_populations <- mr_results_ivw %>%
  count(population) %>%
  filter(n > 1) %>%
  pull(population)

if (length(duplicated_populations) > 0) {
  stop(
    "Duplicate ",
    mr_estimator,
    " MR result(s) found for population(s): ",
    paste(duplicated_populations, collapse = ", ")
  )
}


# ==================================
# REML random-effects meta-analysis #
# ==================================
run_reml_meta_analysis <- function(data) {
  meta_fit <- metagen(
    TE = beta,
    seTE = se,
    studlab = population_name,
    data = data,
    sm = "OR",
    common = FALSE,
    random = TRUE,
    method.tau = "REML"
  )

  tibble(
    n_populations = nrow(data),
    included_populations = paste(data$population, collapse = ";"),
    beta_random = meta_fit$TE.random,
    se_random = meta_fit$seTE.random,
    beta_per_doubling_random = meta_fit$TE.random * log(2),
    se_per_doubling_random = meta_fit$seTE.random * log(2),
    or_per_doubling_random = exp(meta_fit$TE.random * log(2)),
    or_lci95_per_doubling_random = exp(
      meta_fit$TE.random * log(2) - 1.96 * meta_fit$seTE.random * log(2)
    ),
    or_uci95_per_doubling_random = exp(
      meta_fit$TE.random * log(2) + 1.96 * meta_fit$seTE.random * log(2)
    ),
    pval_random = meta_fit$pval.random,
    Q_pval = meta_fit$pval.Q,
    I2 = meta_fit$I2,
    I2_pct = meta_fit$I2 * 100
  )
}


# ======================================
# Leave-one-ancestry-out meta-analysis #
# ======================================
all_ancestry_meta <- run_reml_meta_analysis(mr_results_ivw)
I2_all_ancestries <- all_ancestry_meta$I2

leave_one_out_results <- map_dfr(populations, function(excluded_pop) {
  included_data <- mr_results_ivw %>%
    filter(population != excluded_pop)

  run_reml_meta_analysis(included_data) %>%
    mutate(
      excluded_population = excluded_pop,
      excluded_population_name = unname(pop_names[excluded_pop]),
      I2_all_ancestries = I2_all_ancestries,
      I2_all_ancestries_pct = I2_all_ancestries * 100,
      I2_reduction = I2_all_ancestries - I2,
      I2_reduction_pct_point = I2_reduction * 100,
      .before = 1
    )
})

principal_contributor <- leave_one_out_results %>%
  slice_max(I2_reduction, n = 1, with_ties = FALSE) %>%
  transmute(
    principal_contributor = excluded_population,
    principal_contributor_name = excluded_population_name,
    I2_all_ancestries,
    I2_all_ancestries_pct,
    I2_after_excluding = I2,
    I2_after_excluding_pct = I2_pct,
    I2_reduction,
    I2_reduction_pct_point
  )


# =====
# Save
# =====
write_tsv(
  leave_one_out_results,
  file = leave_one_out_file
)

write_tsv(
  principal_contributor,
  file = principal_contributor_file
)
