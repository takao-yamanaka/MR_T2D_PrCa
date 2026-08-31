library(MRlap)
library(vroom)
library(tidyverse)

set.seed(0)

# =================================
# Variable and directory settings #
# =================================
exposure <- "PrCa"
outcome <- "T2D"

populations <- c("EUR", "EAS", "AFR", "AMR")

exposure_dir <- file.path("Sumstats", exposure, "Processed")
outcome_dir <- file.path("Sumstats", outcome, "Processed")

mr_results_dir <- "ReverseMR/Results"
mr_data_dir <- file.path(mr_results_dir, "Data")

mrlap_dir <- file.path(mr_results_dir, "MRlap")
ldsc_log_dir <- file.path(mrlap_dir, "LDSC_log")
mrlap_data_dir <- file.path(mrlap_dir, "Data")
mrlap_results_dir <- file.path(mrlap_dir, "Results")

dir.create(ldsc_log_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(mrlap_data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(mrlap_results_dir, showWarnings = FALSE, recursive = TRUE)


# --- Total samplesizes of exposure and outcome ---
exp_N <- list(
  EUR = 726828,
  EAS = 106599,
  AFR = 103424,
  AMR = 53167
)  # PrCa

out_N <- list(
  EUR = 1812017,
  EAS = 427504,
  AFR = 154160,
  AMR = 88743
)  # T2D


# --- Initialize empty data frames to store results ---
mr_results_df <- tibble(
  population = character(),
  m_IVs = integer(),
  beta = numeric(),
  se = numeric(),
  beta_per_doubling = numeric(),
  se_per_doubling = numeric(),
  or_per_doubling = numeric(),
  or_lci95_per_doubling = numeric(),
  or_uci95_per_doubling = numeric(),
  pval = numeric(),
  p_difference = numeric(),
  polygenicity = numeric(),
  perSNP_heritability = numeric()
)

ldsc_results_df <- tibble(
  population = character(),
  h2_exp = numeric(),
  h2_exp_se = numeric(),
  int_exp = numeric(),
  h2_out = numeric(),
  h2_out_se = numeric(),
  int_out = numeric(),
  gcov = numeric(),
  gcov_se = numeric(),
  rg = numeric(),
  int_crosstrait = numeric(),
  int_crosstrait_se = numeric()
)


# ===============
# Perform MRlap #
# ===============
for (pop in populations) {

    # Exposure data
    exp_gwas_file <- file.path(exposure_dir, paste0(pop, "_", exposure, "GWAS_processed.txt.gz"))
    exp_dat <- vroom(exp_gwas_file,
                        col_select = c(SNP, chr, pos, A1 = EA, A2 = NEA, beta, se))
    exp_dat$N <- exp_N[[pop]]

    # Outcome data
    out_gwas_file <- file.path(outcome_dir, paste0(pop, "_", outcome, "GWAS_processed.txt.gz"))
    out_dat <- vroom(out_gwas_file,
                        col_select = c(SNP, chr, pos, A1 = EA, A2 = NEA, beta, se))
    out_dat$N <- out_N[[pop]]


    # IVs used in MR
    harmonised_file <- file.path(mr_data_dir, paste0(pop, "_", exposure, "_", outcome, "_Data.txt"))
    harmonised_dat <- vroom(harmonised_file)
    MR_snps <- harmonised_dat[["SNP"]]

    # Perform MRlap
    MRlap_result <- MRlap(
        exposure = exp_dat,
        exposure_name = paste0(exposure, "_", pop),
        outcome = out_dat,
        outcome_name = paste0(outcome, "_", pop),
        ld = paste0("ReferenceData/1kg.v3_ldsc/", pop),
        hm3 = "ReferenceData/1kg.v3_ldsc/w_hm3.snplist",
        do_pruning = FALSE,
        user_SNPsToKeep = MR_snps,
        save_logfiles = TRUE)


    # Calcurate OR for corrected effects
    beta <- MRlap_result$MRcorrection$corrected_effect
    se <- MRlap_result$MRcorrection$corrected_effect_se
    beta_per_doubling <- beta * log(2)
    se_per_doubling <- se * log(2)
    or_per_doubling <- exp(beta_per_doubling)
    or_lci95_per_doubling <- exp(beta_per_doubling - 1.96 * se_per_doubling)
    or_uci95_per_doubling <- exp(beta_per_doubling + 1.96 * se_per_doubling)

    # Append MR results
    mr_results_df <- mr_results_df %>%
      add_row(
        population = pop,
        m_IVs = MRlap_result$MRcorrection$m_IVs,
        beta = beta,
        se = se,
        beta_per_doubling = beta_per_doubling,
        se_per_doubling = se_per_doubling,
        or_per_doubling = or_per_doubling,
        or_lci95_per_doubling = or_lci95_per_doubling,
        or_uci95_per_doubling = or_uci95_per_doubling,
        pval = MRlap_result$MRcorrection$corrected_effect_p,
        p_difference = MRlap_result$MRcorrection$p_difference,
        polygenicity = MRlap_result$GeneticArchitecture$polygenicity,
        perSNP_heritability = MRlap_result$GeneticArchitecture$perSNP_heritability
      )

    # Append LDSC results
    ldsc_results_df <- ldsc_results_df %>%
      add_row(
        population = pop,
        h2_exp = MRlap_result$LDSC$h2_exp,
        h2_exp_se = MRlap_result$LDSC$h2_exp_se,
        int_exp = MRlap_result$LDSC$int_exp,
        h2_out = MRlap_result$LDSC$h2_out,
        h2_out_se = MRlap_result$LDSC$h2_out_se,
        int_out = MRlap_result$LDSC$int_out,
        gcov = MRlap_result$LDSC$gcov,
        gcov_se = MRlap_result$LDSC$gcov_se,
        rg = MRlap_result$LDSC$rg,
        int_crosstrait = MRlap_result$LDSC$int_crosstrait,
        int_crosstrait_se = MRlap_result$LDSC$int_crosstrait_se
      )


    write_tsv(MRlap_result$harmonised_mr_data, file.path(mrlap_data_dir, paste0(pop, "_MRlap_Data.tsv")))
    file.rename(from = paste0(exposure, "_", pop, "_munge.log"), to = file.path(ldsc_log_dir, paste0(exposure, "_", pop, "_munge.log")))
    file.rename(from = paste0(outcome, "_", pop, "_munge.log"), to = file.path(ldsc_log_dir, paste0(outcome, "_", pop, "_munge.log")))
    file.rename(from = paste0(exposure, "_", pop, ".sumstats.gz_", outcome, "_", pop, ".sumstats.gz_ldsc.log"), to = file.path(ldsc_log_dir, paste0(pop, "_LDSC.log")))

}



write_tsv(mr_results_df, file.path(mrlap_results_dir, "all_populations_mr_results.tsv"))
write_tsv(ldsc_results_df, file.path(mrlap_results_dir, "all_populations_ldsc_results.tsv"))
