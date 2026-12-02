# =========================================================
# MRlap: correction for sample overlap (and weak-instrument bias and winner's curse).
# MRlap effects are on its standardised observed scale (Z / sqrt(N), SD/SD), so the observed (uncorrected) and
# corrected effects are saved as they are, without conversion to ORs.
# =========================================================
library(MRlap)
library(vroom)
library(tidyverse)

set.seed(0)

# =================================
# Variable and directory settings #
# =================================
exposure <- "T2D"
outcome <- "PrCa"

populations <- c("EUR", "EAS", "AFR", "AMR")

root_dir <- normalizePath(".")
exposure_dir <- file.path(root_dir, "Sumstats", exposure, "Processed")
outcome_dir <- file.path(root_dir, "Sumstats", outcome, "Processed")

mr_results_dir <- file.path(root_dir, "01_MR/Results")
mr_data_dir <- file.path(mr_results_dir, "Data")

mrlap_dir <- file.path(mr_results_dir, "MRlap")
ldsc_log_dir <- file.path(mrlap_dir, "LDSC_log")
mrlap_data_dir <- file.path(mrlap_dir, "Data")
mrlap_results_dir <- file.path(mrlap_dir, "Results")
work_dir <- file.path(mrlap_dir, "work")  # MRlap writes temporary files to the working directory

for (d in c(ldsc_log_dir, mrlap_data_dir, mrlap_results_dir, work_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

ld_dir <- file.path(root_dir, "ReferenceData/1kg.v3_ldsc")


# --- Total samplesizes of exposure and outcome (cases + controls) ---
exp_N <- list(
  EUR = 1812017,
  EAS = 427504,
  AFR = 154160,
  AMR = 88743
)  # T2D

out_N <- list(
  EUR = 726828,
  EAS = 106599,
  AFR = 103424,
  AMR = 53167
)  # PrCa


mr_results_df <- tibble()
ldsc_results_df <- tibble()


# ===============
# Perform MRlap #
# ===============
for (pop in populations) {

    # Exposure data
    exp_gwas_file <- file.path(exposure_dir, paste0(pop, "_", exposure, "GWAS_processed.txt.gz"))
    exp_dat <- vroom(exp_gwas_file,
                        col_select = c(SNP, chr, pos, A1 = EA, A2 = NEA, beta, se, N))
    exp_dat$N <- exp_N[[pop]]

    # Outcome data
    out_gwas_file <- file.path(outcome_dir, paste0(pop, "_", outcome, "GWAS_processed.txt.gz"))
    out_dat <- vroom(out_gwas_file,
                        col_select = c(SNP, chr, pos, A1 = EA, A2 = NEA, beta, se, N))
    out_dat$N <- out_N[[pop]]


    # IVs used in MR
    harmonised_file <- file.path(mr_data_dir, paste0(pop, "_", exposure, "_", outcome, "_Data.txt"))
    harmonised_dat <- vroom(harmonised_file)
    MR_snps <- harmonised_dat[["SNP"]]

    # Perform MRlap
    setwd(work_dir)
    MRlap_result <- MRlap(
        exposure = exp_dat,
        exposure_name = paste0(exposure, "_", pop),
        outcome = out_dat,
        outcome_name = paste0(outcome, "_", pop),
        ld = file.path(ld_dir, pop),
        hm3 = file.path(ld_dir, "w_hm3.snplist"),
        do_pruning = FALSE,
        user_SNPsToKeep = MR_snps,
        save_logfiles = TRUE)
    setwd(root_dir)

    # Observed (uncorrected) and corrected effects, SD/SD
    res <- MRlap_result$MRcorrection
    mr_results_df <- bind_rows(mr_results_df, tibble(
        population          = pop,
        m_IVs               = res$m_IVs,
        observed_beta       = res$observed_effect,
        observed_se         = res$observed_effect_se,
        observed_pval       = res$observed_effect_p,
        corrected_beta      = res$corrected_effect,
        corrected_se        = res$corrected_effect_se,
        corrected_pval      = res$corrected_effect_p,
        test_difference     = res$test_difference,
        p_difference        = res$p_difference,
        egger_b             = res$egger_b,
        egger_se            = res$egger_se,
        egger_intercept_p   = res$egger_intercept_p,
        polygenicity        = MRlap_result$GeneticArchitecture$polygenicity,
        perSNP_heritability = MRlap_result$GeneticArchitecture$perSNP_heritability
    ))

    ldsc_results_df <- bind_rows(ldsc_results_df,
                                 as_tibble(c(population = pop, MRlap_result$LDSC)))


    write_tsv(MRlap_result$harmonised_mr_data, file.path(mrlap_data_dir, paste0(pop, "_MRlap_Data.tsv")))
    file.rename(from = file.path(work_dir, paste0(exposure, "_", pop, "_munge.log")), to = file.path(ldsc_log_dir, paste0(exposure, "_", pop, "_munge.log")))
    file.rename(from = file.path(work_dir, paste0(outcome, "_", pop, "_munge.log")), to = file.path(ldsc_log_dir, paste0(outcome, "_", pop, "_munge.log")))
    file.rename(from = file.path(work_dir, paste0(exposure, "_", pop, ".sumstats.gz_", outcome, "_", pop, ".sumstats.gz_ldsc.log")), to = file.path(ldsc_log_dir, paste0(pop, "_LDSC.log")))

}

unlink(work_dir, recursive = TRUE)

write_tsv(mr_results_df, file.path(mrlap_results_dir, "all_populations_mr_results.tsv"))
write_tsv(ldsc_results_df, file.path(mrlap_results_dir, "all_populations_ldsc_results.tsv"))
