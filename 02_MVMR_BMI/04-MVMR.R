library(MVMR)
library(tidyverse)
library(magrittr)
library(vroom)

# ==============================================================================
# IVW multivariable MR: T2D + BMI -> PrCa
#
# The T2D and BMI GWAS share participants, so the SNP-T2D and SNP-BMI
# estimates have correlated errors. The SNP-specific covariance matrices are
# built with MVMR::phenocov_mvmr() from lambda, the error correlation estimated
# from the GWAS summary statistics in 03
# (<mvmr_dir>/Results/T2D_BMI_Lambda.txt). They are used for the conditional
# F-statistics and for the Q-statistic. The IVW estimates use first-order
# weights (1/se_PrCa^2), so lambda does not change them.
#
# Usage: Rscript 02_MVMR_BMI/04-MVMR.R [mvmr_dir]
#        (mvmr_dir defaults to "02_MVMR_BMI")
# ==============================================================================

# --- Settings ---
args <- commandArgs(trailingOnly = TRUE)
mvmr_dir <- if (length(args) >= 1) args[1] else "02_MVMR_BMI"

populations <- c("EUR", "EAS", "AFR", "AMR")
data_dir <- file.path(mvmr_dir, "Data")
results_dir <- file.path(mvmr_dir, "Results")

dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

lambda_df <- vroom(file.path(results_dir, "T2D_BMI_Lambda.txt"), show_col_types = FALSE)


# List to store results from ALL populations for the final combined file
all_populations_results <- list()

log2_val <- log(2)

# --- Main Loop ---
for (pop in populations) {

    # --- 1. Load and Harmonise Data ---
    exposure_file <- file.path(mvmr_dir, "ExposureData", paste0(pop, "_ExposureData.txt"))
    outcome_file <- file.path(mvmr_dir, "OutcomeData", paste0("PrCa_OutcomeData_withProxy_", pop, "_MVMR_IVs.txt"))

    exposure_dat <- vroom(
        exposure_file,
        col_types = c(EA_MVMR = "c", NEA_MVMR = "c"),
        show_col_types = FALSE
    )

    outcome_dat <- vroom(
        outcome_file,
        col_select = c(SNP, effect_allele.outcome, other_allele.outcome, beta.outcome, se.outcome),
        col_types = c(effect_allele.outcome = "c", other_allele.outcome = "c"),
        show_col_types = FALSE
    ) %>%
        rename(
            EA_PrCa = effect_allele.outcome,
            NEA_PrCa = other_allele.outcome,
            beta_PrCa = beta.outcome,
            se_PrCa = se.outcome
        )

    mvmr_dat <- inner_join(
        exposure_dat, outcome_dat,
        by = c("SNP", "EA_MVMR" = "EA_PrCa", "NEA_MVMR" = "NEA_PrCa")
    )

    n_IVs <- nrow(mvmr_dat)
    n_T2D_IVs <- nrow(mvmr_dat %>% filter(exposure == "T2D"))
    n_BMI_IVs <- nrow(mvmr_dat %>% filter(exposure == "BMI"))

    # --- Save harmonised data ---
    harmonised_filepath <- file.path(data_dir, paste0(pop, "_MVMR_Data.txt"))
    write_tsv(mvmr_dat, harmonised_filepath)

    # --- Prepare data for MVMR ---
    exposure_names <- c("T2D", "BMI")
    BXGs <- mvmr_dat[, c("beta_T2D", "beta_BMI")]
    seBXGs <- mvmr_dat[, c("se_T2D", "se_BMI")]

    mvmr_input <- format_mvmr(
        BXGs = BXGs,
        BYG = mvmr_dat$beta_PrCa,
        seBXGs = seBXGs,
        seBYG = mvmr_dat$se_PrCa,
        RSID = mvmr_dat$SNP
    )

    # --- SNP-specific covariance matrices from the estimated lambda ---
    lambda <- lambda_df$lambda[lambda_df$Population == pop]
    if (length(lambda) != 1 || !is.finite(lambda)) {
        stop("lambda for ", pop, " not found in T2D_BMI_Lambda.txt")
    }
    pcor <- matrix(
        c(1, lambda,
          lambda, 1),
        nrow = 2,
        dimnames = list(exposure_names, exposure_names)
    )
    Xcovmat <- phenocov_mvmr(pcor, as.matrix(seBXGs))

    # --- 2. MVMR ---
    # gencov is not used by ivw_mvmr() (first-order weights); it is passed only
    # to suppress the package's "covariance fixed at 0" warning
    ivw_res <- ivw_mvmr(mvmr_input, gencov = Xcovmat)
    ivw_df <- tibble(
        Exposure = exposure_names,
        beta = ivw_res[, "Estimate"],
        se = ivw_res[, "Std. Error"],
        pval = ivw_res[, "Pr(>|t|)"]
    )

    # Conditional F-statistics and Q-statistic using the lambda-based covariance
    s_res <- strength_mvmr(mvmr_input, gencov = Xcovmat)
    q_res <- pleiotropy_mvmr(mvmr_input, gencov = Xcovmat)

    mvmr_df <- ivw_df %>%
        mutate(
            nsnp = c(n_T2D_IVs, n_BMI_IVs),
            lambda = lambda,
            Fstat = c(s_res$exposure1, s_res$exposure2),
            Q = q_res$Qstat,
            Q_df = n_IVs - nrow(ivw_df),
            # pleiotropy_mvmr() computes its P value with n - K - 1 df; recompute
            # it with n - K df so that it matches Q_df (K = 2 exposures, no intercept)
            Q_pval = pchisq(Q, df = Q_df, lower.tail = FALSE),
            I2 = pmax(0, (Q - Q_df) / Q),

            # Convert the T2D effect only to per doubling of odds
            or = exp(beta),
            or_lci95 = exp(beta - 1.96 * se),
            or_uci95 = exp(beta + 1.96 * se),

            beta_per_doubling = if_else(Exposure == "T2D", beta * log2_val, NA_real_),
            se_per_doubling   = if_else(Exposure == "T2D", se * log2_val, NA_real_),
            or_per_doubling   = if_else(Exposure == "T2D", exp(beta_per_doubling), NA_real_),
            or_lci95_per_doubling = if_else(
                Exposure == "T2D",
                exp(beta_per_doubling - 1.96 * se_per_doubling),
                NA_real_
            ),
            or_uci95_per_doubling = if_else(
                Exposure == "T2D",
                exp(beta_per_doubling + 1.96 * se_per_doubling),
                NA_real_
            )
        ) %>%
        select(
            Exposure, nsnp,
            beta, se, or, or_lci95, or_uci95,
            beta_per_doubling, se_per_doubling,
            or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling,
            pval, lambda, Fstat, Q, Q_df, Q_pval, I2
        ) %>%
        mutate(Population = pop, .before = 1)

    all_populations_results <- c(all_populations_results, list(mvmr_df))
}

# --- 3. Combine and Save All Results ---
final_results_df <- bind_rows(all_populations_results)

final_results_filepath <- file.path(results_dir, "MVMR_IVW_Results.txt")
write_tsv(final_results_df, final_results_filepath)
