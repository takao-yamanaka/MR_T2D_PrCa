library(MVMR)
library(tidyverse)
library(magrittr)
library(vroom)

# --- Settings ---
populations <- c("EUR", "EAS", "AFR", "AMR")
mvmr_dir <- "MVMR_BMI_adjusted"
data_dir <- file.path(mvmr_dir, "Data")
results_dir <- file.path(mvmr_dir, "Results")

dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)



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

    # --- 2. Sensitivity Analyses ---
    ivw_res <- ivw_mvmr(mvmr_input)
    ivw_df <- tibble(
        Exposure = exposure_names,
        beta = ivw_res[, "Estimate"],
        se = ivw_res[, "Std. Error"],
        pval = ivw_res[, "Pr(>|t|)"]
    )
        
    s_res <- strength_mvmr(mvmr_input)
    q_res <- pleiotropy_mvmr(mvmr_input)

    mvmr_df <- ivw_df %>%
        mutate(
            nsnp = c(n_T2D_IVs, n_BMI_IVs),
            Fstat = c(s_res$exposure1, s_res$exposure2),
            Q = q_res$Qstat,
            Q_df = n_IVs - nrow(ivw_df),
            Q_pval = q_res$Qpval,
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
            pval, Fstat, Q, Q_df, Q_pval, I2
        ) %>%
        mutate(Population = pop, .before = 1)
        
    all_populations_results <- c(all_populations_results, list(mvmr_df))
}

# --- 3. Combine and Save All Results ---
final_results_df <- bind_rows(all_populations_results)

final_results_filepath <- file.path(results_dir, "MVMR_IVW_Results.txt")
write_tsv(final_results_df, final_results_filepath)
