# Step 2 MR (protein -> PrCa)
library(TwoSampleMR)
library(vroom)
library(dplyr)
library(magrittr)

# =================================
# Variable and directory settings #
# =================================
outcome <- "PrCa"

# MR base directory
base_dir <- Sys.getenv("MR_BASE", "10_TwoStepMR_Proteins")

# Optional chunking for parallel runs: Rscript <script> <chunk_index> <n_chunks>
chunk_args <- commandArgs(trailingOnly = TRUE)
select_chunk <- function(files) {
  if (length(chunk_args) != 2) return(files)
  files[(seq_along(files) - 1L) %% as.integer(chunk_args[2]) == as.integer(chunk_args[1])]
}

# Input and output directories
outcome_dir <- file.path(base_dir, "Step2MR", "OutcomeData")
results_dir <- file.path(base_dir, "Step2MR", "Results")

# Create results subfolders
subfolders <- c("Data", "MR", "Hetero", "Pleio")

for (subfolder in subfolders) {
  dir.create(file.path(results_dir, subfolder), showWarnings = FALSE, recursive = TRUE)
}

# Exposure sample size: per-SNP N from the exposure data (column N)

outcome_ncase <- 122188
outcome_ncontrol <- 604640
outcome_n <- outcome_ncase + outcome_ncontrol


# =====================
# Perform MR analysis #
# =====================
# Outcome files (one chunk of them when run in parallel)
outcome_files <- select_chunk(list.files(outcome_dir, full.names = TRUE, pattern = "OutcomeData_withProxy"))

for (outcome_file in outcome_files) {

  exposure <- sub("PrCa_OutcomeData_withProxy_(.*)_IVs\\.txt", "\\1", basename(outcome_file))
  exposure_file <- file.path(base_dir, "ExposureData", paste0(exposure, "_ExposureData.txt"))
  if (!file.exists(exposure_file) || length(readLines(exposure_file, n = 2)) < 2) next  # no IV data

  # Read exposure data
  exposure_dat <- read_exposure_data(filename = exposure_file,
                                     sep = "\t",
                                     snp_col = "SNP",
                                     beta_col = "beta",
                                     se_col = "se",
                                     effect_allele_col = "EA",
                                     other_allele_col = "NEA",
                                     eaf_col = "EAF",
                                     samplesize_col = "N",
                                     pval_col = "MLOG10P",
                                     log_pval = TRUE)

  exposure_dat$exposure <- exposure
  exposure_dat$id.exposure <- exposure

  # Read outcome data
  outcome_dat <- vroom(outcome_file,
                       col_types = cols(
                         effect_allele.outcome = col_character(),
                         other_allele.outcome = col_character(),
                         proxy_snp.outcome = col_character(),
                         target_a1.outcome = col_character(),
                         target_a2.outcome = col_character(),
                         proxy_a1.outcome = col_character(),
                         proxy_a2.outcome = col_character(),
                         proxy_r2.outcome = col_double()
                       ))

  outcome_dat$outcome <- outcome
  outcome_dat$id.outcome <- outcome
  outcome_dat$ncase.outcome <- outcome_ncase
  outcome_dat$ncontrol.outcome <- outcome_ncontrol
  outcome_dat$samplesize.outcome <- outcome_n

  # Harmonise data
  harmonised_dat <- harmonise_data(exposure_dat, outcome_dat) %>%
      mutate(Fstat = (beta.exposure / se.exposure)^2)

  harmonised_formatted <- harmonised_dat %>%
    filter(mr_keep == TRUE) %>%
    select(SNP, effect_allele.exposure, other_allele.exposure, effect_allele.outcome, other_allele.outcome,
            proxy.outcome, proxy_snp.outcome, proxy_effect_allele.outcome = proxy_a1.outcome, proxy_other_allele.outcome = proxy_a2.outcome,
            eaf.exposure, beta.exposure, se.exposure, pval.exposure,
            eaf.outcome, beta.outcome, se.outcome, pval.outcome, Fstat)


  # =========================================================================================================================
  # Perform MR only if at least one IV is available                                                                         #
  # - If IVs ≥ 2: run MR (IVW), heterogeneity test, and MR-Egger intercept test (only if IVs ≥ 3)                           #
  # - If IVs = 1: run MR (Wald-ratio) only                                                                                  #
  # - If IVs = 0: skip this outcome                                                                                         #
  # =========================================================================================================================
  num_iv <- nrow(harmonised_formatted)

  if (num_iv >= 2) {

    # Save the harmonised data of IVs used in MR analysis
    write.table(harmonised_formatted,
                file = file.path(results_dir,
                                 paste0("Data/", exposure, "_Data.txt")),
                sep='\t', quote=F, row.names=F)


    # Perform MR analysis
    MR <- mr(harmonised_dat, method_list=c("mr_ivw") )
    OR <- generate_odds_ratios(MR)

    # Save MR results
    OR_formatted <- OR %>%
      select(exposure, outcome, method, nsnp, beta = b, se, pval, lo_ci, up_ci, or, or_lci95, or_uci95)

    write.table(OR_formatted,
                file = file.path(results_dir,
                                 paste0("MR/", exposure, "_MR.txt")),
                sep='\t', quote=F, row.names=F)


    # Cochran's Q test
    het <- mr_heterogeneity(harmonised_dat)

    # Add I-squared column
    het %<>% mutate(isquared = case_when(
      (Q-Q_df)/Q >= 0 ~ (Q-Q_df)/Q,
      (Q-Q_df)/Q < 0 ~ 0))

    # Save heterogeneity test results
    het_formatted <- het %>%
      select(exposure, outcome, method, Q, Q_df, Q_pval, isquared)

    write.table(het_formatted,
                file = file.path(results_dir,
                                 paste0("Hetero/", exposure, "_Hetero.txt")),
                sep='\t', quote=F, row.names=F)


    # Pleiotropy test (MR-Egger intercept p-value)
    pleio <- mr_pleiotropy_test(harmonised_dat)

    # Save pleiotropy test results
    pleio_formatted <- pleio %>%
      select(exposure, outcome, egger_intercept, se, pval)

    write.table(pleio_formatted,
                file = file.path(results_dir,
                                 paste0("Pleio/", exposure, "_Pleio.txt")),
                sep='\t', quote=F, row.names=F)


  } else if (num_iv == 1) {

    # Save the harmonised data of IVs used in MR analysis
    write.table(harmonised_formatted,
                file = file.path(results_dir,
                                 paste0("Data/", exposure, "_Data.txt")),
                sep='\t', quote=F, row.names=F)


    # Perform MR analysis
    MR <- mr(harmonised_dat, method_list = "mr_wald_ratio")
    OR <- generate_odds_ratios(MR)

    # Save MR results
    OR_formatted <- OR %>%
      select(exposure, outcome, method, nsnp, beta = b, se, pval, lo_ci, up_ci, or, or_lci95, or_uci95)

    write.table(OR_formatted,
                file = file.path(results_dir,
                                 paste0("MR/", exposure, "_MR.txt")),
                sep='\t', quote=F, row.names=F)


  } else {
    # IV = 0: skip this outcome
    message(exposure, ": skipped — no valid IVs available for MR.")

  }
}
