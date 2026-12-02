# Step 2 MR, Steiger-filtered IVW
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
results_dir <- file.path(base_dir, "Step2MR", "Results", "SteigerFiltering")

# Create results subfolders
subfolders <- c("Data", "MR")

for (subfolder in subfolders) {
  dir.create(file.path(results_dir, subfolder), showWarnings = FALSE, recursive = TRUE)
}

# Exposure sample size: per-SNP N from the exposure data (column N)

outcome_ncase <- 122188
outcome_ncontrol <- 604640
outcome_n <- outcome_ncase + outcome_ncontrol


# Prevalence of PrCa
PrCa_prevalence_values <- 0.10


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
      mutate(Fstat = (beta.exposure / se.exposure)^2) %>%
      filter(mr_keep == TRUE)

  num_iv_before_filtering <- nrow(harmonised_dat)

  # Steiger-filtered IVW
  if (num_iv_before_filtering == 0) {

       # IV = 0: skip MR analysis
      message(exposure, ": skipped — no valid IVs available for MR.")

  } else if (num_iv_before_filtering >= 1) {

      # Create a copy of the data frame
      dat_temp <- harmonised_dat

      # Set the units and prevalence
      dat_temp$units.exposure <- "SD"
      dat_temp$units.outcome <- "log odds"
      dat_temp$prevalence.outcome <- PrCa_prevalence_values

      # Perform Steiger filtering
      dat_steiger <- steiger_filtering(dat_temp)

      # Save the Steiger filtering results
      dat_steiger_formatted <- dat_steiger %>%
          select(SNP, effect_allele.exposure, other_allele.exposure, effect_allele.outcome, other_allele.outcome,
              proxy.outcome, proxy_snp.outcome, proxy_effect_allele.outcome = proxy_a1.outcome, proxy_other_allele.outcome = proxy_a2.outcome,
              eaf.exposure, beta.exposure, se.exposure, pval.exposure,
              eaf.outcome, beta.outcome, se.outcome, pval.outcome,
              rsq.exposure, rsq.outcome, steiger_dir, steiger_pval, Fstat)

      write.table(dat_steiger_formatted,
                  file = file.path(results_dir, "Data",
                                  paste0(exposure, "_SteigerFilteringData.txt")),
                  sep='\t', quote=F, row.names=F)


      # MR using only SNPs with the correct direction of effect
      # ================================================
      # Perform MR only if at least one IV is available
      # - If IVs ≥ 2: run MR (IVW)
      # - If IVs = 1: run MR (Wald-ratio)
      # - If IVs = 0: skip MR analysis
      # ================================================
      dat_valid <- subset(dat_steiger, steiger_dir == TRUE)
      num_iv_after_filtering <- nrow(dat_valid)

      if (num_iv_after_filtering >= 2) {

          MR <- mr(dat_valid, method_list = "mr_ivw")
          OR <- generate_odds_ratios(MR)

          # Save the MR results
          OR_formatted <- OR %>%
              select(exposure, outcome, method, nsnp, beta = b, se, pval, lo_ci, up_ci, or, or_lci95, or_uci95)

          write.table(OR_formatted,
                      file = file.path(results_dir, "MR",
                                      paste0(exposure, "_SteigerFilteringMR.txt")),
                      sep='\t', quote=F, row.names=F)


      } else if (num_iv_after_filtering == 1) {

          MR <- mr(dat_valid, method_list = "mr_wald_ratio")
          OR <- generate_odds_ratios(MR)

          # Save the MR results
          OR_formatted <- OR %>%
              select(exposure, outcome, method, nsnp, beta = b, se, pval, lo_ci, up_ci, or, or_lci95, or_uci95)

          write.table(OR_formatted,
                      file = file.path(results_dir, "MR",
                                      paste0(exposure, "_SteigerFilteringMR.txt")),
                      sep='\t', quote=F, row.names=F)

      } else {
          # IV = 0: skip MR analysis
          message(exposure, ": skipped — no valid IVs available for MR.")

      }
  }
}
