# Step 1 MR, Steiger-filtered IVW
library(TwoSampleMR)
library(vroom)
library(dplyr)
library(magrittr)

# =================================
# Variable and directory settings #
# =================================
exposure <- "T2D"

# Exposure file
exposure_file <- "01_MR/ExposureData/EUR_T2D_ExposureData.txt"

# MR base directory
base_dir <- Sys.getenv("MR_BASE", "10_TwoStepMR_Proteins")

# Optional chunking for parallel runs: Rscript <script> <chunk_index> <n_chunks>
chunk_args <- commandArgs(trailingOnly = TRUE)
select_chunk <- function(files) {
  if (length(chunk_args) != 2) return(files)
  files[(seq_along(files) - 1L) %% as.integer(chunk_args[2]) == as.integer(chunk_args[1])]
}

# Input and output directories
outcome_dir <- file.path(base_dir, "Step1MR", "OutcomeData")
results_dir <- file.path(base_dir, "Step1MR", "Results", "SteigerFiltering")

# Create results subfolders
subfolders <- c("Data", "MR")

for (subfolder in subfolders) {
  dir.create(file.path(results_dir, subfolder), showWarnings = FALSE, recursive = TRUE)
}


# Samplesize of each GWAS
exposure_ncase <- 242283
exposure_ncontrol <- 1569734
exposure_n <- exposure_ncase + exposure_ncontrol

# Outcome sample size: per-SNP N in samplesize.outcome (added by 02b)


# Prevalence of T2D
T2D_prevalence_values <- 0.10


# For binary exposures, convert MR estimates to represent the change
# in the outcome per doubling of the exposure odds.
add_odds_ratios_per_doubling <- function(dt){
  dt$or <- exp(dt$b)
  dt$or_lci95 <- exp(dt$b - 1.96 * dt$se)
  dt$or_uci95 <- exp(dt$b + 1.96 * dt$se)
  dt$beta_per_doubling <- dt$b * log(2)
  dt$se_per_doubling <- dt$se * log(2)
  dt$or_per_doubling <- exp(dt$beta_per_doubling)
  dt$or_lci95_per_doubling <- exp(dt$beta_per_doubling - 1.96 * dt$se_per_doubling)
  dt$or_uci95_per_doubling <- exp(dt$beta_per_doubling + 1.96 * dt$se_per_doubling)
  return(dt)
}


# =====================
# Perform MR analysis #
# =====================
# Read exposure data
exposure_dat <- read_exposure_data(filename = exposure_file,
                                   sep = "\t",
                                   snp_col = "SNP",
                                   beta_col = "beta",
                                   se_col = "se",
                                   effect_allele_col = "EA",
                                   other_allele_col = "NEA",
                                   eaf_col = "EAF",
                                   pval_col = "pval")

exposure_dat$exposure <- exposure
exposure_dat$id.exposure <- exposure
exposure_dat$ncase.exposure <- exposure_ncase
exposure_dat$ncontrol.exposure <- exposure_ncontrol
exposure_dat$samplesize.exposure <- exposure_n


# Outcome files (one chunk of them when run in parallel)
outcome_files <- select_chunk(list.files(outcome_dir, full.names = TRUE, pattern = "Outcome_withProxy"))

for (outcome_file in outcome_files) {

  outcome <- sub("_Outcome_withProxy.*", "", basename(outcome_file))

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

  if (nrow(outcome_dat) == 0) next
  outcome_dat$outcome <- outcome
  outcome_dat$id.outcome <- outcome
  if (!"samplesize.outcome" %in% colnames(outcome_dat)) stop("samplesize.outcome is missing in ", outcome_file)


  # Harmonise data
  harmonised_dat <- harmonise_data(exposure_dat, outcome_dat) %>%
      mutate(Fstat = (beta.exposure / se.exposure)^2) %>%
      filter(mr_keep == TRUE)


  # Steiger-filtered IVW
  # Create a copy of the data frame
  dat_temp <- harmonised_dat

  # Set the units and prevalence
  dat_temp$units.exposure <- "log odds"
  dat_temp$units.outcome <- "SD"
  dat_temp$prevalence.exposure <- T2D_prevalence_values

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
                              paste0(outcome, "_SteigerFilteringData.txt")),
              sep='\t', quote=F, row.names=F)


  # MR using only SNPs with the correct direction of effect
  dat_valid <- subset(dat_steiger, steiger_dir == TRUE)
  MR <- mr(dat_valid, method_list = "mr_ivw")
  OR <- add_odds_ratios_per_doubling(MR)

  # Save the MR results
  OR_formatted <- OR %>%
      select(exposure, outcome, method, nsnp,
              beta = b, se, beta_per_doubling, se_per_doubling,
              or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)

  write.table(OR_formatted,
              file = file.path(results_dir, "MR",
                              paste0(outcome, "_SteigerFilteringMR.txt")),
              sep='\t', quote=F, row.names=F)


}
