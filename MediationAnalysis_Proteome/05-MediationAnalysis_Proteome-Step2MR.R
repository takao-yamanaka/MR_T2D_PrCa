library(TwoSampleMR)
library(vroom)
library(dplyr)
library(magrittr)

# =================================
# Variable and directory settings #
# =================================
outcome <- "PrCa"

# MR base directories
Step2MR_dirs <- list(
  deCODE  = "MediationAnalysis_Proteome/deCODE/Step2MR",
  UKBPPP  = "MediationAnalysis_Proteome/UKBPPP/Step2MR",
  Fenland = "MediationAnalysis_Proteome/Fenland/Step2MR"
)

# Construct subdirectories for each cohort
outcome_dirs <- lapply(Step2MR_dirs, function(base_dir) {
  file.path(base_dir, "OutcomeData") 
})

results_dirs <- lapply(Step2MR_dirs, function(base_dir) {
  file.path(base_dir, "Results") 
})

# Create results subfolders for each cohort
subfolders <- c("Data", "MR", "Hetero", "Pleio", "Steiger")

for (results_dir in results_dirs) { 
  for (subfolder in subfolders) {
    dir.create(file.path(results_dir, subfolder), showWarnings = FALSE, recursive = TRUE)
  }
}

# Samplesize of each cohort
exposure_n <- c(
  deCODE = 35559,
  UKBPPP = 54219,
  Fenland = 10708
)

outcome_ncase <- 122188
outcome_ncontrol <- 604640
outcome_n <- outcome_ncase + outcome_ncontrol


# =====================================
# Perform MR analysis for each cohort #
# =====================================
# Create list of outcome files for each cohort
outcome_files_list <- lapply(outcome_dirs, function(dir) {
  list.files(dir, full.names = TRUE, pattern = "OutcomeData_withProxy")
})


# Run MR for each cohort
for (cohort in names(outcome_files_list)) {

  outcome_files <- outcome_files_list[[cohort]]
  
  for (outcome_file in outcome_files) {
    
    exposure <- sub("PrCa_OutcomeData_withProxy_(.*)_IVs\\.txt", "\\1", basename(outcome_file)) # Protein code
    exposure_file <- paste0("MediationAnalysis_Proteome/", cohort, "/Proteome_ExposureData/", exposure, "_ExposureData.txt")
    
    # Read exposure data
    exposure_dat <- read_exposure_data(filename = exposure_file,
                                       sep = "\t",
                                       snp_col = "SNP",
                                       beta_col = "beta",
                                       se_col = "se",
                                       effect_allele_col = "EA",
                                       other_allele_col = "NEA",
                                       eaf_col = "EAF",
                                       pval_col = "MLOG10P",
                                       log_pval = TRUE)
    
    exposure_dat$exposure <- exposure
    exposure_dat$id.exposure <- exposure
    exposure_dat$samplesize.exposure <- exposure_n[[cohort]]
    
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
    # - If IVs ≥ 2: run MR (IVW, Egger(IVs ≥ 3)), Weighted-median), heterogeneity test, and Egger-intercept (only if IVs ≥ 3) #
    # - If IVs = 1: run MR (Wald-ratio) only                                                                                  #
    # - If IVs = 0: skip this outcome                                                                                         #
    # =========================================================================================================================
    num_iv <- nrow(harmonised_formatted)
    
    if (num_iv >= 2) {
    
      # Save the harmonised data of IVs used in MR analysis
      write.table(harmonised_formatted, 
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("Data/", exposure, "_Data.txt")), 
                  sep='\t', quote=F, row.names=F)
  
  
      # Perform MR analysis
      MR <- mr(harmonised_dat, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median") )     
      OR <- generate_odds_ratios(MR)
  
      # Save MR results
      OR_formatted <- OR %>%
        select(exposure, outcome, method, nsnp, beta = b, se, pval, lo_ci, up_ci, or, or_lci95, or_uci95)
  
      write.table(OR_formatted, 
                  file = file.path(results_dirs[[cohort]], 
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
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("Hetero/", exposure, "_Hetero.txt")), 
                  sep='\t', quote=F, row.names=F)
  
  
      # Pleiotropy test (MR-Egger intercept p-value)
      pleio <- mr_pleiotropy_test(harmonised_dat)
  
      # Save pleiotropy test results
      pleio_formatted <- pleio %>%
        select(exposure, outcome, egger_intercept, se, pval)
  
      write.table(pleio_formatted, 
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("Pleio/", exposure, "_Pleio.txt")), 
                  sep='\t', quote=F, row.names=F)


      # MR Steiger directionality test 
      steiger <- directionality_test(harmonised_dat)

      # Save MR Steiger results
      steiger_formatted <- steiger %>%
        select(exposure, outcome, snp_r2.exposure, snp_r2.outcome, correct_causal_direction, steiger_pval)
  
      write.table(steiger_formatted, 
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("Steiger/", exposure, "_Steiger.txt")), 
                  sep='\t', quote=F, row.names=F)


  
    } else if (num_iv == 1) {

      # Save the harmonised data of IVs used in MR analysis
      write.table(harmonised_formatted, 
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("Data/", exposure, "_Data.txt")), 
                  sep='\t', quote=F, row.names=F)
      
      
      # Perform MR analysis
      MR <- mr(harmonised_dat, method_list = "mr_wald_ratio")     
      OR <- generate_odds_ratios(MR)
      
      # Save MR results
      OR_formatted <- OR %>%
        select(exposure, outcome, method, nsnp, beta = b, se, pval, lo_ci, up_ci, or, or_lci95, or_uci95)
      
      write.table(OR_formatted, 
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("MR/", exposure, "_MR.txt")), 
                  sep='\t', quote=F, row.names=F)  


      # MR Steiger directionality test 
      steiger <- directionality_test(harmonised_dat)

      # Save MR Steiger results
      steiger_formatted <- steiger %>%
        select(exposure, outcome, snp_r2.exposure, snp_r2.outcome, correct_causal_direction, steiger_pval)
  
      write.table(steiger_formatted, 
                  file = file.path(results_dirs[[cohort]], 
                                   paste0("Steiger/", exposure, "_Steiger.txt")), 
                  sep='\t', quote=F, row.names=F)
    
      
    } else {
      # IV = 0: skip this outcome
      message(exposure, ": skipped — no valid IVs available for MR.")
      
    }
  }    
}