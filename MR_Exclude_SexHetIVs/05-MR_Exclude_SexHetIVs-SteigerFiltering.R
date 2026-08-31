library(TwoSampleMR)
library(vroom)
library(dplyr)
library(magrittr)

set.seed(0)


# Variable and directory settings
exposure <- "T2D"
outcome <- "PrCa"
populations <- c("EUR", "EAS")

exposure_dir <- "MR/ExposureData/"
outcome_dir <- "MR/OutcomeData/"

analysis_dir <- "MR_Exclude_SexHetIVs"
sex_het_IVs_dir <- file.path(analysis_dir, "SexHetIVs")
results_dir <- file.path(analysis_dir, "Results")
steiger_filtering_dir <- file.path(results_dir, "SteigerFiltering")
subdirs <- c("Data", "MR")

for (subd in subdirs) {
  dir.create(file.path(steiger_filtering_dir, subd), recursive = TRUE, showWarnings = FALSE)
}


# Prevalence of T2D & PrCa (Sensitivity analyses: 5,10,15%)
T2D_prevalence_values <- c(0.05, 0.10, 0.15)
PrCa_prevalence_values <- c(0.05, 0.10, 0.15)


# Number of cases and controls for T2D and PrCa
T2D_N <- list(
  EUR = list(case = 242283, control = 1569734),
  EAS = list(case = 88109,  control = 339395)
)

PrCa_N <- list(
  EUR = list(case = 122188, control = 604640),
  EAS = list(case = 10809,  control = 95790)
)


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

# ============
# Perform MR #
# ============
sensitivity_results <- data.frame()

for (pop in populations) {

  sex_het_IVs_file <- file.path(sex_het_IVs_dir, paste0(pop, "_SexHetIVs.txt"))
  sex_het_IVs <- vroom(sex_het_IVs_file)

  exposure_file <- paste0(exposure_dir, pop, "_", exposure, "_ExposureData.txt")
  outcome_file  <- paste0(outcome_dir, outcome, "_OutcomeData_withProxy_", pop, "_", exposure, "IVs.txt")
  
  # Exposure data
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
  exposure_dat$ncase.exposure <- T2D_N[[pop]]$case
  exposure_dat$ncontrol.exposure <- T2D_N[[pop]]$control
  exposure_dat$samplesize.exposure <- T2D_N[[pop]]$case + T2D_N[[pop]]$control
  
  
  # Outcome data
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
  outcome_dat$ncase.outcome <- PrCa_N[[pop]]$case
  outcome_dat$ncontrol.outcome <- PrCa_N[[pop]]$control
  outcome_dat$samplesize.outcome <- PrCa_N[[pop]]$case + PrCa_N[[pop]]$control
  
  # Harmonise data
  harmonised_dat <- harmonise_data(exposure_dat, outcome_dat) %>%
    mutate(Fstat = (beta.exposure / se.exposure)^2) %>%
    filter(!(SNP %in% sex_het_IVs$MarkerName)) %>%  # Remove IVs with sex heterogeneity
    filter(mr_keep == TRUE)


  # Steiger filterred IVW and Steiger directionality test
  for (prev_T2D in T2D_prevalence_values) {
    for (prev_PrCa in PrCa_prevalence_values) {
      
      # Steiger filterred IVW
      # Create a copy of the data frame
      dat_temp <- harmonised_dat
      
      # Set the units and prevalence
      dat_temp$units.exposure <- "log odds"
      dat_temp$units.outcome <- "log odds"
      dat_temp$prevalence.exposure <- prev_T2D
      dat_temp$prevalence.outcome <- prev_PrCa
  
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
                  file = file.path(steiger_filtering_dir, "Data",
                                   paste0(pop, "_", exposure, "_prev", prev_T2D, "_", outcome, "_prev", prev_PrCa, "_SteigerFilteringData.txt")), 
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
                  file = file.path(steiger_filtering_dir, "MR",
                                   paste0(pop, "_", exposure, "_prev", prev_T2D, "_", outcome, "_prev", prev_PrCa, "_SteigerFilteringMR.txt")), 
                  sep='\t', quote=F, row.names=F)
      
      
      
      # Save the results
      res_row <- data.frame(
        population = pop,
        prev_T2D = prev_T2D,
        prev_PrCa = prev_PrCa,
        total_SNPs = nrow(dat_temp),
        valid_Steiger_SNPs = nrow(dat_valid),
        beta = OR_formatted$beta,
        se = OR_formatted$se,
        beta_per_doubling = OR_formatted$beta_per_doubling,
        se_per_doubling = OR_formatted$se_per_doubling,
        OR_per_doubling = OR_formatted$or_per_doubling,
        OR_CI_lower_per_doubling = OR_formatted$or_lci95_per_doubling,
        OR_CI_upper_per_doubling = OR_formatted$or_uci95_per_doubling,
        OR_pval = OR_formatted$pval
      )
      
      sensitivity_results <- rbind(sensitivity_results, res_row)
    }
  }
}

write.table(sensitivity_results, 
            file = file.path(steiger_filtering_dir,
                             "SteigerFilteringMR_Summary.txt"), 
            sep='\t', quote=F, row.names=F)