library(TwoSampleMR)
library(vroom)
library(dplyr)
library(magrittr)

set.seed(0)


# Variable and directory settings
exposure <- "PrCa"
outcome <- "T2D"
populations <- c("EUR", "EAS")

exposure_dir <- "ReverseMR/ExposureData/"
outcome_dir <- "MaleOnlyMR/ReverseMR/OutcomeData/"
results_dir <- "MaleOnlyMR/ReverseMR/Results/"

subdirs <- c("Data", "MR", "Hetero", "Pleio")

for (subd in subdirs) {
  dir.create(file.path(results_dir, subd), recursive = TRUE, showWarnings = FALSE)
}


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

# ============
# Perform MR #
# ============
for (pop in populations) {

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
  
  # Harmonise data
  harmonised_dat <- harmonise_data(exposure_dat, outcome_dat) %>%
    mutate(Fstat = (beta.exposure / se.exposure)^2)
  
  # Save the harmonised data of IVs used in MR analysis
  harmonised_formatted <- harmonised_dat %>% 
        filter(mr_keep == TRUE) %>%
        select(SNP, effect_allele.exposure, other_allele.exposure, effect_allele.outcome, other_allele.outcome,
               proxy.outcome, proxy_snp.outcome, proxy_effect_allele.outcome = proxy_a1.outcome, proxy_other_allele.outcome = proxy_a2.outcome,
               eaf.exposure, beta.exposure, se.exposure, pval.exposure,
               eaf.outcome, beta.outcome, se.outcome, pval.outcome, Fstat)

  write.table(harmonised_formatted, 
              file = paste0(results_dir, 
                            "Data/",
                            pop, "_", exposure, "_", outcome, "_Data.txt"), 
              sep='\t', quote=F, row.names=F)


  # Perform MR analysis
  MR <- mr(harmonised_dat, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median") )     
  OR <- add_odds_ratios_per_doubling(MR)

  # Save the MR results
  OR_formatted <- OR %>%
    select(exposure, outcome, method, nsnp, 
           beta = b, se, beta_per_doubling, se_per_doubling,
           or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)
  
  
  write.table(OR_formatted, 
              file = paste0(results_dir,
                            "MR/", 
                            pop, "_", exposure, "_", outcome, "_MR.txt"), 
              sep='\t', quote=F, row.names=F)


  # Cochran's Q test
  het <- mr_heterogeneity(harmonised_dat)

  # Add I-squared column
  het %<>% mutate(isquared = case_when(
                              100*(Q-Q_df)/Q >= 0 ~ 100*(Q-Q_df)/Q,
                              100*(Q-Q_df)/Q < 0 ~ 0))
    
  # Save the results of heterogeneity test
  het_formatted <- het %>%
      select(exposure, outcome, method, Q, Q_df, Q_pval, isquared)
    
  write.table(het_formatted, 
              file = paste0(results_dir,
                            "Hetero/",
                            pop, "_", exposure, "_", outcome, "_Hetero.txt"), 
              sep='\t', quote=F, row.names=F)


  # Pleiotropy test (MR-Egger intercept p-value)
  pleio <- mr_pleiotropy_test(harmonised_dat)

  # Save the results of pleiotropy test
  pleio_formatted <- pleio %>%
      select(exposure, outcome, egger_intercept, se, pval)
    
  write.table(pleio_formatted, 
              file = paste0(results_dir,
                            "Pleio/",
                            pop, "_", exposure, "_", outcome, "_Pleio.txt"), 
              sep='\t', quote=F, row.names=F)

}

