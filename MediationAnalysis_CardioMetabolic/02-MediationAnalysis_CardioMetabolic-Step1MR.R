library(TwoSampleMR)
library(vroom)
library(dplyr)
library(magrittr)

# =================================
# Variable and directory settings #
# =================================
populations <- c("EUR", "EAS", "AFR", "AMR")

# MR base directory
Step1MR_dir <- "MediationAnalysis_CardioMetabolic/Step1MR"


# Construct subdirectories
outcome_dir <- file.path(Step1MR_dir, "OutcomeData") 
results_dir <- file.path(Step1MR_dir, "Results") 


# Create results subfolders
subfolders <- c("Data", "MR", "Hetero", "Pleio")

for (subfolder in subfolders) {
    dir.create(file.path(results_dir, subfolder), showWarnings = FALSE, recursive = TRUE)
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


# =====================
# Perform MR analysis #
# =====================
for (pop in populations) {

    exposure <- paste0(pop, "_T2D")

    # Read exposure data
    exposure_file <- paste0("MR/ExposureData/", pop, "_T2D_ExposureData.txt")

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


    # Create list of outcome files for each population
    outcome_files <- list.files(outcome_dir, full.names = TRUE, pattern = paste0("^", pop, ".*Outcome_withProxy"))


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
                    file = file.path(results_dir, 
                                    paste0("Data/", outcome, "_Data.txt")), 
                    sep='\t', quote=F, row.names=F)
    
    
        # Perform MR analysis
        MR <- mr(harmonised_dat, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median") )     
        OR <- add_odds_ratios_per_doubling(MR)
    
        # Save MR results
        OR_formatted <- OR %>%
        select(exposure, outcome, method, nsnp, 
            beta = b, se, beta_per_doubling, se_per_doubling,
            or_per_doubling, or_lci95_per_doubling, or_uci95_per_doubling, pval)
    
    
        write.table(OR_formatted, 
                    file = file.path(results_dir, 
                                    paste0("MR/", outcome, "_MR.txt")), 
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
                                    paste0("Hetero/", outcome, "_Hetero.txt")), 
                    sep='\t', quote=F, row.names=F)
    
    
        # Pleiotropy test (MR-Egger intercept p-value)
        pleio <- mr_pleiotropy_test(harmonised_dat)
    
        # Save pleiotropy test results
        pleio_formatted <- pleio %>%
            select(exposure, outcome, egger_intercept, se, pval)
    
        write.table(pleio_formatted, 
                    file = file.path(results_dir, 
                                    paste0("Pleio/", outcome, "_Pleio.txt")), 
                    sep='\t', quote=F, row.names=F)
    
    }
}




