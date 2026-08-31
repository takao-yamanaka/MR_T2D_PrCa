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

# Subdirectory
outcome_dir <- file.path(Step1MR_dir, "OutcomeData") 
results_dir <- file.path(Step1MR_dir, "Results") 
steiger_filtering_dir <- file.path(results_dir, "SteigerFiltering")
subfolders <- c("Data", "MR")

for (subfolder in subfolders) {
    dir.create(file.path(steiger_filtering_dir, subfolder), showWarnings = FALSE, recursive = TRUE)
}


# Samplesize of each GWAS
T2D_N <- list(
  EUR = list(case = 242283, control = 1569734),
  EAS = list(case = 88109,  control = 339395),
  AFR = list(case = 50251,  control = 103909),
  AMR = list(case = 29375,  control = 59368)
)

GWAS_samplesize_df <- vroom("scripts/MediationAnalysis_CardioMetabolic/CardioMetabolic_GWAS_Samplesize.txt")


# Prevalence of T2D
T2D_prevalence_values <- 0.10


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
    exposure_dat$ncase.exposure <- T2D_N[[pop]]$case
    exposure_dat$ncontrol.exposure <- T2D_N[[pop]]$control
    exposure_dat$samplesize.exposure <- T2D_N[[pop]]$case + T2D_N[[pop]]$control
  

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
    
        # Samplesize of outcome GWAS
        outcome_samplesize <- GWAS_samplesize_df %>%
            filter(filename_prefix == outcome)
        
        outcome_dat$samplesize.outcome <- outcome_samplesize$sample_size


        # Harmonise data
        harmonised_dat <- harmonise_data(exposure_dat, outcome_dat) %>%
            mutate(Fstat = (beta.exposure / se.exposure)^2) %>%
            filter(mr_keep == TRUE)


        # Steiger filterred IVW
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
                    file = file.path(steiger_filtering_dir, "Data",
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
                    file = file.path(steiger_filtering_dir, "MR",
                                    paste0(outcome, "_SteigerFilteringMR.txt")), 
                    sep='\t', quote=F, row.names=F)

    }
}




