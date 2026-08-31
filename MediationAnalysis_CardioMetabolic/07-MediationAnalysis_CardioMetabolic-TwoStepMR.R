library(dplyr)
library(stringr)
library(vroom)
library(magrittr)
library(readr)


# =================================
# Variable and directory settings #
# =================================
populations <- c("EUR", "EAS", "AFR", "AMR")

analysis_dir <- "MediationAnalysis_CardioMetabolic/"
results_dir <- paste0(analysis_dir, "MR_Results_Summary/")
two_step_MR_results_dir <- paste0(analysis_dir, "TwoStepMR_Results/")

dir.create(two_step_MR_results_dir, showWarnings = FALSE, recursive = TRUE)




for (pop in populations) {

    # ==========
    # Step1 MR #
    # ==========
    Step1MR_results <- vroom(file.path(results_dir, "Step1MR_Results.tsv"))

    Step1MR <- Step1MR_results %>%
        filter(population == pop) %>%
        mutate(
            Step1MR_beta = coalesce(IVW_beta, Wald_ratio_beta),
            Step1MR_se = coalesce(IVW_se, Wald_ratio_se),
            Step1MR_beta_per_doubling = coalesce(IVW_beta_per_doubling, Wald_ratio_beta_per_doubling),
            Step1MR_se_per_doubling = coalesce(IVW_se_per_doubling, Wald_ratio_se_per_doubling),
            Step1MR_pval = coalesce(IVW_pval, Wald_ratio_pval),

            Step1MR_FDR_qval = p.adjust(Step1MR_pval, method = "BH"),  # FDR correction

            Step1MR_Significance = case_when(
                Step1MR_FDR_qval < 0.05 ~ 'FDR',
                Step1MR_pval < 0.05 ~ 'Nominal',
                TRUE ~ 'No')) %>%
        select(
            population,
            category,
            trait,
            Step1MR_n_IVs = n_IVs,
            Step1MR_beta,
            Step1MR_se,
            Step1MR_beta_per_doubling,
            Step1MR_se_per_doubling,
            Step1MR_pval,
            Step1MR_FDR_qval,
            Step1MR_Q_pval = Q_pval,
            Step1MR_I2 = isquared,
            Step1MR_Egger_intercept_pval = Egger_intercept_pval,
            Step1MR_n_IVs_after_Steiger_filtering = n_IVs_after_Steiger_filtering,
            Step1MR_Steiger_beta = Steiger_beta,
            Step1MR_Steiger_se = Steiger_se,
            Step1MR_Steiger_beta_per_doubling = Steiger_beta_per_doubling,
            Step1MR_Steiger_se_per_doubling = Steiger_se_per_doubling,
            Step1MR_Steiger_pval = Steiger_pval,
            Step1MR_Significance)


    write_tsv(Step1MR,
                file = paste0(two_step_MR_results_dir, pop, "_Step1MR_Results.tsv"))



    # FDR-significant Mediators (qval < 0.05) advanced to downstream analysis
    Step1MR_FDR <- filter(Step1MR, Step1MR_Significance == "FDR") %>%
    select(-Step1MR_Significance)


    # ===== Step1 MR sensitivity analysis =====
    Step1MR_FDR_sensitivity_test <- Step1MR_FDR %>%
        mutate(Step1MR_heterogeneity_test = case_when(
            (Step1MR_I2 > 0.5) ~ "Fail",
            TRUE ~ "Pass"
        )) %>%
        mutate(Step1MR_pleiotropy_test = case_when(
            (Step1MR_Egger_intercept_pval < 0.05) ~ "Fail",
            TRUE ~ "Pass"
        )) %>% 
        mutate(Step1MR_Steiger_FDR_qval = p.adjust(Step1MR_Steiger_pval, method = "BH")) %>%  # FDR correction
        mutate(Step1MR_Steiger_Significance = case_when(
                Step1MR_Steiger_FDR_qval < 0.05 ~ 'FDR',
                Step1MR_Steiger_pval < 0.05 ~ 'Nominal',
                TRUE ~ 'No')) %>%
        mutate(Step1MR_sensitivity_test = case_when(
            (Step1MR_heterogeneity_test == "Pass") &
            (Step1MR_pleiotropy_test == "Pass") &
            (Step1MR_Steiger_Significance == "FDR")
            ~ "Pass",
            TRUE ~ "Fail"))

    Step1MR_pass <- filter(Step1MR_FDR_sensitivity_test, Step1MR_sensitivity_test == "Pass")


    write_tsv(Step1MR_FDR_sensitivity_test,
            file = paste0(two_step_MR_results_dir, pop, "_Step1MR_FDR_SensitivityTests.tsv"))


    write_tsv(Step1MR_pass,
            file = paste0(two_step_MR_results_dir, pop, "_Step1MR_Pass_Mediators.tsv"))



    # ==========
    # Step2 MR #
    # ==========
    Step2MR_results <- vroom(paste0(results_dir, "Step2MR_Results.tsv"))

    # Apply FDR correction to the Step1 reverseMR results for Mediators that were FDR-significant in the initial Step1 MR
    Step2MR_results_filtered <- semi_join(
    Step2MR_results,
    Step1MR_pass,
    by = c("population", "category", "trait")
    ) %>%
        mutate(
            Step2MR_beta = coalesce(IVW_beta, Wald_ratio_beta),
            Step2MR_se = coalesce(IVW_se, Wald_ratio_se),
            Step2MR_pval = coalesce(IVW_pval, Wald_ratio_pval),

            Step2MR_FDR_qval = p.adjust(Step2MR_pval, method = "BH"),  # FDR correction

            Step2MR_Significance = case_when(
                Step2MR_FDR_qval < 0.05 ~ 'FDR',
                Step2MR_pval < 0.05 ~ 'Nominal',
                TRUE ~ 'No')
        ) %>%
        select(
            population,
            category,
            trait,
            Step2MR_n_IVs = n_IVs,
            Step2MR_beta,
            Step2MR_se,
            Step2MR_pval,
            Step2MR_FDR_qval,
            Step2MR_Q_pval = Q_pval,
            Step2MR_I2 = isquared,
            Step2MR_Egger_intercept_pval = Egger_intercept_pval,
            Step2MR_n_IVs_after_Steiger_filtering = n_IVs_after_Steiger_filtering,
            Step2MR_Steiger_beta = Steiger_beta,
            Step2MR_Steiger_se = Steiger_se,
            Step2MR_Steiger_pval = Steiger_pval,
            Step2MR_Significance
        ) 
        
    # Merge Step2 MR data with the Step1 MR results
    Step2MR <- Step1MR_pass %>%
    inner_join(
        Step2MR_results_filtered,
        by = c("population", "category", "trait")
    )

    write_tsv(Step2MR,
            file = paste0(two_step_MR_results_dir, pop, "_Step2MR_Results.tsv"))

            
    # Step 2 MR sensitivity tests
    Step2MR_FDR <- filter(Step2MR, Step2MR_Significance == "FDR")
        
        
        
    Step2MR_FDR_sensitivity_test <- Step2MR_FDR %>% 
        mutate(Step2MR_heterogeneity_test = case_when(
            (Step2MR_I2 > 0.5) ~ "Fail",
            TRUE ~ "Pass"
        )) %>%
        mutate(Step2MR_pleiotropy_test = case_when(
            (Step2MR_Egger_intercept_pval < 0.05) ~ "Fail",
            TRUE ~ "Pass"
        )) %>%  
        mutate(Step2MR_Steiger_FDR_qval = p.adjust(Step2MR_Steiger_pval, method = "BH")) %>%  # FDR correction
        mutate(Step2MR_Steiger_Significance = case_when(
                Step2MR_Steiger_FDR_qval < 0.05 ~ 'FDR',
                Step2MR_Steiger_pval < 0.05 ~ 'Nominal',
                TRUE ~ 'No')) %>%
        mutate(Step2MR_sensitivity_test = case_when(
            (Step2MR_heterogeneity_test == "Pass") &
            (Step2MR_pleiotropy_test == "Pass") &
            (Step2MR_Steiger_Significance == "FDR")
            ~ "Pass",
            TRUE ~ "Fail"))



    write_tsv(Step2MR_FDR_sensitivity_test,
            file = paste0(two_step_MR_results_dir, pop, "_Step2MR_SensitivityTests.tsv"))


    Step2MR_pass <- filter(Step2MR_FDR_sensitivity_test, Step2MR_sensitivity_test == "Pass") 

    
    write_tsv(Step2MR_pass,
            file = paste0(two_step_MR_results_dir, pop, "_Step2MR_Pass_Mediators.tsv"))


    # ============================================
    # Summarize two-step MR results in one table #
    # ============================================

    all_results <- Step1MR %>% select(-Step1MR_Q_pval) %>%
        left_join(Step1MR_FDR_sensitivity_test %>% 
                        select(population, category, trait, Step1MR_heterogeneity_test, Step1MR_pleiotropy_test, Step1MR_Steiger_FDR_qval, Step1MR_Steiger_Significance, Step1MR_sensitivity_test),
                by = c("population", "category", "trait")) %>%
        left_join(Step2MR %>% 
                        select(population, category, trait, Step2MR_n_IVs, Step2MR_beta, Step2MR_se, Step2MR_pval, Step2MR_FDR_qval, Step2MR_I2, Step2MR_Egger_intercept_pval, Step2MR_n_IVs_after_Steiger_filtering,
                               Step2MR_Steiger_beta, Step2MR_Steiger_se, Step2MR_Steiger_pval, Step2MR_Significance),
                by = c("population", "category", "trait")) %>%             
        left_join(Step2MR_FDR_sensitivity_test %>%                            
                        select(population, category, trait, Step2MR_heterogeneity_test, Step2MR_pleiotropy_test, Step2MR_Steiger_FDR_qval, Step2MR_Steiger_Significance, Step2MR_sensitivity_test),
                by = c("population", "category", "trait"))


    write_tsv(all_results,
            file = paste0(two_step_MR_results_dir, pop, "_TwoStepMR_Summary.tsv"))                                                    



    # =======================================================================================================
    # Extract Mediators with a negative mediation effect (consistent with the direction of the total effect) #
    # =======================================================================================================
    mediators_negative_mediation_effect <- Step2MR_pass %>%
    filter(Step1MR_beta_per_doubling * Step2MR_beta < 0)

    write_tsv(mediators_negative_mediation_effect,
            file = paste0(two_step_MR_results_dir, pop, "_TwoStepMR_NegativeMediationEffect_Mediators.tsv"))

}