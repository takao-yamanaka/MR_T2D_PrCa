library(dplyr)
library(stringr)
library(vroom)
library(magrittr)
library(readr)


# =================================
# Variable and directory settings #
# =================================
analysis_dir <- "MediationAnalysis_Proteome"
meta_analysis_dir <- file.path(analysis_dir, "MetaAnalysis")


meta_results_dir <- file.path(meta_analysis_dir, "MetaAnalysis_Results")
two_step_MR_results_dir <- file.path(meta_analysis_dir, "TwoStepMR_Results")
dir.create(two_step_MR_results_dir, showWarnings = FALSE, recursive = TRUE)


# --- Define helper function to normalize a data frame to one row ---
normalize_to_one_row <- function(df, col_names) {
  
  # If the data frame is empty (0 rows) -> Create a 1-row data frame filled with NAs.
  if (nrow(df) == 0) {
    result <- as.data.frame(
      setNames(
        as.list(rep(NA, length(col_names))), 
        col_names
      )
    )
    return(result)
  } 
  # If there is exactly one row -> Return it as is.
  return(df)
}



# ==========
# Step1 MR #
# ==========
Step1MR_meta_results <- vroom(file.path(meta_results_dir, "Step1MR_MetaAnalysis_Results.tsv"))

Step1MR <- Step1MR_meta_results %>%
  rename(Step1MR_meta_cohort = meta_cohort,
         Step1MR_meta_beta = beta,
         Step1MR_meta_se = se,
         Step1MR_meta_beta_per_doubling = beta_per_doubling,
         Step1MR_meta_se_per_doubling = se_per_doubling,
         Step1MR_meta_pval = pval,
         Step1MR_meta_beta_random = beta_random,
         Step1MR_meta_se_random = se_random,
         Step1MR_meta_beta_per_doubling_random = beta_per_doubling_random,
         Step1MR_meta_se_per_doubling_random = se_per_doubling_random,
         Step1MR_meta_pval_random = pval_random,
         Step1MR_meta_Q_pval = Q_pval,
         Step1MR_meta_I2 = I2) %>%
  mutate(Step1MR_meta_FDR_qval = p.adjust(Step1MR_meta_pval, method = "BH")) %>%  # FDR correction
  mutate(Step1MR_Significance = case_when(
    Step1MR_meta_FDR_qval < 0.05 ~ 'FDR',
    Step1MR_meta_pval < 0.05 ~ 'Nominal',
    TRUE ~ 'No'))


write_tsv(Step1MR,
          file = file.path(two_step_MR_results_dir, "Step1MR_Results.tsv"))



# FDR-significant proteins (qval < 0.05) advanced to downstream analysis
Step1MR_FDR <- filter(Step1MR, Step1MR_Significance == "FDR")


# ===== Step1 MR sensitivity analysis =====
# --- Extract heterogeneity and pleiotropy data from the MR analysis in each cohort ---
deCODE_Step1MR_result_df <- vroom(file.path(analysis_dir, "deCODE/MR_Results_Summary/deCODE_Step1MR_Results.tsv"))
UKBPPP_Step1MR_result_df <- vroom(file.path(analysis_dir, "UKBPPP/MR_Results_Summary/UKBPPP_Step1MR_Results.tsv"))
Fenland_Step1MR_result_df <- vroom(file.path(analysis_dir, "Fenland/MR_Results_Summary/Fenland_Step1MR_Results.tsv"))

list_Step1MR_FDR_sensitivity_test1 <- list() 

for (i in 1:nrow(Step1MR_FDR)) {

  SomaScanID <- Step1MR_FDR$SomaScanID[i]
  olinkID <- Step1MR_FDR$olinkID[i]

  Step1MR_dat <- Step1MR_FDR[i,]

  deCODE_dat <- deCODE_Step1MR_result_df %>%
    filter(ID == SomaScanID) %>% 
    select(
      Step1MR_deCODE_MR_Q_pval = Q_pval,
      Step1MR_deCODE_MR_I2 = isquared,
      Step1MR_deCODE_MR_Egger_intercept_pval = Egger_intercept_pval
    ) 

  UKBPPP_dat <- UKBPPP_Step1MR_result_df %>%
    filter(ID == olinkID) %>% 
    select(
      Step1MR_UKBPPP_MR_Q_pval = Q_pval,
      Step1MR_UKBPPP_MR_I2 = isquared,
      Step1MR_UKBPPP_MR_Egger_intercept_pval = Egger_intercept_pval
    ) 

  Fenland_dat <- Fenland_Step1MR_result_df %>%
    filter(ID == SomaScanID) %>% 
    select(
      Step1MR_Fenland_MR_Q_pval = Q_pval,
      Step1MR_Fenland_MR_I2 = isquared,
      Step1MR_Fenland_MR_Egger_intercept_pval = Egger_intercept_pval
    ) 

  # For missing MR data, normalize the output by creating a row of NAs
  deCODE_dat_normalized <- normalize_to_one_row(deCODE_dat, colnames(deCODE_dat))
  UKBPPP_dat_normalized <- normalize_to_one_row(UKBPPP_dat, colnames(UKBPPP_dat))
  Fenland_dat_normalized <- normalize_to_one_row(Fenland_dat, colnames(Fenland_dat))

  protein_sensitivity_test <- cbind(Step1MR_dat, deCODE_dat_normalized, UKBPPP_dat_normalized, Fenland_dat_normalized)

  protein_sensitivity_test %<>%
    mutate(Step1MR_heterogeneity_test = case_when(
      (Step1MR_deCODE_MR_I2 > 0.5) |
      (Step1MR_UKBPPP_MR_I2 > 0.5) |
      (Step1MR_Fenland_MR_I2 > 0.5) 
      # If any of the above conditions are TRUE, assign "Fail"
      ~ "Fail",
      TRUE ~ "Pass"
    )) %>%
    mutate(Step1MR_pleiotropy_test = case_when(
      (Step1MR_deCODE_MR_Egger_intercept_pval < 0.05) |
      (Step1MR_UKBPPP_MR_Egger_intercept_pval < 0.05) |
      (Step1MR_Fenland_MR_Egger_intercept_pval < 0.05) 
      # If any of the above conditions are TRUE, assign "Fail"
      ~ "Fail",
      TRUE ~ "Pass"
    ))   



  list_Step1MR_FDR_sensitivity_test1[[i]] <-  protein_sensitivity_test

}

Step1MR_FDR_sensitivity_test1 <- bind_rows(list_Step1MR_FDR_sensitivity_test1)



# --- Steiger-filtered IVW ---
Step1MR_Steiger_meta_results <- vroom(file.path(meta_results_dir, "Step1MR_SteigerFilteredIVW_MetaAnalysis_Results.tsv")) %>%
  select(gene,
         SomaScanID,
         olinkID,
         Step1MR_Steiger_meta_cohort = meta_cohort,
         Step1MR_Steiger_meta_beta = beta,
         Step1MR_Steiger_meta_se = se,
         Step1MR_Steiger_meta_beta_per_doubling = beta_per_doubling,
         Step1MR_Steiger_meta_se_per_doubling = se_per_doubling,
         Step1MR_Steiger_meta_pval = pval,
         Step1MR_Steiger_meta_beta_random = beta_random,
         Step1MR_Steiger_meta_se_random = se_random,
         Step1MR_Steiger_meta_beta_per_doubling_random = beta_per_doubling_random,
         Step1MR_Steiger_meta_se_per_doubling_random = se_per_doubling_random,
         Step1MR_Steiger_meta_pval_random = pval_random,
         Step1MR_Steiger_meta_Q_pval = Q_pval,
         Step1MR_Steiger_meta_I2 = I2)


# Apply FDR correction to the Step1 Steiger-filtered MR-IVW results for proteins that were FDR-significant in the initial Step1 MR
Step1MR_FDR_sensitivity_test2 <- left_join(
  Step1MR_FDR_sensitivity_test1,
  Step1MR_Steiger_meta_results,
  by = c("gene", "SomaScanID", "olinkID")
  ) %>%
  mutate(Step1MR_Steiger_meta_FDR_qval = p.adjust(Step1MR_Steiger_meta_pval, method = "BH")) %>%  # FDR correction
  mutate(Step1MR_Steiger_Significance = case_when(
    Step1MR_Steiger_meta_FDR_qval < 0.05 ~ 'FDR',
    Step1MR_Steiger_meta_pval < 0.05 ~ 'Nominal',
    TRUE ~ 'No'))


# --- Proteins passing all three sensitivity tests advanced to Step2MR ---
Step1MR_FDR_sensitivity_test3 <- Step1MR_FDR_sensitivity_test2 %>%
  mutate(Step1MR_sensitivity_test = case_when(
      (Step1MR_heterogeneity_test == "Pass") &
      (Step1MR_pleiotropy_test == "Pass") &
      (Step1MR_Steiger_Significance == "FDR")
      ~ "Pass",
      TRUE ~ "Fail"))

write_tsv(Step1MR_FDR_sensitivity_test3,
          file = file.path(two_step_MR_results_dir, "Step1MR_SensitivityTests.tsv"))



Step1MR_pass <- filter(Step1MR_FDR_sensitivity_test3, Step1MR_sensitivity_test == "Pass")

write_tsv(Step1MR_pass,
          file = file.path(two_step_MR_results_dir, "Step1MR_Pass_Proteins.tsv"))



# ==========
# Step2 MR #
# ==========
Step2MR_meta_results <- vroom(file.path(meta_results_dir, "Step2MR_MetaAnalysis_Results.tsv"))

# Apply FDR correction to the Step2 MR results for proteins that passed Step1 MR
Step2MR <- Step1MR_pass %>%
  inner_join(
    Step2MR_meta_results,
    by = c("gene", "SomaScanID", "SomaScan_protein", "olinkID", "olink_protein")
  ) %>%
  rename(Step2MR_meta_cohort = meta_cohort,
         Step2MR_meta_beta = beta,
         Step2MR_meta_se = se,
         Step2MR_meta_pval = pval,
         Step2MR_meta_beta_random = beta_random,
         Step2MR_meta_se_random = se_random,
         Step2MR_meta_pval_random = pval_random,
         Step2MR_meta_Q_pval = Q_pval,
         Step2MR_meta_I2 = I2) %>%
  filter(!is.na(Step2MR_meta_cohort)) %>%
  mutate(Step2MR_meta_FDR_qval = p.adjust(Step2MR_meta_pval, method = "BH")) %>%  # FDR correction
  mutate(Step2MR_Significance = case_when(
    Step2MR_meta_FDR_qval < 0.05 ~ 'FDR',
    Step2MR_meta_pval < 0.05 ~ 'Nominal',
    TRUE ~ 'No'))

write_tsv(Step2MR,
          file = file.path(two_step_MR_results_dir, "Step2MR_Results.tsv"))


Step2MR_FDR <- filter(Step2MR, Step2MR_Significance == "FDR")

# ===== Step2 MR sensitivity analysis =====
# --- Extract heterogeneity, pleiotropy and Steiger-test data from the MR analysis in each cohort ---
deCODE_Step2MR_result_df <- vroom(file.path(analysis_dir, "deCODE/MR_Results_Summary/deCODE_Step2MR_Results.tsv"))
UKBPPP_Step2MR_result_df <- vroom(file.path(analysis_dir, "UKBPPP/MR_Results_Summary/UKBPPP_Step2MR_Results.tsv"))
Fenland_Step2MR_result_df <- vroom(file.path(analysis_dir, "Fenland/MR_Results_Summary/Fenland_Step2MR_Results.tsv"))

list_Step2MR_FDR_sensitivity_test1 <- list() 

for (i in 1:nrow(Step2MR_FDR)) {

  SomaScanID <- Step2MR_FDR$SomaScanID[i]
  olinkID <- Step2MR_FDR$olinkID[i]

  Step2MR_dat <- Step2MR_FDR[i,]

  deCODE_dat <- deCODE_Step2MR_result_df %>%
    filter(ID == SomaScanID) %>% 
    select(
      Step2MR_deCODE_MR_Q_pval = Q_pval,
      Step2MR_deCODE_MR_I2 = isquared,
      Step2MR_deCODE_MR_Egger_intercept_pval = Egger_intercept_pval
    ) 

  UKBPPP_dat <- UKBPPP_Step2MR_result_df %>%
    filter(ID == olinkID) %>% 
    select(
      Step2MR_UKBPPP_MR_Q_pval = Q_pval,
      Step2MR_UKBPPP_MR_I2 = isquared,
      Step2MR_UKBPPP_MR_Egger_intercept_pval = Egger_intercept_pval
    ) 

  Fenland_dat <- Fenland_Step2MR_result_df %>%
    filter(ID == SomaScanID) %>% 
    select(
      Step2MR_Fenland_MR_Q_pval = Q_pval,
      Step2MR_Fenland_MR_I2 = isquared,
      Step2MR_Fenland_MR_Egger_intercept_pval = Egger_intercept_pval
    ) 

  # For missing MR data, normalize the output by creating a row of NAs
  deCODE_dat_normalized <- normalize_to_one_row(deCODE_dat, colnames(deCODE_dat))
  UKBPPP_dat_normalized <- normalize_to_one_row(UKBPPP_dat, colnames(UKBPPP_dat))
  Fenland_dat_normalized <- normalize_to_one_row(Fenland_dat, colnames(Fenland_dat))

  protein_sensitivity_test <- cbind(Step2MR_dat, deCODE_dat_normalized, UKBPPP_dat_normalized, Fenland_dat_normalized)

  protein_sensitivity_test %<>%
    mutate(Step2MR_heterogeneity_test = case_when(
      (Step2MR_deCODE_MR_I2 > 0.5) |
      (Step2MR_UKBPPP_MR_I2 > 0.5) |
      (Step2MR_Fenland_MR_I2 > 0.5) 
      # If any of the above conditions are TRUE, assign "Fail"
      ~ "Fail",
      TRUE ~ "Pass"
    )) %>%
    mutate(Step2MR_pleiotropy_test = case_when(
      (Step2MR_deCODE_MR_Egger_intercept_pval < 0.05) |
      (Step2MR_UKBPPP_MR_Egger_intercept_pval < 0.05) |
      (Step2MR_Fenland_MR_Egger_intercept_pval < 0.05) 
      # If any of the above conditions are TRUE, assign "Fail"
      ~ "Fail",
      TRUE ~ "Pass"
    ))

  list_Step2MR_FDR_sensitivity_test1[[i]] <-  protein_sensitivity_test

}

Step2MR_FDR_sensitivity_test1 <- bind_rows(list_Step2MR_FDR_sensitivity_test1)


# --- Steiger-filtered IVW ---
Step2MR_Steiger_meta_results <- vroom(file.path(meta_results_dir, "Step2MR_SteigerFilteredIVW_MetaAnalysis_Results.tsv")) %>%
  select(gene,
         SomaScanID,
         olinkID,
         Step2MR_Steiger_meta_cohort = meta_cohort,
         Step2MR_Steiger_meta_beta = beta,
         Step2MR_Steiger_meta_se = se,
         Step2MR_Steiger_meta_pval = pval,
         Step2MR_Steiger_meta_beta_random = beta_random,
         Step2MR_Steiger_meta_se_random = se_random,
         Step2MR_Steiger_meta_pval_random = pval_random,
         Step2MR_Steiger_meta_Q_pval = Q_pval,
         Step2MR_Steiger_meta_I2 = I2)


# Apply FDR correction to the Step2 Steiger-filtered MR-IVW results for proteins that were FDR-significant in the initial Step2 MR
Step2MR_FDR_sensitivity_test2 <- left_join(
  Step2MR_FDR_sensitivity_test1,
  Step2MR_Steiger_meta_results,
  by = c("gene", "SomaScanID", "olinkID")
  ) %>%
  mutate(Step2MR_Steiger_meta_FDR_qval = p.adjust(Step2MR_Steiger_meta_pval, method = "BH")) %>%  # FDR correction
  mutate(Step2MR_Steiger_Significance = case_when(
    Step2MR_Steiger_meta_FDR_qval < 0.05 ~ 'FDR',
    Step2MR_Steiger_meta_pval < 0.05 ~ 'Nominal',
    TRUE ~ 'No'))


# --- Proteins passing all three sensitivity tests advanced to Step2MR ---
Step2MR_FDR_sensitivity_test3 <- Step2MR_FDR_sensitivity_test2 %>%
  mutate(Step2MR_sensitivity_test = case_when(
      (Step2MR_heterogeneity_test == "Pass") &
      (Step2MR_pleiotropy_test == "Pass") &
      (Step2MR_Steiger_Significance == "FDR")
      ~ "Pass",
      TRUE ~ "Fail"))

write_tsv(Step2MR_FDR_sensitivity_test3,
          file = file.path(two_step_MR_results_dir, "Step2MR_SensitivityTests.tsv"))



Step2MR_pass <- filter(Step2MR_FDR_sensitivity_test3, Step2MR_sensitivity_test == "Pass")

write_tsv(Step2MR_pass,
          file = file.path(two_step_MR_results_dir, "Step2MR_Pass_Proteins.tsv"))




# ============================================
# Summarize two-step MR results in one table #
# ============================================
all_results <- Step1MR %>% select(gene, SomaScanID, SomaScan_protein, olinkID, olink_protein, Step1MR_meta_cohort,
                                  Step1MR_meta_beta, Step1MR_meta_se, Step1MR_meta_beta_per_doubling, Step1MR_meta_se_per_doubling, Step1MR_meta_pval, Step1MR_meta_FDR_qval, Step1MR_meta_I2, Step1MR_Significance) %>%                              
    left_join(Step1MR_FDR_sensitivity_test3 %>% 
                    select(gene, SomaScanID, SomaScan_protein, olinkID, olink_protein, Step1MR_deCODE_MR_I2, 
                           Step1MR_deCODE_MR_Egger_intercept_pval, Step1MR_UKBPPP_MR_I2, Step1MR_UKBPPP_MR_Egger_intercept_pval,
                           Step1MR_Fenland_MR_I2, Step1MR_Fenland_MR_Egger_intercept_pval, Step1MR_heterogeneity_test, 
                           Step1MR_pleiotropy_test, Step1MR_Steiger_meta_cohort, Step1MR_Steiger_meta_beta, Step1MR_Steiger_meta_se, Step1MR_Steiger_meta_beta_per_doubling, Step1MR_Steiger_meta_se_per_doubling,
                           Step1MR_Steiger_meta_pval, Step1MR_Steiger_meta_FDR_qval, Step1MR_Steiger_meta_I2, Step1MR_Steiger_Significance, 
                           Step1MR_sensitivity_test),
              by = c("gene", "SomaScanID", "SomaScan_protein", "olinkID", "olink_protein")) %>%
    left_join(Step2MR %>% 
                    select(gene, SomaScanID, SomaScan_protein, olinkID, olink_protein, Step2MR_meta_cohort, Step2MR_meta_beta,
                         	 Step2MR_meta_se, Step2MR_meta_pval, Step2MR_meta_FDR_qval, Step2MR_meta_I2, Step2MR_Significance),
              by = c("gene", "SomaScanID", "SomaScan_protein", "olinkID", "olink_protein")) %>%            
    left_join(Step2MR_FDR_sensitivity_test3 %>%                            
                    select(gene, SomaScanID, SomaScan_protein, olinkID, olink_protein, Step2MR_deCODE_MR_I2, 
                           Step2MR_deCODE_MR_Egger_intercept_pval, Step2MR_UKBPPP_MR_I2, Step2MR_UKBPPP_MR_Egger_intercept_pval,
                           Step2MR_Fenland_MR_I2, Step2MR_Fenland_MR_Egger_intercept_pval, Step2MR_heterogeneity_test, 
                           Step2MR_pleiotropy_test, Step2MR_Steiger_meta_cohort, Step2MR_Steiger_meta_beta, Step2MR_Steiger_meta_se,
                           Step2MR_Steiger_meta_pval, Step2MR_Steiger_meta_FDR_qval, Step2MR_Steiger_meta_I2, Step2MR_Steiger_Significance, 
                           Step2MR_sensitivity_test),
              by = c("gene", "SomaScanID", "SomaScan_protein", "olinkID", "olink_protein"))


write_tsv(all_results,
        file = file.path(two_step_MR_results_dir, "TwoStepMR_Summary.tsv"))                                                    



# =======================================================================================================
# Extract proteins with a negative mediation effect (consistent with the direction of the total effect) #
# =======================================================================================================
proteins_negative_mediation_effect <- Step2MR_pass %>%
  filter(Step1MR_meta_beta_per_doubling * Step2MR_meta_beta < 0)

write_tsv(proteins_negative_mediation_effect,
          file = file.path(two_step_MR_results_dir, "TwoStepMR_NegativeMediationEffect_Proteins.tsv"))

