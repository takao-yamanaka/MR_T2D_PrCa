library(dplyr)
library(vroom)
library(readr)

# =================================
# Variable and directory settings #
# =================================
# Two-step MR selection for the UKB-PPP proteins. The main estimate of each protein is its IVW estimate (the Wald ratio
# when it has one IV), and the heterogeneity, MR-Egger intercept and Steiger tests are those of the same MR. The criteria
# are the ones common to all mediator classes (cardiometabolic traits, sex hormones, metabolites):
#   1. Step 1 : BH-FDR over all proteins with a Step 1 estimate, q < 0.05
#   2. Step 1 sensitivity, among the FDR-significant proteins: I2 <= 0.5, MR-Egger intercept P >= 0.05, and
#      Steiger-filtered IVW BH-FDR q < 0.05 (BH within this set). I2 or Egger that cannot be computed (too few IVs)
#      counts as a pass.
#   3. Step 2 : BH-FDR among the Step 1 passes with a Step 2 estimate, q < 0.05
#   4. Step 2 sensitivity: as in 2
#   5. Negative mediation: Step 1 beta (per doubling of T2D odds) x Step 2 beta < 0
base_dir <- Sys.getenv("MR_BASE", "10_TwoStepMR_Proteins")
protein_list <- Sys.getenv("PROTEIN_LIST", "10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_ProteinList.tsv")
summary_dir <- file.path(base_dir, "MR_Results_Summary")
two_step_MR_results_dir <- file.path(base_dir, "TwoStepMR_Results")
dir.create(two_step_MR_results_dir, showWarnings = FALSE, recursive = TRUE)

proteins <- vroom(protein_list, col_types = cols(.default = col_character()), show_col_types = FALSE) %>%
  select(ProteinID, gene, olink_protein)

significance <- function(q, p) case_when(q < 0.05 ~ "FDR", p < 0.05 ~ "Nominal", TRUE ~ "No")


# ==========
# Step1 MR #
# ==========
Step1MR <- vroom(file.path(summary_dir, "Step1MR_Results.tsv"), col_types = cols(ID = col_character()), show_col_types = FALSE) %>%
  transmute(ProteinID = ID,
            Step1MR_n_IVs = n_IVs,
            Step1MR_method = if_else(!is.na(IVW_beta), "IVW", "Wald ratio"),
            Step1MR_beta = coalesce(IVW_beta, Wald_ratio_beta),
            Step1MR_se = coalesce(IVW_se, Wald_ratio_se),
            Step1MR_beta_per_doubling = coalesce(IVW_beta_per_doubling, Wald_ratio_beta_per_doubling),
            Step1MR_se_per_doubling = coalesce(IVW_se_per_doubling, Wald_ratio_se_per_doubling),
            Step1MR_pval = coalesce(IVW_pval, Wald_ratio_pval),
            Step1MR_Q_pval = Q_pval,
            Step1MR_I2 = isquared,
            Step1MR_Egger_intercept_pval = Egger_intercept_pval,
            Step1MR_Steiger_n_IVs = n_IVs_after_Steiger_filtering,
            Step1MR_Steiger_beta_per_doubling = Steiger_beta_per_doubling,
            Step1MR_Steiger_se_per_doubling = Steiger_se_per_doubling,
            Step1MR_Steiger_pval = Steiger_pval) %>%
  filter(!is.na(Step1MR_beta_per_doubling)) %>%
  inner_join(proteins, by = "ProteinID") %>%
  relocate(gene, olink_protein, .after = ProteinID) %>%
  mutate(Step1MR_FDR_qval = p.adjust(Step1MR_pval, method = "BH"),   # FDR correction
         Step1MR_Significance = significance(Step1MR_FDR_qval, Step1MR_pval))

write_tsv(Step1MR, file.path(two_step_MR_results_dir, "Step1MR_Results.tsv"), na = "NA")


# ===== Step1 MR sensitivity analysis (FDR-significant proteins) =====
Step1MR_sensitivity <- Step1MR %>%
  filter(Step1MR_Significance == "FDR") %>%
  mutate(Step1MR_heterogeneity_test = if_else(!is.na(Step1MR_I2) & Step1MR_I2 > 0.5, "Fail", "Pass"),
         Step1MR_pleiotropy_test = if_else(!is.na(Step1MR_Egger_intercept_pval) & Step1MR_Egger_intercept_pval < 0.05, "Fail", "Pass"),
         Step1MR_Steiger_FDR_qval = p.adjust(Step1MR_Steiger_pval, method = "BH"),   # FDR within the FDR-significant set
         Step1MR_Steiger_Significance = significance(Step1MR_Steiger_FDR_qval, Step1MR_Steiger_pval),
         Step1MR_sensitivity_test = if_else(Step1MR_heterogeneity_test == "Pass" & Step1MR_pleiotropy_test == "Pass" &
                                              Step1MR_Steiger_Significance == "FDR", "Pass", "Fail"))

write_tsv(Step1MR_sensitivity, file.path(two_step_MR_results_dir, "Step1MR_SensitivityTests.tsv"), na = "NA")

Step1MR_pass <- filter(Step1MR_sensitivity, Step1MR_sensitivity_test == "Pass")
write_tsv(Step1MR_pass, file.path(two_step_MR_results_dir, "Step1MR_Pass_Proteins.tsv"), na = "NA")


# ==========
# Step2 MR #
# ==========
Step2MR_all <- vroom(file.path(summary_dir, "Step2MR_Results.tsv"), col_types = cols(ID = col_character()), show_col_types = FALSE) %>%
  transmute(ProteinID = ID,
            Step2MR_n_IVs = n_IVs,
            Step2MR_method = if_else(!is.na(IVW_beta), "IVW", "Wald ratio"),
            Step2MR_beta = coalesce(IVW_beta, Wald_ratio_beta),
            Step2MR_se = coalesce(IVW_se, Wald_ratio_se),
            Step2MR_pval = coalesce(IVW_pval, Wald_ratio_pval),
            Step2MR_Q_pval = Q_pval,
            Step2MR_I2 = isquared,
            Step2MR_Egger_intercept_pval = Egger_intercept_pval,
            Step2MR_Steiger_n_IVs = n_IVs_after_Steiger_filtering,
            Step2MR_Steiger_beta = Steiger_beta,
            Step2MR_Steiger_se = Steiger_se,
            Step2MR_Steiger_pval = Steiger_pval) %>%
  filter(!is.na(Step2MR_beta))

# Step 2 is tested only for the proteins that passed Step 1
Step2MR <- Step1MR_pass %>%
  select(ProteinID, gene, olink_protein, Step1MR_beta_per_doubling, Step1MR_se_per_doubling, Step1MR_pval, Step1MR_FDR_qval) %>%
  inner_join(Step2MR_all, by = "ProteinID") %>%
  mutate(Step2MR_FDR_qval = p.adjust(Step2MR_pval, method = "BH"),   # FDR correction
         Step2MR_Significance = significance(Step2MR_FDR_qval, Step2MR_pval))

write_tsv(Step2MR, file.path(two_step_MR_results_dir, "Step2MR_Results.tsv"), na = "NA")


# ===== Step2 MR sensitivity analysis (FDR-significant proteins) =====
Step2MR_sensitivity <- Step2MR %>%
  filter(Step2MR_Significance == "FDR") %>%
  mutate(Step2MR_heterogeneity_test = if_else(!is.na(Step2MR_I2) & Step2MR_I2 > 0.5, "Fail", "Pass"),
         Step2MR_pleiotropy_test = if_else(!is.na(Step2MR_Egger_intercept_pval) & Step2MR_Egger_intercept_pval < 0.05, "Fail", "Pass"),
         Step2MR_Steiger_FDR_qval = p.adjust(Step2MR_Steiger_pval, method = "BH"),
         Step2MR_Steiger_Significance = significance(Step2MR_Steiger_FDR_qval, Step2MR_Steiger_pval),
         Step2MR_sensitivity_test = if_else(Step2MR_heterogeneity_test == "Pass" & Step2MR_pleiotropy_test == "Pass" &
                                              Step2MR_Steiger_Significance == "FDR", "Pass", "Fail"))

write_tsv(Step2MR_sensitivity, file.path(two_step_MR_results_dir, "Step2MR_SensitivityTests.tsv"), na = "NA")

Step2MR_pass <- filter(Step2MR_sensitivity, Step2MR_sensitivity_test == "Pass")
write_tsv(Step2MR_pass, file.path(two_step_MR_results_dir, "Step2MR_Pass_Proteins.tsv"), na = "NA")


# =======================================================================================================
# Proteins with a negative mediation effect (consistent with the direction of the total effect)       #
# =======================================================================================================
negative <- Step2MR_pass %>%
  filter(Step1MR_beta_per_doubling * Step2MR_beta < 0)
write_tsv(negative, file.path(two_step_MR_results_dir, "TwoStepMR_NegativeMediationEffect_Proteins.tsv"), na = "NA")


# ============================================
# Summarize two-step MR results in one table #
# ============================================
all_results <- Step1MR %>%
  left_join(Step1MR_sensitivity %>% select(ProteinID, Step1MR_heterogeneity_test, Step1MR_pleiotropy_test,
                                           Step1MR_Steiger_FDR_qval, Step1MR_Steiger_Significance, Step1MR_sensitivity_test),
            by = "ProteinID") %>%
  left_join(Step2MR %>% select(ProteinID, starts_with("Step2MR_")) %>% select(-starts_with("Step2MR_Steiger")), by = "ProteinID") %>%
  left_join(Step2MR_sensitivity %>% select(ProteinID, Step2MR_heterogeneity_test, Step2MR_pleiotropy_test,
                                           Step2MR_Steiger_n_IVs, Step2MR_Steiger_beta, Step2MR_Steiger_se, Step2MR_Steiger_pval,
                                           Step2MR_Steiger_FDR_qval, Step2MR_Steiger_Significance, Step2MR_sensitivity_test),
            by = "ProteinID") %>%
  mutate(TwoStepMR_negative_mediation = ProteinID %in% negative$ProteinID)
write_tsv(all_results, file.path(two_step_MR_results_dir, "TwoStepMR_Summary.tsv"), na = "NA")

counts <- tibble(
  step = c("proteins with a Step 1 estimate", "Step 1 FDR q < 0.05", "Step 1 sensitivity passed",
           "Step 2 tested", "Step 2 FDR q < 0.05", "Step 2 sensitivity passed", "negative mediation"),
  n = c(nrow(Step1MR), nrow(Step1MR_sensitivity), nrow(Step1MR_pass), nrow(Step2MR), nrow(Step2MR_sensitivity),
        nrow(Step2MR_pass), nrow(negative)))
write_tsv(counts, file.path(two_step_MR_results_dir, "TwoStepMR_Counts.tsv"))
print(counts)
if (nrow(negative) > 0) print(select(negative, gene, Step1MR_beta_per_doubling, Step2MR_beta, Step2MR_pval, Step2MR_FDR_qval, Step2MR_n_IVs))
