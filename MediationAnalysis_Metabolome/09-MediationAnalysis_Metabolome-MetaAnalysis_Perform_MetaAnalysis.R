library(readr)
library(meta)
library(dplyr)
library(stringr)
library(vroom)
library(magrittr)

# =================================
# Variable and directory settings #
# =================================
analysis_dir <- "MediationAnalysis_Metabolome"

meta_analysis_dir <- file.path(analysis_dir, "MetaAnalysis")

all_Metabolite_ID_map_file <- file.path(meta_analysis_dir, "MetaboliteID_MappingTable/All_MetaboliteIDs_Mapping.tsv")
all_Metabolite_ID_map <- vroom(all_Metabolite_ID_map_file)

meta_results_dir <- file.path(meta_analysis_dir, "MetaAnalysis_Results")
dir.create(meta_results_dir, showWarnings = FALSE, recursive = TRUE)



# =====================================
# Define a function for meta-analysis #
# =====================================
# Step1 MR: Continuous outcome -> sm = "MD"
# Step2 MR: Binary outcome -> sm = "OR"

perform_Step1MR_meta_analysis <- function(df) {

  # Handling cases based on the number of cohorts with available MR results.
  if (nrow(df) == 1) {
    # Do not perform meta-analysis; directly extract the values from that single row
    result <- data.frame(
      meta_cohort = df$cohort[1],
      beta = df$beta[1],
      se = df$se[1],
      pval = df$pval[1],
      # Heterogeneity cannot be calculated for a single study, so set to NA
      Q_pval = NA_real_,
      I2 = NA_real_
    )

  } else {
    # Perform the meta-analysis using metagen
    meta_result <- metagen(
      TE = df$beta,
      seTE = df$se,
      sm = "MD",
      common = TRUE,  
      random = TRUE,
      method.tau = "REML"
    )

    # Extract the results from the fixed-effect model and heterogeneity statistics
    result <- data.frame(
      meta_cohort = if (nrow(df) == 2) {paste(sort(df$cohort), collapse = "+")} else {"All"},
      beta = meta_result$TE.fixed,
      se = meta_result$seTE.fixed,
      pval = meta_result$pval.fixed,
      beta_random = meta_result$TE.random,
      se_random = meta_result$seTE.random,
      pval_random = meta_result$pval.random,
      Q_pval = meta_result$pval.Q,
      I2 = meta_result$I2
    )
  }

  # Return the final result list
  return(result)
}


perform_Step2MR_meta_analysis <- function(df) {

  # Handling cases based on the number of cohorts with available MR results.
  if (nrow(df) == 1) {
    # Do not perform meta-analysis; directly extract the values from that single row
    result <- data.frame(
      meta_cohort = df$cohort[1],
      beta = df$beta[1],
      se = df$se[1],
      pval = df$pval[1],
      # Heterogeneity cannot be calculated for a single study, so set to NA
      Q_pval = NA_real_,
      I2 = NA_real_
    )

  } else {
    # Perform the meta-analysis using metagen
    meta_result <- metagen(
      TE = df$beta,
      seTE = df$se,
      sm = "OR",
      common = TRUE,  
      random = TRUE,
      method.tau = "REML"
    )

    # Extract the results from the fixed-effect model and heterogeneity statistics
    result <- data.frame(
      meta_cohort = if (nrow(df) == 2) {paste(sort(df$cohort), collapse = "+")} else {"All"},
      beta = meta_result$TE.fixed,
      se = meta_result$seTE.fixed,
      pval = meta_result$pval.fixed,
      beta_random = meta_result$TE.random,
      se_random = meta_result$seTE.random,
      pval_random = meta_result$pval.random,
      Q_pval = meta_result$pval.Q,
      I2 = meta_result$I2
    )
  }

  # Return the final result list
  return(result)
}



# =========================================
# Perform meta-analysis of MR-IVW Results #
# =========================================
# --- Step1 MR ---
list_Step1MR_results_each_cohort <- list()
list_Step1MR_meta_results <- list()

CLSA_Step1MR_result_df <- vroom(file.path(analysis_dir, "CLSA/MR_Results_Summary/CLSA_Step1MR_Results.tsv"))
METSIM_Step1MR_result_df <- vroom(file.path(analysis_dir, "METSIM/MR_Results_Summary/METSIM_Step1MR_Results.tsv"))


for (i in 1:nrow(all_Metabolite_ID_map)) {

  CLSA_GCST_num <- all_Metabolite_ID_map$CLSA_GCST_num[i]
  Metabolites_CLSA <- all_Metabolite_ID_map$Metabolites_CLSA[i]
  Metabolon_ID <- all_Metabolite_ID_map$Metabolon_ID[i]
  Metabolites_METSIM <- all_Metabolite_ID_map$Metabolites_METSIM[i]


  # MR (IVW or Wald ratio) results of each cohort (For cohorts where the MR analysis could not be performed, the result is an empty data frame.)
  MR_CLSA <- CLSA_Step1MR_result_df %>%
    filter(ID == CLSA_GCST_num) %>% 
    mutate(
      beta = coalesce(IVW_beta, Wald_ratio_beta),
      se   = coalesce(IVW_se,   Wald_ratio_se),
      beta_per_doubling = coalesce(IVW_beta_per_doubling, Wald_ratio_beta_per_doubling),
      se_per_doubling   = coalesce(IVW_se_per_doubling,   Wald_ratio_se_per_doubling),
      pval = coalesce(IVW_pval, Wald_ratio_pval),
      cohort = "CLSA"
    ) %>%
    select(cohort, beta, se, beta_per_doubling, se_per_doubling, pval)

  MR_METSIM <- METSIM_Step1MR_result_df %>%
    filter(ID == Metabolon_ID) %>% 
    mutate(
      beta = coalesce(IVW_beta, Wald_ratio_beta),
      se   = coalesce(IVW_se,   Wald_ratio_se),
      beta_per_doubling = coalesce(IVW_beta_per_doubling, Wald_ratio_beta_per_doubling),
      se_per_doubling   = coalesce(IVW_se_per_doubling,   Wald_ratio_se_per_doubling),
      pval = coalesce(IVW_pval, Wald_ratio_pval),
      cohort = "METSIM"
    ) %>%
    select(cohort, beta, se, beta_per_doubling, se_per_doubling, pval)


  # Combine the results from the three cohorts
  MR_results <- bind_rows(MR_CLSA, MR_METSIM)


  # --- Only if at least one MR was successful, perform the following steps ---
  if (nrow(MR_results) > 0) {
    
    # Perform meta-analysis
    MR_meta_result <- perform_Step1MR_meta_analysis(MR_results)


    # For binary exposures, convert MR estimates to represent the change
    # in the outcome per doubling of the exposure odds.
    MR_meta_result <- MR_meta_result %>%
      mutate(
        beta_per_doubling  = beta * log(2),
        se_per_doubling = se * log(2)
      ) %>%
    relocate(beta_per_doubling, .after = se) %>%
    relocate(se_per_doubling, .after = beta_per_doubling)

    if (all(c("beta_random", "se_random") %in% colnames(MR_meta_result))) {
      MR_meta_result <- MR_meta_result %>%
        mutate(
          beta_per_doubling_random = beta_random * log(2),
          se_per_doubling_random   = se_random * log(2)
        ) %>%
        relocate(beta_per_doubling_random, .after = se_random) %>%
        relocate(se_per_doubling_random, .after = beta_per_doubling_random)
    }


    # For traits with MR results from two or more cohorts, append the meta-analysis
    # result as an additional row to the per-cohort results list.
    if (nrow(MR_results) >= 2) {

      meta_row <- data.frame(
        cohort = "Meta-analysis",
        beta = MR_meta_result$beta,
        se = MR_meta_result$se,
        beta_per_doubling = MR_meta_result$beta_per_doubling,
        se_per_doubling = MR_meta_result$se_per_doubling,
        pval = MR_meta_result$pval
      )

      MR_results <- bind_rows(MR_results, meta_row)

    }

    # Add Metabolite information columns
    Metabolite_columns <- data.frame(
      CLSA_GCST_num = CLSA_GCST_num,
      Metabolites_CLSA = Metabolites_CLSA,
      Metabolon_ID = Metabolon_ID,
      Metabolites_METSIM = Metabolites_METSIM
    )

    Metabolite_MR_results <- cbind(Metabolite_columns, MR_results)
    Metabolite_MR_meta_result <- cbind(Metabolite_columns, MR_meta_result)


    # Store the results in the lists 
    list_Step1MR_results_each_cohort[[i]] <- Metabolite_MR_results
    list_Step1MR_meta_results[[i]] <- Metabolite_MR_meta_result

  }
}

# Combine all elements of the lists into a dataframe
Step1MR_results_each_cohort <- bind_rows(list_Step1MR_results_each_cohort)
Step1MR_meta_results <- bind_rows(list_Step1MR_meta_results)


# Export the results
write_tsv(Step1MR_results_each_cohort,
          file = file.path(meta_results_dir, "Step1MR_Results_by_Cohort.tsv"))

write_tsv(Step1MR_meta_results,
          file = file.path(meta_results_dir, "Step1MR_MetaAnalysis_Results.tsv"))




# --- Step1 MR Steiger-filtered IVW ---
list_Step1MR_Steiger_results_each_cohort <- list()
list_Step1MR_Steiger_meta_results <- list()



for (i in 1:nrow(all_Metabolite_ID_map)) {

  CLSA_GCST_num <- all_Metabolite_ID_map$CLSA_GCST_num[i]
  Metabolites_CLSA <- all_Metabolite_ID_map$Metabolites_CLSA[i]
  Metabolon_ID <- all_Metabolite_ID_map$Metabolon_ID[i]
  Metabolites_METSIM <- all_Metabolite_ID_map$Metabolites_METSIM[i]


  # MR (IVW or Wald ratio) results of each cohort (For cohorts where the MR analysis could not be performed, the result is an empty data frame.)
  MR_CLSA <- CLSA_Step1MR_result_df %>%
    filter(ID == CLSA_GCST_num) %>% 
    mutate(
      beta = coalesce(Steiger_beta),
      se   = coalesce(Steiger_se),
      beta_per_doubling = coalesce(Steiger_beta_per_doubling),
      se_per_doubling   = coalesce(Steiger_se_per_doubling),
      pval = coalesce(Steiger_pval),
      cohort = "CLSA"
    ) %>%
    select(cohort, beta, se, beta_per_doubling, se_per_doubling, pval)

  MR_METSIM <- METSIM_Step1MR_result_df %>%
    filter(ID == Metabolon_ID) %>% 
    mutate(
      beta = coalesce(Steiger_beta),
      se   = coalesce(Steiger_se),
      beta_per_doubling = coalesce(Steiger_beta_per_doubling),
      se_per_doubling   = coalesce(Steiger_se_per_doubling),
      pval = coalesce(Steiger_pval),
      cohort = "METSIM"
    ) %>%
    select(cohort, beta, se, beta_per_doubling, se_per_doubling, pval)


  # Combine the results from the three cohorts
  MR_results <- bind_rows(MR_CLSA, MR_METSIM)


  # --- Only if at least one MR was successful, perform the following steps ---
  if (nrow(MR_results) > 0) {
    
    # Perform meta-analysis
    MR_meta_result <- perform_Step1MR_meta_analysis(MR_results)


    # For binary exposures, convert MR estimates to represent the change
    # in the outcome per doubling of the exposure odds.
    MR_meta_result <- MR_meta_result %>%
      mutate(
        beta_per_doubling  = beta * log(2),
        se_per_doubling = se * log(2)
      ) %>%
    relocate(beta_per_doubling, .after = se) %>%
    relocate(se_per_doubling, .after = beta_per_doubling)

    if (all(c("beta_random", "se_random") %in% colnames(MR_meta_result))) {
      MR_meta_result <- MR_meta_result %>%
        mutate(
          beta_per_doubling_random = beta_random * log(2),
          se_per_doubling_random   = se_random * log(2)
        ) %>%
        relocate(beta_per_doubling_random, .after = se_random) %>%
        relocate(se_per_doubling_random, .after = beta_per_doubling_random)
    }


    # For traits with MR results from two or more cohorts, append the meta-analysis
    # result as an additional row to the per-cohort results list.
    if (nrow(MR_results) >= 2) {

      meta_row <- data.frame(
        cohort = "Meta-analysis",
        beta = MR_meta_result$beta,
        se = MR_meta_result$se,
        beta_per_doubling = MR_meta_result$beta_per_doubling,
        se_per_doubling = MR_meta_result$se_per_doubling,
        pval = MR_meta_result$pval
      )

      MR_results <- bind_rows(MR_results, meta_row)

    }

    # Add Metabolite information columns
    Metabolite_columns <- data.frame(
      CLSA_GCST_num = CLSA_GCST_num,
      Metabolites_CLSA = Metabolites_CLSA,
      Metabolon_ID = Metabolon_ID,
      Metabolites_METSIM = Metabolites_METSIM
    )

    Metabolite_MR_results <- cbind(Metabolite_columns, MR_results)
    Metabolite_MR_meta_result <- cbind(Metabolite_columns, MR_meta_result)


    # Store the results in the lists 
    list_Step1MR_Steiger_results_each_cohort[[i]] <- Metabolite_MR_results
    list_Step1MR_Steiger_meta_results[[i]] <- Metabolite_MR_meta_result

  }
}

# Combine all elements of the lists into a dataframe
Step1MR_Steiger_results_each_cohort <- bind_rows(list_Step1MR_Steiger_results_each_cohort)
Step1MR_Steiger_meta_results <- bind_rows(list_Step1MR_Steiger_meta_results)


# Export the results
write_tsv(Step1MR_Steiger_results_each_cohort,
          file = file.path(meta_results_dir, "Step1MR_SteigerFilteredIVW_Results_by_Cohort.tsv"))

write_tsv(Step1MR_Steiger_meta_results,
          file = file.path(meta_results_dir, "Step1MR_SteigerFilteredIVW_MetaAnalysis_Results.tsv"))




# --- Step2 MR ---
list_Step2MR_results_each_cohort <- list()
list_Step2MR_meta_results <- list()

CLSA_Step2MR_result_df <- vroom(file.path(analysis_dir, "CLSA/MR_Results_Summary/CLSA_Step2MR_Results.tsv"))
METSIM_Step2MR_result_df <- vroom(file.path(analysis_dir, "METSIM/MR_Results_Summary/METSIM_Step2MR_Results.tsv"))


for (i in 1:nrow(all_Metabolite_ID_map)) {

  CLSA_GCST_num <- all_Metabolite_ID_map$CLSA_GCST_num[i]
  Metabolites_CLSA <- all_Metabolite_ID_map$Metabolites_CLSA[i]
  Metabolon_ID <- all_Metabolite_ID_map$Metabolon_ID[i]
  Metabolites_METSIM <- all_Metabolite_ID_map$Metabolites_METSIM[i]


  # MR (IVW or Wald ratio) results of each cohort (For cohorts where the MR analysis could not be performed, the result is an empty data frame.)
  MR_CLSA <- CLSA_Step2MR_result_df %>%
    filter(ID == CLSA_GCST_num) %>% 
    mutate(
      beta = coalesce(IVW_beta, Wald_ratio_beta),
      se   = coalesce(IVW_se,   Wald_ratio_se),
      pval = coalesce(IVW_pval, Wald_ratio_pval),
      cohort = "CLSA"
    ) %>%
    select(cohort, beta, se, pval)

  MR_METSIM <- METSIM_Step2MR_result_df %>%
    filter(ID == Metabolon_ID) %>% 
    mutate(
      beta = coalesce(IVW_beta, Wald_ratio_beta),
      se   = coalesce(IVW_se,   Wald_ratio_se),
      pval = coalesce(IVW_pval, Wald_ratio_pval),
      cohort = "METSIM"
    ) %>%
    select(cohort, beta, se, pval)


  # Combine the results from the three cohorts
  MR_results <- bind_rows(MR_CLSA, MR_METSIM)


  # --- Only if at least one MR was successful, perform the following steps ---
  if (nrow(MR_results) > 0) {
    
    # Perform meta-analysis
    MR_meta_result <- perform_Step2MR_meta_analysis(MR_results)

    if (nrow(MR_results) >= 2) {

      # For traits with MR results from two or more cohorts, append the meta-analysis
      # result as an additional row to the per-cohort results list.
      meta_row <- data.frame(
        cohort = "Meta-analysis",
        beta = MR_meta_result$beta,
        se = MR_meta_result$se,
        pval = MR_meta_result$pval
      )

      MR_results <- bind_rows(MR_results, meta_row)

    }

    # Add Metabolite information columns
    Metabolite_columns <- data.frame(
      CLSA_GCST_num = CLSA_GCST_num,
      Metabolites_CLSA = Metabolites_CLSA,
      Metabolon_ID = Metabolon_ID,
      Metabolites_METSIM = Metabolites_METSIM
    )

    Metabolite_MR_results <- cbind(Metabolite_columns, MR_results)
    Metabolite_MR_meta_result <- cbind(Metabolite_columns, MR_meta_result)


    # Store the results in the lists 
    list_Step2MR_results_each_cohort[[i]] <- Metabolite_MR_results
    list_Step2MR_meta_results[[i]] <- Metabolite_MR_meta_result

  }
}


# Combine all elements of the lists into a dataframe
Step2MR_results_each_cohort <- bind_rows(list_Step2MR_results_each_cohort)
Step2MR_meta_results <- bind_rows(list_Step2MR_meta_results)


# Export the results
write_tsv(Step2MR_results_each_cohort,
          file = file.path(meta_results_dir, "Step2MR_Results_by_Cohort.tsv"))

write_tsv(Step2MR_meta_results,
          file = file.path(meta_results_dir, "Step2MR_MetaAnalysis_Results.tsv"))



# --- Step2 MR Steiger-filtered IVW ---
list_Step2MR_Steiger_results_each_cohort <- list()
list_Step2MR_Steiger_meta_results <- list()



for (i in 1:nrow(all_Metabolite_ID_map)) {

  CLSA_GCST_num <- all_Metabolite_ID_map$CLSA_GCST_num[i]
  Metabolites_CLSA <- all_Metabolite_ID_map$Metabolites_CLSA[i]
  Metabolon_ID <- all_Metabolite_ID_map$Metabolon_ID[i]
  Metabolites_METSIM <- all_Metabolite_ID_map$Metabolites_METSIM[i]


  # MR (IVW or Wald ratio) results of each cohort (For cohorts where the MR analysis could not be performed, the result is an empty data frame.)
  MR_CLSA <- CLSA_Step2MR_result_df %>%
    filter(ID == CLSA_GCST_num) %>% 
    mutate(
      beta = coalesce(Steiger_beta),
      se   = coalesce(Steiger_se),
      pval = coalesce(Steiger_pval),
      cohort = "CLSA"
    ) %>%
    select(cohort, beta, se, pval)

  MR_METSIM <- METSIM_Step2MR_result_df %>%
    filter(ID == Metabolon_ID) %>% 
    mutate(
      beta = coalesce(Steiger_beta),
      se   = coalesce(Steiger_se),
      pval = coalesce(Steiger_pval),
      cohort = "METSIM"
    ) %>%
    select(cohort, beta, se, pval)


  # Combine the results from the three cohorts
  MR_results <- bind_rows(MR_CLSA, MR_METSIM)


  # --- Only if at least one MR was successful, perform the following steps ---
  if (nrow(MR_results) > 0) {
    
    # Perform meta-analysis
    MR_meta_result <- perform_Step2MR_meta_analysis(MR_results)


    # For traits with MR results from two or more cohorts, append the meta-analysis
    # result as an additional row to the per-cohort results list.
    if (nrow(MR_results) >= 2) {

      meta_row <- data.frame(
        cohort = "Meta-analysis",
        beta = MR_meta_result$beta,
        se = MR_meta_result$se,
        pval = MR_meta_result$pval
      )

      MR_results <- bind_rows(MR_results, meta_row)

    }

    # Add Metabolite information columns
    Metabolite_columns <- data.frame(
      CLSA_GCST_num = CLSA_GCST_num,
      Metabolites_CLSA = Metabolites_CLSA,
      Metabolon_ID = Metabolon_ID,
      Metabolites_METSIM = Metabolites_METSIM
    )

    Metabolite_MR_results <- cbind(Metabolite_columns, MR_results)
    Metabolite_MR_meta_result <- cbind(Metabolite_columns, MR_meta_result)


    # Store the results in the lists 
    list_Step2MR_Steiger_results_each_cohort[[i]] <- Metabolite_MR_results
    list_Step2MR_Steiger_meta_results[[i]] <- Metabolite_MR_meta_result

  }
}

# Combine all elements of the lists into a dataframe
Step2MR_Steiger_results_each_cohort <- bind_rows(list_Step2MR_Steiger_results_each_cohort)
Step2MR_Steiger_meta_results <- bind_rows(list_Step2MR_Steiger_meta_results)


# Export the results
write_tsv(Step2MR_Steiger_results_each_cohort,
          file = file.path(meta_results_dir, "Step2MR_SteigerFilteredIVW_Results_by_Cohort.tsv"))

write_tsv(Step2MR_Steiger_meta_results,
          file = file.path(meta_results_dir, "Step2MR_SteigerFilteredIVW_MetaAnalysis_Results.tsv"))

