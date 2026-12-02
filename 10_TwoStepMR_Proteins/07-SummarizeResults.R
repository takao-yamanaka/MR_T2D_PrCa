# One row per protein and step
library(dplyr)
library(stringr)
library(vroom)
library(magrittr)


# =================================
# Variable and directory settings #
# =================================
base_dir <- Sys.getenv("MR_BASE", "10_TwoStepMR_Proteins")
Step1MR_results_dir <- file.path(base_dir, "Step1MR/Results")
Step2MR_results_dir <- file.path(base_dir, "Step2MR/Results")
MR_summary_dir <- file.path(base_dir, "MR_Results_Summary")

dir.create(MR_summary_dir, showWarnings = FALSE, recursive = TRUE)


# =======================
# Summary of MR Results #
# =======================
# Step1 MR
# MR result files
OR_files_dir <- file.path(Step1MR_results_dir, "MR")
Hetero_files_dir <- file.path(Step1MR_results_dir, "Hetero")
Pleio_files_dir <- file.path(Step1MR_results_dir, "Pleio")
Steiger_files_dir <- file.path(Step1MR_results_dir, "SteigerFiltering", "MR")

OR_files <- list.files(OR_files_dir, full.names = TRUE)

MR_result_df <- data.frame()


for (OR_file in OR_files) {

  # Mediator ID
  ID <- str_remove(basename(OR_file), "_MR.txt")

  # ==================
  # Effect size data #
  # ==================
  OR_dat <- vroom(OR_file)

  # Number of SNPs used in MR
  nsnp <- OR_dat$nsnp[OR_dat$method=="Inverse variance weighted" | OR_dat$method=="Wald ratio"]

  # MR-IVW
  IVW_idx <- which(OR_dat$method == "Inverse variance weighted")
  IVW_beta   <- if (length(IVW_idx) > 0) OR_dat$beta[IVW_idx] else NA
  IVW_se  <- if (length(IVW_idx) > 0) OR_dat$se[IVW_idx] else NA
  IVW_beta_per_doubling   <- if (length(IVW_idx) > 0) OR_dat$beta_per_doubling[IVW_idx] else NA
  IVW_se_per_doubling  <- if (length(IVW_idx) > 0) OR_dat$se_per_doubling[IVW_idx] else NA
  IVW_pval <- if (length(IVW_idx) > 0) OR_dat$pval[IVW_idx] else NA

  # Wald ratio (when n_IV == 1)
  Wald_ratio_idx <- which(OR_dat$method == "Wald ratio")
  Wald_ratio_beta   <- if (length(Wald_ratio_idx) > 0) OR_dat$beta[Wald_ratio_idx] else NA
  Wald_ratio_se  <- if (length(Wald_ratio_idx) > 0) OR_dat$se[Wald_ratio_idx] else NA
  Wald_ratio_beta_per_doubling   <- if (length(Wald_ratio_idx) > 0) OR_dat$beta_per_doubling[Wald_ratio_idx] else NA
  Wald_ratio_se_per_doubling  <- if (length(Wald_ratio_idx) > 0) OR_dat$se_per_doubling[Wald_ratio_idx] else NA
  Wald_ratio_pval <- if (length(Wald_ratio_idx) > 0) OR_dat$pval[Wald_ratio_idx] else NA


  # ====================
  # Heterogeneity data #
  # ====================
  Hetero_file <- file.path(Hetero_files_dir, paste0(ID, "_Hetero.txt"))

  if (file.exists(Hetero_file)) {

    Hetero_dat <- vroom(Hetero_file)

    Hetero_IVW_idx <- which(Hetero_dat$method == "Inverse variance weighted")
    Q_pval <- if (length(Hetero_IVW_idx) > 0) Hetero_dat$Q_pval[Hetero_IVW_idx] else NA
    isquared  <- if (length(Hetero_IVW_idx) > 0) Hetero_dat$isquared[Hetero_IVW_idx] else NA

  } else {
      Q_pval <- isquared <- NA
  }

  # =================
  # Pleiotropy data #
  # =================
  Pleio_file <- file.path(Pleio_files_dir, paste0(ID, "_Pleio.txt"))

  if (file.exists(Pleio_file)) {

    Pleio_dat <- vroom(Pleio_file)
    Egger_intercept_pval <- Pleio_dat$pval

  } else {
    Egger_intercept_pval <- NA
  }

  # ==============================
  # Steiger-filtered IVW results #
  # ==============================
  Steiger_file <- file.path(Steiger_files_dir, paste0(ID, "_SteigerFilteringMR.txt"))

  if (file.exists(Steiger_file)) {

    Steiger_dat <- vroom(Steiger_file)
    n_IVs_after_Steiger_filtering <- Steiger_dat$nsnp
    Steiger_beta <- Steiger_dat$beta
    Steiger_se <- Steiger_dat$se
    Steiger_beta_per_doubling <- Steiger_dat$beta_per_doubling
    Steiger_se_per_doubling <- Steiger_dat$se_per_doubling
    Steiger_pval <- Steiger_dat$pval


  } else {

    n_IVs_after_Steiger_filtering <- NA
    Steiger_beta <- NA
    Steiger_se <- NA
    Steiger_beta_per_doubling <- NA
    Steiger_se_per_doubling <- NA
    Steiger_pval <- NA

  }


  # ====================
  # MR results summary #
  # ====================
  MR_result <- data.frame(ID = ID,
                          n_IVs = nsnp,
                          IVW_beta = IVW_beta,
                          IVW_se = IVW_se,
                          IVW_beta_per_doubling = IVW_beta_per_doubling,
                          IVW_se_per_doubling = IVW_se_per_doubling,
                          IVW_pval = IVW_pval,
                          Wald_ratio_beta = Wald_ratio_beta,
                          Wald_ratio_se = Wald_ratio_se,
                          Wald_ratio_beta_per_doubling = Wald_ratio_beta_per_doubling,
                          Wald_ratio_se_per_doubling = Wald_ratio_se_per_doubling,
                          Wald_ratio_pval = Wald_ratio_pval,
                          Q_pval = Q_pval,
                          isquared = isquared,
                          Egger_intercept_pval = Egger_intercept_pval,
                          n_IVs_after_Steiger_filtering = n_IVs_after_Steiger_filtering,
                          Steiger_beta = Steiger_beta,
                          Steiger_se = Steiger_se,
                          Steiger_beta_per_doubling = Steiger_beta_per_doubling,
                          Steiger_se_per_doubling = Steiger_se_per_doubling,
                          Steiger_pval = Steiger_pval
                          )


  MR_result_df = rbind(MR_result_df, MR_result)

}

write.table(MR_result_df,
            file = file.path(MR_summary_dir,
                             "Step1MR_Results.tsv"),
            sep='\t', quote=F, row.names=F)


# Step2 MR
# MR result files
OR_files_dir <- file.path(Step2MR_results_dir, "MR")
Hetero_files_dir <- file.path(Step2MR_results_dir, "Hetero")
Pleio_files_dir <- file.path(Step2MR_results_dir, "Pleio")
Steiger_files_dir <- file.path(Step2MR_results_dir, "SteigerFiltering", "MR")


OR_files <- list.files(OR_files_dir, full.names = TRUE)

MR_result_df <- data.frame()


for (OR_file in OR_files) {

  # Mediator ID
  ID <- str_remove(basename(OR_file), "_MR.txt")

  # ==================
  # Effect size data #
  # ==================
  OR_dat <- vroom(OR_file)

  # Number of SNPs used in MR
  nsnp <- OR_dat$nsnp[OR_dat$method=="Inverse variance weighted" | OR_dat$method=="Wald ratio"]

  # MR-IVW
  IVW_idx <- which(OR_dat$method == "Inverse variance weighted")
  IVW_beta   <- if (length(IVW_idx) > 0) OR_dat$beta[IVW_idx] else NA
  IVW_se  <- if (length(IVW_idx) > 0) OR_dat$se[IVW_idx] else NA
  IVW_pval <- if (length(IVW_idx) > 0) OR_dat$pval[IVW_idx] else NA

  # Wald ratio (when n_IV == 1)
  Wald_ratio_idx <- which(OR_dat$method == "Wald ratio")
  Wald_ratio_beta   <- if (length(Wald_ratio_idx) > 0) OR_dat$beta[Wald_ratio_idx] else NA
  Wald_ratio_se  <- if (length(Wald_ratio_idx) > 0) OR_dat$se[Wald_ratio_idx] else NA
  Wald_ratio_pval <- if (length(Wald_ratio_idx) > 0) OR_dat$pval[Wald_ratio_idx] else NA


  # ====================
  # Heterogeneity data #
  # ====================
  Hetero_file <- file.path(Hetero_files_dir, paste0(ID, "_Hetero.txt"))

  if (file.exists(Hetero_file)) {

    Hetero_dat <- vroom(Hetero_file)

    Hetero_IVW_idx <- which(Hetero_dat$method == "Inverse variance weighted")
    Q_pval <- if (length(Hetero_IVW_idx) > 0) Hetero_dat$Q_pval[Hetero_IVW_idx] else NA
    isquared  <- if (length(Hetero_IVW_idx) > 0) Hetero_dat$isquared[Hetero_IVW_idx] else NA

  } else {
      Q_pval <- isquared <- NA
  }

  # =================
  # Pleiotropy data #
  # =================
  Pleio_file <- file.path(Pleio_files_dir, paste0(ID, "_Pleio.txt"))

  if (file.exists(Pleio_file)) {

    Pleio_dat <- vroom(Pleio_file)
    Egger_intercept_pval <- Pleio_dat$pval

  } else {
    Egger_intercept_pval <- NA
  }

  # ==============================
  # Steiger-filtered IVW results #
  # ==============================
  Steiger_file <- file.path(Steiger_files_dir, paste0(ID, "_SteigerFilteringMR.txt"))

  if (file.exists(Steiger_file)) {

    Steiger_dat <- vroom(Steiger_file)
    n_IVs_after_Steiger_filtering <- Steiger_dat$nsnp
    Steiger_beta <- Steiger_dat$beta
    Steiger_se <- Steiger_dat$se
    Steiger_pval <- Steiger_dat$pval


  } else {

    n_IVs_after_Steiger_filtering <- NA
    Steiger_beta <- NA
    Steiger_se <- NA
    Steiger_pval <- NA

  }


  # ====================
  # MR results summary #
  # ====================
  MR_result <- data.frame(ID = ID,
                          n_IVs = nsnp,
                          IVW_beta = IVW_beta,
                          IVW_se = IVW_se,
                          IVW_pval = IVW_pval,
                          Wald_ratio_beta = Wald_ratio_beta,
                          Wald_ratio_se = Wald_ratio_se,
                          Wald_ratio_pval = Wald_ratio_pval,
                          Q_pval = Q_pval,
                          isquared = isquared,
                          Egger_intercept_pval = Egger_intercept_pval,
                          n_IVs_after_Steiger_filtering = n_IVs_after_Steiger_filtering,
                          Steiger_beta = Steiger_beta,
                          Steiger_se = Steiger_se,
                          Steiger_pval = Steiger_pval)


  MR_result_df = rbind(MR_result_df, MR_result)

}

write.table(MR_result_df,
            file = file.path(MR_summary_dir,
                             "Step2MR_Results.tsv"),
            sep='\t', quote=F, row.names=F)

