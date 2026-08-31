library(dplyr)
library(stringr)
library(vroom)
library(magrittr)


# =================================
# Variable and directory settings #
# =================================
Step1MR_results_dir <- "MediationAnalysis_SexHormones/Step1MR/Results"
Step2MR_results_dir <- "MediationAnalysis_SexHormones/Step2MR/Results"
MR_summary_dir <- "MediationAnalysis_SexHormones/MR_Results_Summary"

dir.create(MR_summary_dir, showWarnings = FALSE, recursive = TRUE)


GWAS_list <- vroom("MediationAnalysis_SexHormones/SexHormones_GWAS_Samplesize.txt")




# ======================
# Summarize MR Results #
# ======================
# Step1 MR
Step1MR_result_df <- data.frame()

for (i in 1:nrow(GWAS_list)) {

    population <- GWAS_list$population[i]
    category <- GWAS_list$category[i]
    trait <- GWAS_list$trait[i]
    filename_prefix <- GWAS_list$filename_prefix[i]

    # MR result file
    OR_file <- file.path(Step1MR_results_dir, "MR", paste0(filename_prefix, "_MR.txt"))
    Hetero_file <- file.path(Step1MR_results_dir, "Hetero", paste0(filename_prefix, "_Hetero.txt"))
    Pleio_file <- file.path(Step1MR_results_dir, "Pleio", paste0(filename_prefix, "_Pleio.txt"))
    Steiger_file <- file.path(Step1MR_results_dir, "SteigerFiltering", "MR", paste0(filename_prefix, "_SteigerFilteringMR.txt"))

    if (file.exists(OR_file)) {

        # ==================
        # Effect size data #
        # ==================
        OR_dat <- vroom(OR_file)

        # Nunber of SNPs used in MR
        nsnp <- OR_dat$nsnp[OR_dat$method=="Inverse variance weighted" | OR_dat$method=="Wald ratio"]

        # MR-IVW
        IVW_idx <- which(OR_dat$method == "Inverse variance weighted")
        IVW_beta   <- if (length(IVW_idx) > 0) OR_dat$beta[IVW_idx] else NA
        IVW_se  <- if (length(IVW_idx) > 0) OR_dat$se[IVW_idx] else NA
        IVW_beta_per_doubling   <- if (length(IVW_idx) > 0) OR_dat$beta_per_doubling[IVW_idx] else NA
        IVW_se_per_doubling  <- if (length(IVW_idx) > 0) OR_dat$se_per_doubling[IVW_idx] else NA
        IVW_pval <- if (length(IVW_idx) > 0) OR_dat$pval[IVW_idx] else NA

        # MR-Egger
        Egger_idx <- which(OR_dat$method == "MR Egger")
        MR_Egger_beta   <- if (length(Egger_idx) > 0) OR_dat$beta[Egger_idx] else NA
        MR_Egger_se  <- if (length(Egger_idx) > 0) OR_dat$se[Egger_idx] else NA
        MR_Egger_beta_per_doubling   <- if (length(Egger_idx) > 0) OR_dat$beta_per_doubling[Egger_idx] else NA
        MR_Egger_se_per_doubling  <- if (length(Egger_idx) > 0) OR_dat$se_per_doubling[Egger_idx] else NA
        MR_Egger_pval <- if (length(Egger_idx) > 0) OR_dat$pval[Egger_idx] else NA

        # Weighted median
        WM_idx <- which(OR_dat$method == "Weighted median")
        WM_beta   <- if (length(WM_idx) > 0) OR_dat$beta[WM_idx] else NA
        WM_se  <- if (length(WM_idx) > 0) OR_dat$se[WM_idx] else NA
        WM_beta_per_doubling   <- if (length(WM_idx) > 0) OR_dat$beta_per_doubling[WM_idx] else NA
        WM_se_per_doubling  <- if (length(WM_idx) > 0) OR_dat$se_per_doubling[WM_idx] else NA
        WM_pval <- if (length(WM_idx) > 0) OR_dat$pval[WM_idx] else NA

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
        if (file.exists(Pleio_file)) {

            Pleio_dat <- vroom(Pleio_file)
            Egger_intercept_pval <- Pleio_dat$pval

        } else {
            Egger_intercept_pval <- NA
        }


        # ==============================
        # Steiger-filtered IVW results #
        # ==============================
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
        MR_result <- data.frame(population = population,
                                category = category,
                                trait = trait,
                                n_IVs = nsnp,
                                IVW_beta = IVW_beta,
                                IVW_se = IVW_se,
                                IVW_beta_per_doubling = IVW_beta_per_doubling,
                                IVW_se_per_doubling = IVW_se_per_doubling,
                                IVW_pval = IVW_pval,
                                MR_Egger_beta = MR_Egger_beta,
                                MR_Egger_se = MR_Egger_se,
                                MR_Egger_beta_per_doubling = MR_Egger_beta_per_doubling,
                                MR_Egger_se_per_doubling = MR_Egger_se_per_doubling,
                                MR_Egger_pval = MR_Egger_pval,
                                WM_beta = WM_beta,
                                WM_se = WM_se,
                                WM_beta_per_doubling = WM_beta_per_doubling,
                                WM_se_per_doubling = WM_se_per_doubling,
                                WM_pval = WM_pval,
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

        Step1MR_result_df = rbind(Step1MR_result_df, MR_result)                        
    }
}

write.table(Step1MR_result_df, 
            file = file.path(MR_summary_dir, 
                             "Step1MR_Results.tsv"), 
            sep='\t', quote=F, row.names=F)


# Step2 MR
Step2MR_result_df <- data.frame()

for (i in 1:nrow(GWAS_list)) {

    population <- GWAS_list$population[i]
    category <- GWAS_list$category[i]
    trait <- GWAS_list$trait[i]
    filename_prefix <- GWAS_list$filename_prefix[i]

    # MR result file
    OR_file <- file.path(Step2MR_results_dir, "MR", paste0(filename_prefix, "_MR.txt"))
    Hetero_file <- file.path(Step2MR_results_dir, "Hetero", paste0(filename_prefix, "_Hetero.txt"))
    Pleio_file <- file.path(Step2MR_results_dir, "Pleio", paste0(filename_prefix, "_Pleio.txt"))
    Steiger_file <- file.path(Step1MR_results_dir, "SteigerFiltering", "MR", paste0(filename_prefix, "_SteigerFilteringMR.txt"))


    if (file.exists(OR_file)) {

        # ==================
        # Effect size data #
        # ==================
        OR_dat <- vroom(OR_file)

        # Nunber of SNPs used in MR
        nsnp <- OR_dat$nsnp[OR_dat$method=="Inverse variance weighted" | OR_dat$method=="Wald ratio"]

        # MR-IVW
        IVW_idx <- which(OR_dat$method == "Inverse variance weighted")
        IVW_beta   <- if (length(IVW_idx) > 0) OR_dat$beta[IVW_idx] else NA
        IVW_se  <- if (length(IVW_idx) > 0) OR_dat$se[IVW_idx] else NA
        IVW_pval <- if (length(IVW_idx) > 0) OR_dat$pval[IVW_idx] else NA

        # MR-Egger
        Egger_idx <- which(OR_dat$method == "MR Egger")
        MR_Egger_beta   <- if (length(Egger_idx) > 0) OR_dat$beta[Egger_idx] else NA
        MR_Egger_se  <- if (length(Egger_idx) > 0) OR_dat$se[Egger_idx] else NA
        MR_Egger_pval <- if (length(Egger_idx) > 0) OR_dat$pval[Egger_idx] else NA

        # Weighted median
        WM_idx <- which(OR_dat$method == "Weighted median")
        WM_beta   <- if (length(WM_idx) > 0) OR_dat$beta[WM_idx] else NA
        WM_se  <- if (length(WM_idx) > 0) OR_dat$se[WM_idx] else NA
        WM_pval <- if (length(WM_idx) > 0) OR_dat$pval[WM_idx] else NA

        # Wald ratio (when n_IV == 1)
        Wald_ratio_idx <- which(OR_dat$method == "Wald ratio")
        Wald_ratio_beta   <- if (length(Wald_ratio_idx) > 0) OR_dat$beta[Wald_ratio_idx] else NA
        Wald_ratio_se  <- if (length(Wald_ratio_idx) > 0) OR_dat$se[Wald_ratio_idx] else NA
        Wald_ratio_pval <- if (length(Wald_ratio_idx) > 0) OR_dat$pval[Wald_ratio_idx] else NA


        # ====================
        # Heterogeneity data #
        # ====================   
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
        if (file.exists(Pleio_file)) {

        Pleio_dat <- vroom(Pleio_file)
        Egger_intercept_pval <- Pleio_dat$pval

        } else {
        Egger_intercept_pval <- NA
        }


        # ==============================
        # Steiger-filtered IVW results #
        # ==============================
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
        MR_result <- data.frame(population = population,
                                category = category,
                                trait = trait,
                                n_IVs = nsnp,
                                IVW_beta = IVW_beta,
                                IVW_se = IVW_se,
                                IVW_pval = IVW_pval,
                                MR_Egger_beta = MR_Egger_beta,
                                MR_Egger_se = MR_Egger_se,
                                MR_Egger_pval = MR_Egger_pval,
                                WM_beta = WM_beta,
                                WM_se = WM_se,
                                WM_pval = WM_pval,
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

        Step2MR_result_df = rbind(Step2MR_result_df, MR_result)                        
    }
}

write.table(Step2MR_result_df, 
            file = file.path(MR_summary_dir, 
                             "Step2MR_Results.tsv"), 
            sep='\t', quote=F, row.names=F)

