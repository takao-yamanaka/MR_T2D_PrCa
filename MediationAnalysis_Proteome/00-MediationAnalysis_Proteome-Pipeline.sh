cd ~/MR_T2D_PrCa


# ==================================
# Data preparation for two-step MR #
# ==================================
# 1. Select SNPs to be used as IVs for candidate mediators.
#    In the proteome analysis, IVs were obtained by LD clumping cis-pQTLs
#    located within ±1 Mb of the transcription start site of the gene
#    encoding each protein.
# 2. Prepare exposure and outcome data for each step.
#
# Outputs are stored in "MediationAnalysis_Proteome".

bash MediationAnalysis_Proteome/01-MediationAnalysis_Proteome-DataPreparation_SelectProteomeIVs.sh
bash MediationAnalysis_Proteome/02-MediationAnalysis_Proteome-DataPreparation_ExtractOutcomeData.sh


# ======================================
# Perform each step of the MR analysis #
# ======================================
# Run MR for all candidate mediators at each step in advance
# (in the actual two-step MR, only traits that pass the criteria at each step are used).

# Step 1 MR
Rscript MediationAnalysis_Proteome/03-MediationAnalysis_Proteome-Step1MR.R
Rscript MediationAnalysis_Proteome/04-MediationAnalysis_Proteome-Step1MR_SteigerFiltering.R

# Step 2 MR
Rscript MediationAnalysis_Proteome/05-MediationAnalysis_Proteome-Step2MR.R
Rscript MediationAnalysis_Proteome/06-MediationAnalysis_Proteome-Step2MR_SteigerFiltering.R


# ========================================
# Summarize each step of the MR analysis #
# ========================================
# Summarize MR results for all traits at each step.
#
# Outputs are stored in "MediationAnalysis_Proteome/MR_Results_Summary".

Rscript MediationAnalysis_Proteome/07-MediationAnalysis_Proteome-SummarizeResults.R


# ============================================
# Meta-analysis of MR results across cohorts #
# ============================================
# 1. Create a list of proteins overlapping across the three cohorts.
# Outputs are stored in "MediationAnalysis_Proteome/MetaAnalysis/ProteinID_MappingTable".

Rscript MediationAnalysis_Proteome/08-MediationAnalysis_Proteome-MetaAnalysis-ProteinCode_MappingTable.R

# 2. For proteins measured in two or more cohorts, MR-IVW estimates were
#    meta-analyzed using a fixed-effect model. For proteins measured in only
#    one cohort, the IVW estimate from that cohort was used as is.
# Outputs are stored in "MediationAnalysis_Proteome/MetaAnalysis/MetaAnalysis_Results".

Rscript MediationAnalysis_Proteome/09-MediationAnalysis_Proteome-MetaAnalysis-Perform_MetaAnalysis.R



# =====================
# Perform Two-step MR #
# =====================
# Identify high-confidence mediator candidates using two-step MR.
# Traits were carried forward only if they met the following criteria at each step:
# 1. Step 1: Significant after FDR correction in MR (qval < 0.05)
# 2. Step 1 sensitivity analyses: no evidence of heterogeneity (I^2 > 50%) or
#    horizontal pleiotropy (Egger's intercept pval < 0.05), and
#    Steiger-filtered IVW was significant after FDR correction
# 3. Step 2: Significant after FDR correction in MR (qval < 0.05)
# 4. Step 2 sensitivity analyses: no evidence of heterogeneity (I^2 > 50%) or
#    horizontal pleiotropy (Egger's intercept pval < 0.05), and
#    Steiger-filtered IVW was significant after FDR correction
# 5. The mediation effect (β_Step1 × β_Step2) is negative
#
# Outputs are stored in "MediationAnalysis_Proteome/MetaAnalysis/TwoStepMR_Results".

Rscript MediationAnalysis_Proteome/10-MediationAnalysis_Proteome-TwoStepMR.R


# ========================
# Colocalization analysis #
# ========================
# Perform additional colocalization analyses for proteins that were significant
# in the two-step MR.
# Outputs are stored in "MediationAnalysis_Proteome/Colocalization".

Rscript MediationAnalysis_Proteome/11-MediationAnalysis_Proteome-Colocalization.R


# ====================================
# Forest plot of two-step MR results #
# ====================================
Rscript MediationAnalysis_Proteome/12-MediationAnalysis_Proteome-ForestPlot.R
Rscript MediationAnalysis_Proteome/12-MediationAnalysis_Proteome-ForestPlot.R --coloc-supported-only

