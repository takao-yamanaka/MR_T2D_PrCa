cd ~/MR_T2D_PrCa


# ==================================
# Data preparation for two-step MR #
# ==================================
# 1. Select SNPs to be used as IVs for candidate mediators.
# 2. Prepare exposure and outcome data for each step.
#
# Outputs are stored in "MediationAnalysis_Metabolome".

bash MediationAnalysis_Metabolome/01-MediationAnalysis_Metabolome-DataPreparation_SelectMetabolomeIVs.sh
bash MediationAnalysis_Metabolome/02-MediationAnalysis_Metabolome-DataPreparation_ExtractOutcomeData.sh


# ======================================
# Perform each step of the MR analysis #
# ======================================
# Run MR for all candidate mediators at each step in advance
# (in the actual two-step MR, only traits that pass the criteria at each step are used).

# Step 1 MR
Rscript MediationAnalysis_Metabolome/03-MediationAnalysis_Metabolome-Step1MR.R
Rscript MediationAnalysis_Metabolome/04-MediationAnalysis_Metabolome-Step1MR_SteigerFiltering.R

# Step 2 MR
Rscript MediationAnalysis_Metabolome/05-MediationAnalysis_Metabolome-Step2MR.R
Rscript MediationAnalysis_Metabolome/06-MediationAnalysis_Metabolome-Step2MR_SteigerFiltering.R


# ========================================
# Summarize each step of the MR analysis #
# ========================================
# Summarize MR results for all traits at each step.
#
# Outputs are stored in "MediationAnalysis_Metabolome/MR_Results_Summary".

Rscript MediationAnalysis_Metabolome/07-MediationAnalysis_Metabolome-SummarizeResults.R


# ============================================
# Meta-analysis of MR results across cohorts #
# ============================================
# 1. Create a list of metabolites overlapping across the two cohorts.
# Download Supplementary Tables from the paper:
# --- CLSA ---
# "Yiheng Chen, et al. Genomic atlas of the plasma metabolome prioritizes metabolites implicated in human diseases.
# Nature Genetics. 2023 January 12;55:44-53."
wget -O "MediationAnalysis_Metabolome/CLSA/ReferenceData/NatGenet_ChenY_2023_SupplementaryTables.xlsx" \
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01270-1/MediaObjects/41588_2022_1270_MOESM4_ESM.xlsx"

# --- METSIM ---
# "Xianyong Yin, et al. Genome-wide association studies of metabolites in Finnish men identify disease-relevant loci.
# Nature Communications. 2022 Mar 28;13(1):1644."
wget -O "MediationAnalysis_Metabolome/METSIM/ReferenceData/NatCommun_YinX_2022_SupplementaryTables.xlsx" \
   "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29143-5/MediaObjects/41467_2022_29143_MOESM4_ESM.xlsx"


Rscript MediationAnalysis_Metabolome/08-MediationAnalysis_Metabolome-MetaAnalysis_Metabolites_MappingTable.R


# 2. For metabolites measured in both cohorts, MR-IVW estimates were
#    meta-analyzed using a fixed-effect model. For metabolites measured in only
#    one cohort, the IVW estimate from that cohort was used as is.

Rscript MediationAnalysis_Metabolome/09-MediationAnalysis_Metabolome-MetaAnalysis_Perform_MetaAnalysis.R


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
# Outputs are stored in "MediationAnalysis_Metabolome/MetaAnalysis/TwoStepMR_Results".

Rscript MediationAnalysis_Metabolome/10-MediationAnalysis_Metabolome-TwoStepMR.R


# ========================
# Colocalization analysis #
# ========================
# Perform additional colocalization analyses for metabolites that were significant
# in the two-step MR.

Rscript MediationAnalysis_Metabolome/11-MediationAnalysis_Metabolome-Colocalization.R


# ====================================
# Forest plot of two-step MR results #
# ====================================
Rscript MediationAnalysis_Metabolome/12-MediationAnalysis_Metabolome-ForestPlot.R

