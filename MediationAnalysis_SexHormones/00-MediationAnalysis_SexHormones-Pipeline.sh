cd ~/MR_T2D_PrCa

# Check LDlink API token
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: LDLINK_TOKEN is not set."
    echo "Please set the LDLINK_TOKEN environment variable."
    exit 1
fi


# ==================================
# Data preparation for two-step MR #
# ==================================
# Outputs are stored in "MediationAnalysis_SexHormones".
# 1. Select SNPs to be used as IVs for candidate mediators
# 2. Prepare exposure and outcome data for each step
#
# Outputs are stored in "MediationAnalysis_SexHormones".

bash MediationAnalysis_SexHormones/01-MediationAnalysis_SexHormones-DataPreparation.sh



# ======================================
# Perform each step of the MR analysis #
# ======================================
# Run MR for all candidate mediators at each step in advance
# (in the actual two-step MR, only traits that pass the criteria at each step are used).

# Step 1 MR
Rscript MediationAnalysis_SexHormones/02-MediationAnalysis_SexHormones-Step1MR.R
Rscript MediationAnalysis_SexHormones/03-MediationAnalysis_SexHormones-Step1MR_SteigerFiltering.R

# Step 2 MR
Rscript MediationAnalysis_SexHormones/04-MediationAnalysis_SexHormones-Step2MR.R
Rscript MediationAnalysis_SexHormones/05-MediationAnalysis_SexHormones-Step2MR_SteigerFiltering.R



# ========================================
# Summarize each step of the MR analysis #
# ========================================
# Summarize MR results for all traits at each step
#
# Outputs are stored in "MediationAnalysis_SexHormones/MR_Results_Summary".

Rscript MediationAnalysis_SexHormones/06-MediationAnalysis_SexHormones-SummarizeResults.R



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

Rscript MediationAnalysis_SexHormones/07-MediationAnalysis_SexHormones-TwoStepMR.R




# ====================================
# Forest plot of two-step MR results #
# ====================================
Rscript MediationAnalysis_SexHormones/08-MediationAnalysis_SexHormones-ForestPlot.R

