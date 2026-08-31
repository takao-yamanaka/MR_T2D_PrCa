cd ~/MR_T2D_PrCa

# Check LDlink API token
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: LDLINK_TOKEN is not set."
    echo "Please set the LDLINK_TOKEN environment variable."
    exit 1
fi



# ====================================================================================
# Extract data for SNPs common to both T2D and BMI GWAS in each ancestral population #
# ====================================================================================

bash MVMR_BMI_adjusted/01-MVMR_BMI_adjusted-ExtractExposureCommonSNPs.sh


# =================================
# IV Selection for T2D & BMI MVMR #
# =================================
# 1. Extract SNPs associated with T2D or BMI at genome-wide significance (p < 5e-8).
# 2. Perform LD clumping on the SNPs from step 1 (±10,000 kb window, r² < 0.001), and use the resulting independent SNPs as IVs.
# 3. Obtain the summary statistics for the IV SNPs from the PrCa GWAS.
#    When a SNP is not present in the PrCa GWAS, it is replaced with a proxy SNP at r² > 0.8 if one is available.
# Outputs are stored in "MVMR_BMI_adjusted/ExposureData" and "MVMR_BMI_adjusted/OutcomeData".

bash MVMR_BMI_adjusted/02-MVMR_BMI_adjusted-SelectIVs.sh


# =================================
# MVMR analysis (T2D, BMI → PrCa) #
# =================================
# Outputs are stored in "MVMR_BMI_adjusted/Results"

Rscript MVMR_BMI_adjusted/03_A-MVMR_BMI_adjusted-MVMR.R

# The T2D and BMI GWAS may contain overlapping samples, which can induce
# non-zero covariance between SNP-exposure association estimates. As neither
# individual-level data nor the phenotypic correlation between T2D and BMI
# was available, we performed a sensitivity analysis under several assumed
# phenotypic correlation values. While the IVW-MVMR effect estimates remain
# unchanged across these assumptions, instrument strength and heterogeneity
# statistics (e.g., conditional F-statistics and Q-statistics) may vary.

Rscript MVMR_BMI_adjusted/03_B-MVMR_BMI_adjusted-MVMR_SensitivityAnalysis.R


# =============
# Forest Plot #
# =============
# Outputs are stored in "MVMR_BMI_adjusted/Results"

Rscript MVMR_BMI_adjusted/04-MVMR_BMI_adjusted-ForestPlot.R
