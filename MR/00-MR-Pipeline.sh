cd ~/MR_T2D_PrCa

# Check LDlink API token
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: LDLINK_TOKEN is not set."
    echo "Please set the LDLINK_TOKEN environment variable."
    exit 1
fi

# ===============
# IVs selection
# ===============
# 1. SNPs strongly associated with the exposure at genome-wide significance (P < 5e-8) were subjected to LD clumping with a ±10,000 kb window and r² < 0.001, and the resulting independent SNPs were used as IVs.
# 2. During LD clumping, to prevent the issue where extremely small p-values (P < 1e-200) underflow in R and cause the SNP with the smallest p-value to be selected incorrectly, -1/log10(P) was used in place of the p-value (-1/log10(P) is monotonically increasing for 0 < P < 1).
# 3. When a SNP selected as an IV was not present in the outcome GWAS, it was replaced with a proxy SNP at r² > 0.8 when available.
#    Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
#
# Outputs are stored in "MR/ExposureData" and "MR/OutcomeData".

bash MR/01-MR-SelectIVs.sh



# =============================================
# MR analysis (IVW, MR-Egger, Weigted median) 
# =============================================
# Inputs are stored in "MR/ExposureData" and "MR/OutcomeData".
# Outputs are stored in "MR/Results"

Rscript MR/02-MR-PerformMR.R



# =================================
# MRlap (Sample overlap correction)
# =================================
# Precompute LD scores for each ancestry group (including downloading the required data)

bash MR/Calculate_LDscores.sh

# Outputs are stored in "MR/Results/MRlap"

Rscript MR/03-MR-MRlap.R 



# =====================
# Steiger-filtered IVW
# =====================
# Outputs are stored in "MR/Results/SteigerFiltering"

Rscript MR/04-MR-SteigerFiltering.R 



# =====================
# Summarize MR results
# =====================
# Outputs are stored in "MR/Results/MR_Results_Summary.tsv"

Rscript MR/05-MR-Summarize_MR_Results.R 



# =====================================
# Cross-ancestry MR-IVW Meta-analysis 
# =====================================
# Outputs are stored in "MR/Results/MetaAnalysis".

Rscript MR/06-MR-MetaAnalysis.R



# =========================================
# Generate a Forest Plot of MR Estimates
# =========================================
# Outputs are stored in "MR/Results".

Rscript MR/07-MR-ForestPlot.R


# ======================================
# Leave-one-ancestry-out heterogeneity
# ======================================
# Outputs are stored in "MR/Results".

Rscript MR/08-MR-LeaveOneAncestryOut.R

