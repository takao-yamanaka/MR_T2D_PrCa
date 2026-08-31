cd ~/MR_T2D_PrCa

# Check LDlink API token
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: LDLINK_TOKEN is not set."
    echo "Please set the LDLINK_TOKEN environment variable."
    exit 1
fi


# ============================================================================================================
# Prepare the EAS T2D and PrCa GWAS meta-analysis and BBJ GWAS in the input format required for MetaSubtract
# ============================================================================================================

bash MR_EAS_MetaSubtract/01-MR_EAS_MetaSubtract-Format_T2D_PrCa_GWAS_EASMeta_BBJ.sh



# ===================================================================================================
# Generate summary statistics by subtracting BBJ from the EAS GWAS meta-analysis using MetaSubtract
# ===================================================================================================

Rscript MR_EAS_MetaSubtract/02-MR_EAS_MetaSubtract-Perform_MetaSubtract.R



# =============================
# Extract outcome data for MR
# =============================

bash MR_EAS_MetaSubtract/03-MR_EAS_MetaSubtract-SelectIVs.sh
Rscript MR_EAS_MetaSubtract/04-MR_EAS_MetaSubtract-PerformMR.R
Rscript MR_EAS_MetaSubtract/05-MR_EAS_MetaSubtract-MetaAnalysis.R
Rscript MR_EAS_MetaSubtract/06-MR_EAS_MetaSubtract-ForestPlot.R

