cd ~/MR_T2D_PrCa

# Check LDlink API token
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: LDLINK_TOKEN is not set."
    echo "Please set the LDLINK_TOKEN environment variable."
    exit 1
fi


# =====================
# Reverse MR analysis #
# =====================
# This reverse MR analysis used PrCa as the exposure and T2D as the outcome.
# The analytical steps were the same as those used in the forward MR.
# Outputs are stored in "ReverseMR/"

bash ReverseMR/01-ReverseMR-SelectIVs.sh
Rscript ReverseMR/02-ReverseMR-PerformMR.R
Rscript ReverseMR/03-ReverseMR-MRlap.R
Rscript ReverseMR/04-ReverseMR-SteigerFiltering.R
Rscript ReverseMR/05-ReverseMR-Summarize_MR_Results.R
Rscript ReverseMR/06-ReverseMR-MetaAnalysis.R
Rscript ReverseMR/07-ReverseMR-ForestPlot.R
