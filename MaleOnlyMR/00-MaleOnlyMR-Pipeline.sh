cd ~/MR_T2D_PrCa

# Check LDlink API token
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: LDLINK_TOKEN is not set."
    echo "Please set the LDLINK_TOKEN environment variable."
    exit 1
fi


# =======================
# Male-only MR analysis #
# =======================
# Exposure: Male-only T2D GWAS from DIAMANTE (European) and AGEN (East Asian)
# Outcome: PrCa
# Results are saved in "MaleOnlyMR/MR/"

bash MaleOnlyMR/01-MaleOnlyMR-MR_SelectIVs.sh
Rscript MaleOnlyMR/02-MaleOnlyMR-MR_PerformMR.R
Rscript MaleOnlyMR/03-MaleOnlyMR-MR_MRlap.R
Rscript MaleOnlyMR/04-MaleOnlyMR-MR_SteigerFiltering.R
Rscript MaleOnlyMR/05-MaleOnlyMR-MR_Summarize_MR_Results.R


# ===============================
# Male-only Reverse MR analysis #
# ===============================
# Exposure: PrCa
# Outcome: Male-only T2D GWAS from DIAMANTE (European) and AGEN (East Asian)
# Results are saved in "MaleOnlyMR/ReverseMR/"

bash MaleOnlyMR/06-MaleOnlyMR-ReverseMR_SelectIVs.sh
Rscript MaleOnlyMR/07-MaleOnlyMR-ReverseMR_PerformMR.R
Rscript MaleOnlyMR/08-MaleOnlyMR-ReverseMR_MRlap.R
Rscript MaleOnlyMR/09-MaleOnlyMR-ReverseMR_SteigerFiltering.R
Rscript MaleOnlyMR/10-MaleOnlyMR-ReverseMR_Summarize_MR_Results.R
