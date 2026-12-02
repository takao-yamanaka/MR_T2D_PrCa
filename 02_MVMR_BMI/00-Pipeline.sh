#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# SNPs present in both the T2D and the BMI GWAS of each ancestry
bash 02_MVMR_BMI/01-ExtractExposureCommonSNPs.sh

# Instruments: SNPs associated with T2D or BMI (P < 5e-8), LD-clumped (+/-10,000 kb, r2 < 0.001); proxies (r2 > 0.8) when
# an instrument is missing from the PrCa GWAS
bash 02_MVMR_BMI/02-SelectIVs.sh

# Correlation (lambda) between the sampling errors of the SNP-T2D and SNP-BMI associations (mr.simss)
Rscript 02_MVMR_BMI/03-EstimateLambda.R

# IVW multivariable MR (T2D and BMI -> PrCa), conditional F-statistics and Q-statistic             [Figure 3, Supplementary Table 5]
Rscript 02_MVMR_BMI/04-MVMR.R
