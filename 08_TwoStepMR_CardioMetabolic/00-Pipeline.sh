#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# Two-step MR, cardiometabolic traits (T2D -> mediator -> PrCa). Requires 01_MR.                          [Figure 4, Supplementary Table 11]
# The GWAS are those of 00_GWAS_Preprocessing, incl. the 11 UK Biobank files with corrected alleles.

# Instruments of the mediators (P < 5e-8, LD clumping r2 < 0.001) and outcome data of both steps (proxies r2 > 0.8)
bash 08_TwoStepMR_CardioMetabolic/01-DataPreparation.sh

# Step 1 (T2D -> mediator) and Step 2 (mediator -> PrCa) for every mediator, with Steiger-filtered IVW
Rscript 08_TwoStepMR_CardioMetabolic/02-Step1MR.R
Rscript 08_TwoStepMR_CardioMetabolic/03-Step1MR_SteigerFiltering.R
Rscript 08_TwoStepMR_CardioMetabolic/04-Step2MR.R
Rscript 08_TwoStepMR_CardioMetabolic/05-Step2MR_SteigerFiltering.R
Rscript 08_TwoStepMR_CardioMetabolic/06-SummarizeResults.R

# Selection of candidate mediators. A trait is carried forward if
# 1. Step 1 is significant after FDR correction (q < 0.05);
# 2. Step 1 sensitivity analyses: I2 <= 50%, MR-Egger intercept P >= 0.05, Steiger-filtered IVW significant after FDR correction;
# 3. Step 2 is significant after FDR correction (q < 0.05);
# 4. Step 2 sensitivity analyses: as in 2;
# 5. the direction is consistent with the overall MR estimate (Step 1 beta x Step 2 beta < 0).
Rscript 08_TwoStepMR_CardioMetabolic/07-TwoStepMR.R
