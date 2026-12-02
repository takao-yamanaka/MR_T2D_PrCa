#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# Two-step MR, sex hormone-related traits (T2D -> mediator -> PrCa). Requires 01_MR.                          [Figure 4, Supplementary Table 12]

# Instruments of the mediators (P < 5e-8, LD clumping r2 < 0.001) and outcome data of both steps (proxies r2 > 0.8)
bash 09_TwoStepMR_SexHormones/01-DataPreparation.sh

# Step 1 (T2D -> mediator) and Step 2 (mediator -> PrCa) for every mediator, with Steiger-filtered IVW
Rscript 09_TwoStepMR_SexHormones/02-Step1MR.R
Rscript 09_TwoStepMR_SexHormones/03-Step1MR_SteigerFiltering.R
Rscript 09_TwoStepMR_SexHormones/04-Step2MR.R
Rscript 09_TwoStepMR_SexHormones/05-Step2MR_SteigerFiltering.R
Rscript 09_TwoStepMR_SexHormones/06-SummarizeResults.R

# Selection of candidate mediators. A trait is carried forward if
# 1. Step 1 is significant after FDR correction (q < 0.05);
# 2. Step 1 sensitivity analyses: I2 <= 50%, MR-Egger intercept P >= 0.05, Steiger-filtered IVW significant after FDR correction;
# 3. Step 2 is significant after FDR correction (q < 0.05);
# 4. Step 2 sensitivity analyses: as in 2;
# 5. the direction is consistent with the overall MR estimate (Step 1 beta x Step 2 beta < 0).
Rscript 09_TwoStepMR_SexHormones/07-TwoStepMR.R
