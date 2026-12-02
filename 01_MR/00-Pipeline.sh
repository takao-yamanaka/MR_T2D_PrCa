#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# ---------------------------------------------------------------------------------------------------------------------
# Instrument selection
# 1. SNPs associated with T2D at P < 5e-8 are LD-clumped (+/-10,000 kb window, r2 < 0.001) within each ancestry.
#    Clumping ranks SNPs by -1/log10(P) instead of P, because P < ~1e-200 underflows to zero in R.
# 2. Instruments missing from the PrCa GWAS are replaced by a proxy (r2 > 0.8, LDlink) when available.
bash 01_MR/01-SelectIVs.sh

# Ancestry-specific MR (IVW, MR-Egger, weighted median), Cochran's Q / I2 and MR-Egger intercept   [Supplementary Tables 3, 4, 6]
Rscript 01_MR/02-PerformMR.R

# MRlap (sample-overlap correction)                                                                [Supplementary Table 7]
bash 01_MR/Calculate_LDscores.sh
Rscript 01_MR/03-MRlap.R

# Steiger-filtered IVW, nine combinations of assumed T2D and PrCa prevalence                       [Supplementary Table 8]
Rscript 01_MR/04-SteigerFiltering.R

# Summary table and random-effects meta-analysis across ancestries                        [Figure 2, Supplementary Table 4]
Rscript 01_MR/05-Summarize_MR_Results.R
Rscript 01_MR/06-MetaAnalysis.R

# Leave-one-ancestry-out heterogeneity                                                            [Supplementary Table 10]
Rscript 01_MR/07-LeaveOneAncestryOut.R
