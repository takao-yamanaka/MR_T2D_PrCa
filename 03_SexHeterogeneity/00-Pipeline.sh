#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# Requires 01_MR (instruments of the main analysis) and METAL (on the PATH, or set METAL=/path/to/metal).

# Sex heterogeneity of the T2D instruments: fixed-effect meta-analysis between male- and female-specific SNP-T2D effects
# (DIAMANTE for EUR, AGEN for EAS) in METAL; instruments with Cochran's Q P < 0.05 show sex heterogeneity
#                                                                             [Supplementary Figure 1A-B, Supplementary Table 9]
bash 03_SexHeterogeneity/01-SexStratified_MetaAnalysis.sh
Rscript 03_SexHeterogeneity/02-CombineSexStratifiedEffects.R

# MR after excluding the instruments with sex heterogeneity                                     [Supplementary Figure 1C]
Rscript 03_SexHeterogeneity/03-PerformMR.R
Rscript 03_SexHeterogeneity/04-Summarize_MR_Results.R
