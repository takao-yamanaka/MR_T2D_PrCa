#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# Reverse-direction MR (PrCa -> T2D); same steps as the forward analysis (01_MR).                     [Supplementary Figure 4A]
bash 06_ReverseMR/01-SelectIVs.sh
Rscript 06_ReverseMR/02-PerformMR.R
Rscript 06_ReverseMR/03-Summarize_MR_Results.R
Rscript 06_ReverseMR/04-MetaAnalysis.R
