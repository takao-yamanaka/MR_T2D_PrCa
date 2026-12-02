#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# Requires 01_MR. Male-specific T2D GWAS: DIAMANTE (EUR) and AGEN (EAS).                            [Supplementary Figure 2]

# Instruments and effects from the male-specific T2D GWAS
bash 04_MaleOnlyMR/01-SelectIVs.sh
Rscript 04_MaleOnlyMR/02-PerformMR.R

# Instruments from the sex-combined T2DGGI GWAS with male-specific effects (all, and those with F > 10 in the male GWAS)
Rscript 04_MaleOnlyMR/03-PerformMR_T2DGGI_IVs_MaleEffects.R
