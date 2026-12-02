#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# LDlink API token (https://ldlink.nih.gov/), used for the proxy search
if [[ -z "${LDLINK_TOKEN:-}" ]]; then
    echo "Error: the environment variable LDLINK_TOKEN is not set." >&2
    exit 1
fi

# Requires 06_ReverseMR. PrCa -> T2D after removing BioBank Japan (disease-based cohort) from the EAS T2D and PrCa GWAS.   [Supplementary Figure 4B]

# Rewrite the EAS meta-analyses and the BioBank Japan GWAS into the MetaSubtract input format
bash 07_ReverseMR_CohortSubtraction/01-Format_GWAS_for_MetaSubtract.sh

# Subtract BioBank Japan (MetaSubtract, fixed-effect inverse-variance-weighted meta-analysis)
Rscript 07_ReverseMR_CohortSubtraction/02-MetaSubtract.R

# Re-select the instruments from the subtracted exposure GWAS and re-run the EAS MR
bash 07_ReverseMR_CohortSubtraction/03-SelectIVs.sh
Rscript 07_ReverseMR_CohortSubtraction/04-PerformMR.R

# Meta-analysis across ancestries with the cohort-subtracted EAS estimate
Rscript 07_ReverseMR_CohortSubtraction/05-MetaAnalysis.R
