#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)

# Supplementary Tables 3-16 (requires the results of 01-03 and 08-11). Output: Tables/
# Supplementary Tables 1 (data sets) and 2 (sample overlap) describe the GWASs and are not produced by code.
mkdir -p Tables
Rscript 13_SupplementaryTables/SupplementaryTables_03-10.R
Rscript 13_SupplementaryTables/SupplementaryTables_11-16.R
