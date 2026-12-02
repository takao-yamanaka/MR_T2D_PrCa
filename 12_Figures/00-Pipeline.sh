#!/usr/bin/env bash
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1   # repository root
export LC_ALL=C   # locale of the figure files (text shaping of the non-ASCII labels depends on it)

# Figures of the paper (requires the results of 01-11). Output: Figures/
mkdir -p Figures
Rscript 12_Figures/Figure1.R
Rscript 12_Figures/Figure2_Figure3.R
python  12_Figures/Figure4_Counts.py
Rscript 12_Figures/Figure4.R
Rscript 12_Figures/Figure5.R
Rscript 12_Figures/SupplementaryFigure1.R
Rscript 12_Figures/SupplementaryFigure2.R
Rscript 12_Figures/SupplementaryFigure3.R
Rscript 12_Figures/SupplementaryFigure4.R
Rscript 12_Figures/SupplementaryFigure5.R
