cd ~/MR_T2D_PrCa



# ================================================================================
# Evaluation of sex differences in effect sizes of IVs used in the main analysis 
# ================================================================================
# For the T2DGGI IVs used in the main analysis, sex-specific effect sizes were compared using sex-stratified GWAS data (EUR: DIAMANTE, EAS: AGEN).
# (NOTE: Analysis was performed only for EUR and EAS, for which sex-stratified GWAS data were available.)
# A fixed-effects meta-analysis between sexes was performed using METAL, and SNPs with Cochran's Q test Q_pval < 0.05 were defined as showing "sex heterogeneity".
#
# Outputs are stored in "MR_Exclude_SexHetIVs".

bash MR_Exclude_SexHetIVs/01-MR_Exclude_SexHetIVs-SexStratified_MetaAnalysis.sh



# ===================================================================================
# Visualization of sex differences in effect sizes of IVs used in the main analysis 
# ===================================================================================
# For the T2DGGI IVs, scatter plots were generated with male effect sizes on the X-axis and female effect sizes on the Y-axis.
# SNPs identified as showing sex heterogeneity were plotted in red.
#
# Outputs are stored in "MR_Exclude_SexHetIVs/Results"

Rscript MR_Exclude_SexHetIVs/02-MR_Exclude_SexHetIVs-T2DGGI_IVs_SexStratified_GWAS_ScatterPlot.R



# ==============
# MR analysis 
# ==============
# MR analysis was re-performed after excluding SNPs identified as showing sex heterogeneity from the IVs.
#
# Outputs are stored in "MR_Exclude_SexHetIVs/Results"


Rscript MR_Exclude_SexHetIVs/03-MR_Exclude_SexHetIVs-PerformMR.R



# =========
# MRlap 
# =========
# Outputs are stored in "MR_Exclude_SexHetIVs/Results/MRlap"

Rscript MR_Exclude_SexHetIVs/04-MR_Exclude_SexHetIVs-MRlap.R



# =====================
# Steiger-filtered IVW
# =====================
# Outputs are stored in "MR_Exclude_SexHetIVs/Results/SteigerFiltering"

Rscript MR_Exclude_SexHetIVs/05-MR_Exclude_SexHetIVs-SteigerFiltering.R 



# =====================
# Summarize MR results
# =====================
# Outputs are stored in "MR_Exclude_SexHetIVs/Results/MR_Results_Summary.tsv"

Rscript MR_Exclude_SexHetIVs/06-MR_Exclude_SexHetIVs-Summarize_MR_Results.R 
