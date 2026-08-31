sumstats_T2DGGI_IVs_dir="MR_Exclude_SexHetIVs/Sumstats_T2DGGI_IVs"
metal_results_dir="MR_Exclude_SexHetIVs/METAL"
mkdir -p $sumstats_T2DGGI_IVs_dir $metal_results_dir

# =====================================================================
# Extracting T2DGGI IVs from Sex-Stratified GWAS of DIAMANTE and AGEN #
# =====================================================================
# 1. Extract the list of rsIDs (excluding the header)
awk 'NR > 1 {print $1}' MR/Results/Data/EUR_T2D_PrCa_Data.txt > $sumstats_T2DGGI_IVs_dir/EUR_snplist.txt
awk 'NR > 1 {print $1}' MR/Results/Data/EAS_T2D_PrCa_Data.txt > $sumstats_T2DGGI_IVs_dir/EAS_snplist.txt


# 2. Extract the lines matching the rsIDs to the output file
{
  echo -e "SNP\tchr\tpos\tEA\tNEA\tEAF\tbeta\tse\tpval\tMLOG10P"
  zcat Sumstats/T2D_SexStratified/Processed/EUR_Male_T2DGWAS_processed.txt.gz | \
    fgrep -w -f $sumstats_T2DGGI_IVs_dir/EUR_snplist.txt
} > $sumstats_T2DGGI_IVs_dir/EUR_Male_T2DGGI_IVs.txt  # European male

{
  echo -e "SNP\tchr\tpos\tEA\tNEA\tEAF\tbeta\tse\tpval\tMLOG10P"
  zcat Sumstats/T2D_SexStratified/Processed/EUR_Female_T2DGWAS_processed.txt.gz | \
    fgrep -w -f $sumstats_T2DGGI_IVs_dir/EUR_snplist.txt
} > $sumstats_T2DGGI_IVs_dir/EUR_Female_T2DGGI_IVs.txt  # European female

{
  echo -e "SNP\tchr\tpos\tEA\tNEA\tEAF\tbeta\tse\tpval\tMLOG10P"
  zcat Sumstats/T2D_SexStratified/Processed/EAS_Male_T2DGWAS_processed.txt.gz | \
    fgrep -w -f $sumstats_T2DGGI_IVs_dir/EAS_snplist.txt
} > $sumstats_T2DGGI_IVs_dir/EAS_Male_T2DGGI_IVs.txt  # East Asian male

{
  echo -e "SNP\tchr\tpos\tEA\tNEA\tEAF\tbeta\tse\tpval\tMLOG10P"
  zcat Sumstats/T2D_SexStratified/Processed/EAS_Female_T2DGWAS_processed.txt.gz | \
    fgrep -w -f $sumstats_T2DGGI_IVs_dir/EAS_snplist.txt
} > $sumstats_T2DGGI_IVs_dir/EAS_Female_T2DGGI_IVs.txt  # East Asian female


# ========================================================================================================
# Perform meta-analysis between males and females for the extracted SNPs and calculate sex heterogeneity #
# ========================================================================================================
~/generic-metal/executables/metal MR_Exclude_SexHetIVs/EUR_METAL_settings.txt
~/generic-metal/executables/metal MR_Exclude_SexHetIVs/EAS_METAL_settings.txt
