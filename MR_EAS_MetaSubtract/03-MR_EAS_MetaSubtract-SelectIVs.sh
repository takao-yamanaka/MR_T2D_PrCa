mkdir -p MR_EAS_MetaSubtract/T2D_GWS_snps MR_EAS_MetaSubtract/IVs MR_EAS_MetaSubtract/ExposureData MR_EAS_MetaSubtract/OutcomeData

# Extract genome-wide significant (p<5e-08) SNPs from exposure GWAS sumstats
zcat MR_EAS_MetaSubtract/MetaSubtract/T2D_EASMeta_minus_BBJ_corrected.txt.gz | \
    awk 'NR==1 || $9 < 5e-08' > MR_EAS_MetaSubtract/T2D_GWS_snps/EASMeta_minus_BBJ_corrected_T2D_GWS_snps.txt


# Perform LD clumping and extract IVs
Rscript MR_EAS_MetaSubtract/MR_EAS_MetaSubtract-LDclump.R

# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available. 
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
python IVs_ProxySearch_MultipleExposure.py \
    --outcome_gwas MR_EAS_MetaSubtract/MetaSubtract/PrCa_EASMeta_minus_BBJ_corrected.txt.gz \
    --iv_files MR_EAS_MetaSubtract/IVs/EASMeta_minus_BBJ_corrected_T2DIVs.txt \
    --output_dir MR_EAS_MetaSubtract/OutcomeData \
    --output_tag PrCa_EASMeta_minus_BBJ_corrected \
    --ldlink_token $LDLINK_TOKEN \
    --population EAS \
    --r2_threshold 0.8 \
    --maf_threshold 0.01 \
    --genome_build grch38 \
    --failed_snps_report_filename EASMeta_minus_BBJ_corrected_failed_proxy_search_snps.txt

