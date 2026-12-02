mkdir -p 07_ReverseMR_CohortSubtraction/GWS_SNPs 07_ReverseMR_CohortSubtraction/IVs 07_ReverseMR_CohortSubtraction/ExposureData 07_ReverseMR_CohortSubtraction/OutcomeData

# Extract genome-wide significant (p<5e-08) SNPs from exposure GWAS sumstats
zcat 07_ReverseMR_CohortSubtraction/MetaSubtract/PrCa_EASMeta_minus_BBJ_corrected.txt.gz | \
    awk 'NR==1 || $9 < 5e-08' > 07_ReverseMR_CohortSubtraction/GWS_SNPs/EASMeta_minus_BBJ_corrected_PrCa_GWS_snps.txt


# Perform LD clumping and extract IVs
Rscript 07_ReverseMR_CohortSubtraction/LDclump.R

# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available.
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
python common/IVs_ProxySearch_MultipleExposure.py \
    --outcome_gwas 07_ReverseMR_CohortSubtraction/MetaSubtract/T2D_EASMeta_minus_BBJ_corrected.txt.gz \
    --iv_files 07_ReverseMR_CohortSubtraction/IVs/EASMeta_minus_BBJ_corrected_PrCaIVs.txt \
    --output_dir 07_ReverseMR_CohortSubtraction/OutcomeData \
    --output_tag T2D_EASMeta_minus_BBJ_corrected \
    --ldlink_token $LDLINK_TOKEN \
    --population EAS \
    --r2_threshold 0.8 \
    --maf_threshold 0.01 \
    --genome_build grch38 \
    --failed_snps_report_filename EASMeta_minus_BBJ_corrected_PrCaIVs_failed_proxy_search_snps.txt
