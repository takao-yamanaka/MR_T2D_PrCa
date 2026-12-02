gws_snps_dir="02_MVMR_BMI/GWS_SNPs"
mvmr_dir="02_MVMR_BMI"

mkdir -p $gws_snps_dir
mkdir -p ${mvmr_dir}/IVs ${mvmr_dir}/ExposureData ${mvmr_dir}/OutcomeData

# Extract genome-wide significant (p<5e-08) SNPs from exposure GWAS sumstats
for pop in EUR EAS AFR AMR; do

    zcat 02_MVMR_BMI/CommonSNPs/${pop}_T2DGWAS_common_snps.txt.gz | \
        awk 'NR==1 || $9 < 5e-08' > ${gws_snps_dir}/${pop}_T2D_GWS_common_snps.txt

    zcat 02_MVMR_BMI/CommonSNPs/${pop}_BMIGWAS_common_snps.txt.gz | \
        awk 'NR==1 || $9 < 5e-08' > ${gws_snps_dir}/${pop}_BMI_GWS_common_snps.txt

done

# Perform LD clumping and extract IVs
Rscript 02_MVMR_BMI/LDclump.R

# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available.
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
for pop in EUR EAS AFR AMR; do

    python common/IVs_ProxySearch_MultipleExposure.py \
        --outcome_gwas Sumstats/PrCa/Processed/${pop}_PrCaGWAS_processed.txt.gz \
        --iv_files ${mvmr_dir}/IVs/${pop}_MVMR_IVs.txt \
        --output_dir ${mvmr_dir}/OutcomeData \
        --output_tag PrCa \
        --ldlink_token $LDLINK_TOKEN \
        --population $pop \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38 \
        --failed_snps_report_filename ${pop}_failed_proxy_search_snps.txt

done
