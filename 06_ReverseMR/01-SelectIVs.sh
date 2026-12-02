mkdir -p 06_ReverseMR/GWS_SNPs
mkdir -p 06_ReverseMR/IVs 06_ReverseMR/ExposureData 06_ReverseMR/OutcomeData

# Extract genome-wide significant (p<5e-08) SNPs from exposure GWAS sumstats
for pop in EUR EAS AFR AMR; do

    zcat Sumstats/PrCa/Processed/${pop}_PrCaGWAS_processed.txt.gz | \
        awk 'NR==1 || $9 < 5e-08' > 06_ReverseMR/GWS_SNPs/${pop}_PrCa_GWS_snps.txt

done

# Perform LD clumping and extract IVs
Rscript 06_ReverseMR/LDclump.R

# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available.
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
for pop in EUR EAS AFR AMR; do

    python common/IVs_ProxySearch_MultipleExposure.py \
        --outcome_gwas Sumstats/T2D/Processed/${pop}_T2DGWAS_processed.txt.gz \
        --iv_files 06_ReverseMR/IVs/${pop}_PrCaIVs.txt \
        --output_dir 06_ReverseMR/OutcomeData \
        --output_tag T2D \
        --ldlink_token $LDLINK_TOKEN \
        --population $pop \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38 \
        --failed_snps_report_filename ${pop}_failed_proxy_search_snps.txt

done
