mkdir -p MaleOnlyMR/ReverseMR/IVs MaleOnlyMR/ReverseMR/ExposureData MaleOnlyMR/ReverseMR/OutcomeData


# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available. 
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
for pop in EUR EAS; do

    python IVs_ProxySearch_MultipleExposure.py \
        --outcome_gwas Sumstats/T2D_SexStratified/Processed/${pop}_Male_T2DGWAS_processed.txt.gz \
        --iv_files ReverseMR/IVs/${pop}_PrCaIVs.txt \
        --output_dir MaleOnlyMR/ReverseMR/OutcomeData \
        --output_tag T2D \
        --ldlink_token $LDLINK_TOKEN \
        --population $pop \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38 \
        --failed_snps_report_filename ${pop}_failed_proxy_search_snps.txt

done
