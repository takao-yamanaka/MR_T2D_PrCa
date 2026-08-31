mkdir -p Sumstats/T2D_SexStratified/GWS_snps
mkdir -p MaleOnlyMR/MR/IVs MaleOnlyMR/MR/ExposureData MaleOnlyMR/MR/OutcomeData

# Extract genome-wide significant (p<5e-08) SNPs from exposure GWAS sumstats
for pop in EUR EAS; do

    zcat Sumstats/T2D_SexStratified/Processed/${pop}_Male_T2DGWAS_processed.txt.gz | \
        awk 'NR==1 || $9 < 5e-08' > Sumstats/T2D_SexStratified/GWS_snps/${pop}_Male_T2D_GWS_snps.txt

done

# Perform LD clumping and extract IVs
Rscript MaleOnlyMR/MaleOnlyMR-MR_LDclump.R

# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available. 
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).
for pop in EUR EAS; do

    python IVs_ProxySearch_MultipleExposure.py \
        --outcome_gwas Sumstats/PrCa/Processed/${pop}_PrCaGWAS_processed.txt.gz \
        --iv_files MaleOnlyMR/MR/IVs/${pop}_T2DIVs.txt \
        --output_dir MaleOnlyMR/MR/OutcomeData \
        --output_tag PrCa \
        --ldlink_token $LDLINK_TOKEN \
        --population $pop \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38 \
        --failed_snps_report_filename ${pop}_failed_proxy_search_snps.txt

done
