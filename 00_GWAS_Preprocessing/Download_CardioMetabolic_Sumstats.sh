original_sumstats_dir="Sumstats/CardioMetabolic/Original"
GWAS_metadata_file="00_GWAS_Preprocessing/CardioMetabolic_GWAS_DownloadList.txt"

mkdir -p "$original_sumstats_dir" "$original_sumstats_dir/EUR_AT_GWAS"

# Download GWAS summary statistics
tail -n +2 "$GWAS_metadata_file" | cut -f6,7 | while IFS=$'\t' read -r download_URL file_name; do
    output_path="$original_sumstats_dir/$file_name"

    if [ -f "$output_path" ]; then
        echo "Skip download: $file_name already exists"
        continue
    fi

    aria2c -x 16 -s 16 -c \
        -d "$original_sumstats_dir" \
        -o "$file_name" \
        "$download_URL"
done

# Unzip adipose tissue volume GWAS data only if final outputs are missing
if [ -f "${original_sumstats_dir}/EUR_GFAT_GWAS.txt.gz" ] && \
   [ -f "${original_sumstats_dir}/EUR_VAT_GWAS.txt.gz" ] && \
   [ -f "${original_sumstats_dir}/EUR_ASAT_GWAS.txt.gz" ]; then
    echo "Skip unzip: adipose tissue GWAS outputs already exist"
else
    unzip -o "${original_sumstats_dir}/EUR_AT_GWAS.zip" -d "${original_sumstats_dir}/EUR_AT_GWAS"

    [ -f "${original_sumstats_dir}/EUR_AT_GWAS/0321_gfat_bgen_stats.gz" ] && \
        mv "${original_sumstats_dir}/EUR_AT_GWAS/0321_gfat_bgen_stats.gz" "${original_sumstats_dir}/EUR_GFAT_GWAS.txt.gz"

    [ -f "${original_sumstats_dir}/EUR_AT_GWAS/0321_vat_bgen_stats.gz" ] && \
        mv "${original_sumstats_dir}/EUR_AT_GWAS/0321_vat_bgen_stats.gz" "${original_sumstats_dir}/EUR_VAT_GWAS.txt.gz"

    [ -f "${original_sumstats_dir}/EUR_AT_GWAS/0321_asat_bgen_stats.gz" ] && \
        mv "${original_sumstats_dir}/EUR_AT_GWAS/0321_asat_bgen_stats.gz" "${original_sumstats_dir}/EUR_ASAT_GWAS.txt.gz"
fi
