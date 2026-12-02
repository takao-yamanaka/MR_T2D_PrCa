original_sumstats_dir="Sumstats/SexHormones/Original"
GWAS_metadata_file="00_GWAS_Preprocessing/SexHormones_GWAS_DownloadList.txt"

mkdir -p $original_sumstats_dir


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
