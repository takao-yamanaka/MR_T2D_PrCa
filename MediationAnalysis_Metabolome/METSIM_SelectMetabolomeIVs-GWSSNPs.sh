# Directory settings
mediator_GWAS_dir="/mnt/data1/tyamanaka/METSIM_Metabolome_Processed"
output_dir="Sumstats/Metabolome/METSIM/GWS_SNPs"


mkdir -p $output_dir

# ========================================================
# Extract genome-wide significant SNPs for each mediator #
# ========================================================
for mediator_GWAS_file in ${mediator_GWAS_dir}/*.txt.gz; do
  mediator_id=$(basename "$mediator_GWAS_file" .txt.gz)
  output_file="${output_dir}/${mediator_id}_GWS_snps.txt"

  # Get the column index for the 'pval' column from the header
  pval_col_index=$(zcat "$mediator_GWAS_file" | head -n 1 | awk -F'\t' '{for(i=1; i<=NF; i++) {if ($i == "pval") {print i; exit}}}')


  # Create a temporary file to store filtered results
  temp_file=$(mktemp)

  # Extract the header and rows with P < 5e-08
  zcat "$mediator_GWAS_file" | awk -v pval_col="$pval_col_index" -F'\t' 'NR==1 || $pval_col < 5e-08' > "$temp_file"

  # If the output has 2 or more lines (header + at least 1 significant SNP), save it
  if [ "$(wc -l < "$temp_file")" -ge 2 ]; then
    mv "$temp_file" "$output_file"
    echo "Saved: $output_file"
  else
    rm "$temp_file"
    echo "Skipped: $mediator_GWAS_file (no GWS SNPs)"
  fi
done
