# ====================
# Directory settings #
# ====================
mediator_GWAS_dir="Sumstats/CardioMetabolic/Processed/Final"
mediator_GWS_SNPs_dir="Sumstats/CardioMetabolic/GWS_SNPs"
mediator_IV_file_dir="MediationAnalysis_CardioMetabolic/CardioMetabolic_IVs"

Step1MR_output_dir="MediationAnalysis_CardioMetabolic/Step1MR/OutcomeData"
Step1_ReverseMR_output_dir="MediationAnalysis_CardioMetabolic/Step1_ReverseMR/OutcomeData"
Step2MR_output_dir="MediationAnalysis_CardioMetabolic/Step2MR/OutcomeData"

mkdir -p $mediator_GWS_SNPs_dir $Step1MR_output_dir $Step1_ReverseMR_output_dir $Step2MR_output_dir


# ========================================================
# Extract genome-wide significant SNPs for each mediator #
# ========================================================
for mediator_GWAS_file in ${mediator_GWAS_dir}/*.txt.gz; do
  mediator_id=$(basename "$mediator_GWAS_file" .txt.gz)
  output_file="${mediator_GWS_SNPs_dir}/${mediator_id}_GWS_snps.txt"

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



# =======================================
# LD Clumping for Mediator IV Selection #
# =======================================
Rscript MediationAnalysis_CardioMetabolic/CardioMetabolic_SelectMediatorIVs-LDclump.R



# ======================================
# Extract outcome data for two-step MR #
# ======================================
# IV data were extracted from the outcome GWAS. If an IV SNP was not present in the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available. 
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).

# Step1 MR
for pop in EUR EAS AFR AMR; do

    python IVs_ProxySearch_MultipleOutcome.py \
        --outcome_gwas_files "${mediator_GWAS_dir}/${pop}_*.txt.gz" \
        --iv_file "MR/IVs/${pop}_T2DIVs.txt" \
        --output_dir $Step1MR_output_dir \
        --ldlink_token $LDLINK_TOKEN \
        --population ${pop} \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38 

done

# Step1 reverse MR
for pop in EUR EAS AFR AMR; do

    python IVs_ProxySearch_MultipleExposure.py \
        --outcome_gwas "Sumstats/T2D/Processed/${pop}_T2DGWAS_processed.txt.gz" \
        --iv_files ${mediator_IV_file_dir}/${pop}_*_IVs.txt \
        --output_dir $Step1_ReverseMR_output_dir \
        --output_tag T2D \
        --ldlink_token $LDLINK_TOKEN \
        --population $pop \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38

done

# Step2 MR
for pop in EUR EAS AFR AMR; do

    python IVs_ProxySearch_MultipleExposure.py \
        --outcome_gwas "Sumstats/PrCa/Processed/${pop}_PrCaGWAS_processed.txt.gz" \
        --iv_files ${mediator_IV_file_dir}/${pop}_*_IVs.txt \
        --output_dir $Step2MR_output_dir \
        --output_tag PrCa \
        --ldlink_token $LDLINK_TOKEN \
        --population $pop \
        --r2_threshold 0.8 \
        --maf_threshold 0.01 \
        --genome_build grch38

done
