# ====================
# Directory settings #
# ====================
input_dir="Sumstats/CardioMetabolic/Processed/Final"
output_dir="Sumstats/CardioMetabolic/Processed/Final_AlleleCorrected"

mkdir -p $output_dir


# ============================================================
# Correct swapped effect/other alleles in the UKB GWAS files #
# ============================================================
# The GWAS Catalog files from PMID 39789286 (GCST90468xxx; UK Biobank, N = 394,642) report
# beta and EAF for the allele labelled as other_allele
# (e.g. rs7903146: effect_allele = T, other_allele = C, EAF = 0.71, which is the C allele frequency in EUR).
# For these files, EA and NEA are swapped and beta / EAF are kept as they are.
# All other files are linked unchanged.

swapped_files=(EUR_APOA EUR_APOB EUR_AST EUR_BFP EUR_BMR EUR_HC EUR_HbA1c EUR_IGF1 EUR_TFP EUR_Tbil EUR_WC)

for mediator_GWAS_file in ${input_dir}/*.txt.gz; do
  mediator_id=$(basename "$mediator_GWAS_file" .txt.gz)
  output_file="${output_dir}/${mediator_id}.txt.gz"

  if [[ " ${swapped_files[*]} " == *" ${mediator_id} "* ]]; then

    zcat "$mediator_GWAS_file" | \
      awk -F'\t' -v OFS='\t' '
        NR==1 {for(i=1; i<=NF; i++) {if ($i == "EA") ea=i; if ($i == "NEA") nea=i}; print; next}
        {tmp=$ea; $ea=$nea; $nea=tmp; print}' | \
      pigz -p 8 > "$output_file"

    echo "Corrected: $output_file"

  else
    ln -sfn "../Final/${mediator_id}.txt.gz" "$output_file"
  fi
done
