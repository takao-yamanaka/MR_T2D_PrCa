mediation_analysis_ref_files_dir="ReferenceData/CLSA"
original_sumstats_dir="Sumstats/Metabolome/CLSA/Original"

mkdir -p $mediation_analysis_ref_files_dir $original_sumstats_dir


# Download List of Metabolites
aria2c -x 16 -s 16 \
    -d $mediation_analysis_ref_files_dir \
    -o "CLSA_GWAScatalog_data.tsv" \
    "https://www.ebi.ac.uk/gwas/api/v2/publications/36635386/studies/download?fullPvalueSet=true"

# Metabolite ID–Name Mapping
(
  awk -F'\t' 'NR==1 { print $2 "\t" $6 "\t" $12 }' "${mediation_analysis_ref_files_dir}/CLSA_GWAScatalog_data.tsv"  # Header

  awk -F'\t' 'NR > 1 {
    if ($2 ~ /^GCST[0-9]+$/) {
      id = substr($2, 5) + 0
      if (id >= 90199621 && id <= 90201020) {   # Accession number of European data
        gsub(/"/, "", $6);
        gsub(/"/, "", $12);
        print $2, $6, $12
      }
    }
  }' OFS='\t' "${mediation_analysis_ref_files_dir}/CLSA_GWAScatalog_data.tsv" | sort -k1,1
) > "${mediation_analysis_ref_files_dir}/CLSA_Metabolite_ID_Name.txt"



# Download GWAS Summary Statistics for Metabolites
tail -n +2 ${mediation_analysis_ref_files_dir}/CLSA_Metabolite_ID_Name.txt | cut -f1,3 | while IFS=$'\t' read -r Metabolite_ID gwas_catalog_path; do
    file_name="${Metabolite_ID}.h.tsv.gz"
    output_path="${original_sumstats_dir}/${file_name}"

    if [ -f "$output_path" ]; then
        echo "Skip download: $file_name already exists"
        continue
    fi

    aria2c -x 16 -s 16 -c \
        -d "$original_sumstats_dir" \
        -o "$file_name" \
        "${gwas_catalog_path}/harmonised/${Metabolite_ID}.h.tsv.gz"

done

