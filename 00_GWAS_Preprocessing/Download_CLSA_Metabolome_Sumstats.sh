# CLSA plasma metabolite GWAS (European ancestry; Chen et al. 2023, PMID 36635386): the 1,091 metabolites of the analysis,
# listed in 11_TwoStepMR_Metabolites/CLSA_Metabolites.tsv (column CLSA_GCST), harmonised files from the GWAS Catalog FTP.
# Output: Sumstats/Metabolome/CLSA/Original/<GCST>.h.tsv.gz (files that are already there are skipped)
original_sumstats_dir="Sumstats/Metabolome/CLSA/Original"
metabolite_list="11_TwoStepMR_Metabolites/CLSA_Metabolites.tsv"
ftp="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"

mkdir -p "$original_sumstats_dir"


# Download GWAS summary statistics for metabolites
failed=0
while read -r gcst; do
    file_name="${gcst}.h.tsv.gz"
    output_path="${original_sumstats_dir}/${file_name}"

    if [ -f "$output_path" ]; then
        echo "Skip download: $file_name already exists"
        continue
    fi

    # GWAS Catalog folders hold 1,000 accessions each (e.g. GCST90199001-GCST90200000)
    n=$((10#${gcst#GCST}))
    first=$(( (n - 1) / 1000 * 1000 + 1 ))
    folder=$(printf "GCST%08d-GCST%08d" "$first" $((first + 999)))

    aria2c -x 16 -s 16 -c \
        -d "$original_sumstats_dir" \
        -o "$file_name" \
        "${ftp}/${folder}/${gcst}/harmonised/${file_name}" || failed=$((failed + 1))

done < <(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "CLSA_GCST") col = i; next } { print $col }' "$metabolite_list")

if [ "$failed" -gt 0 ]; then
    echo "Error: ${failed} file(s) could not be downloaded; run the script again to resume." >&2
    exit 1
fi
