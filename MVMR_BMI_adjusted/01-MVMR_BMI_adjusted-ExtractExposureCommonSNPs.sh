# --- Helper Function ---
# This function finds the column number for a specific name in a header.
# The search is case-insensitive.
# Arguments: $1 = header string, $2 = column name to find
get_col_num() {
    local header="$1"
    local col_name_to_find="$2"
    
    echo "$header" | awk -F'\t' -v target_name="$col_name_to_find" '
    BEGIN {
        # Create a lowercase version of the target name for case-insensitive matching
        target = tolower(target_name)
    }
    {
        # Iterate through columns to find a match
        for (i=1; i<=NF; i++) {
            if (tolower($i) == target) {
                print i
                exit
            }
        }
    }'
}

# --- Main Script ---
sumstats_dir="Sumstats/Common_T2D_BMI/Processed"
mkdir -p "$sumstats_dir"

populations=("EUR" "EAS" "AFR" "AMR")

for pop in "${populations[@]}"; do

    echo "============================="
    echo "Processing population: $pop"
    echo "============================="

    # Input files for this population
    T2D_file="Sumstats/T2D/Processed/${pop}_T2DGWAS_processed.txt.gz"
    BMI_file="Sumstats/CardioMetabolic/Processed/Final/${pop}_BMI.txt.gz"

    if [ ! -f "$T2D_file" ] || [ ! -f "$BMI_file" ]; then
        echo "Warning: Input file for $pop not found. Skipping."
        continue
    fi
    
    # --- Dynamically find column numbers for SNP, EA, and NEA ---
    T2D_header=$(zcat "$T2D_file" | head -n 1)
    BMI_header=$(zcat "$BMI_file" | head -n 1)

    T2D_snp_col=$(get_col_num "$T2D_header" "SNP")
    T2D_ea_col=$(get_col_num "$T2D_header" "EA")
    T2D_nea_col=$(get_col_num "$T2D_header" "NEA")

    BMI_snp_col=$(get_col_num "$BMI_header" "SNP")
    BMI_ea_col=$(get_col_num "$BMI_header" "EA")
    BMI_nea_col=$(get_col_num "$BMI_header" "NEA")
    
    # Validate that all required columns were found
    if [ -z "$T2D_snp_col" ] || [ -z "$T2D_ea_col" ] || [ -z "$T2D_nea_col" ]; then
        echo "Error: Could not find required columns 'SNP', 'EA', or 'NEA' in T2D file: $T2D_file" >&2
        continue
    fi
    if [ -z "$BMI_snp_col" ] || [ -z "$BMI_ea_col" ] || [ -z "$BMI_nea_col" ]; then
        echo "Error: Could not find required columns 'SNP', 'EA', or 'NEA' in BMI file: $BMI_file" >&2
        continue
    fi

    echo "T2D columns found: SNP=${T2D_snp_col}, EA=${T2D_ea_col}, NEA=${T2D_nea_col}"
    echo "BMI columns found: SNP=${BMI_snp_col}, EA=${BMI_ea_col}, NEA=${BMI_nea_col}"
    
    # Output and temporary files
    T2D_common_output_file="${sumstats_dir}/${pop}_T2DGWAS_common_snps.txt"
    BMI_common_output_file="${sumstats_dir}/${pop}_BMIGWAS_common_snps.txt"
    T2D_key_file="keys_${pop}_t2d_sorted.tmp"
    BMI_key_file="keys_${pop}_bmi_sorted.tmp"
    common_keys_file="common_keys_${pop}.tmp"

    # --- Step 1: Create canonical keys from T2D data ---
    # A canonical key consists of the SNP ID and the alphabetically sorted allele pair.
    # e.g., rs123, G, A -> rs123_A/G
    echo "Creating canonical keys for T2D data..."
    zcat "$T2D_file" | awk -v snp_col="$T2D_snp_col" -v ea_col="$T2D_ea_col" -v nea_col="$T2D_nea_col" -F'\t' '
        NR > 1 {
            snp = $snp_col; ea = $ea_col; nea = $nea_col;
            if (ea < nea) { allele_pair = ea "/" nea } else { allele_pair = nea "/" ea }
            print snp "_" allele_pair
        }
    ' | sort -u > "$T2D_key_file"

    # --- Step 2: Create canonical keys from BMI data ---
    echo "Creating canonical keys for BMI data..."
    zcat "$BMI_file" | awk -v snp_col="$BMI_snp_col" -v ea_col="$BMI_ea_col" -v nea_col="$BMI_nea_col" -F'\t' '
        NR > 1 {
            snp = $snp_col; ea = $ea_col; nea = $nea_col;
            if (ea < nea) { allele_pair = ea "/" nea } else { allele_pair = nea "/" ea }
            print snp "_" allele_pair
        }
    ' | sort -u > "$BMI_key_file"

    # --- Step 3: Find common keys ---
    comm -12 "$T2D_key_file" "$BMI_key_file" > "$common_keys_file"
    if [ ! -s "$common_keys_file" ]; then
        echo "Warning: No common SNPs with matching alleles found for $pop. No output files will be created."
        rm -f "$T2D_key_file" "$BMI_key_file" "$common_keys_file"
        continue
    fi
    echo "Found $(wc -l < "$common_keys_file") common SNPs with matching alleles. Extracting these SNPs..."

    # --- Step 4: Extract common SNPs from T2D data using the keys ---
    zcat "$T2D_file" | head -n 1 > "$T2D_common_output_file"
    zcat "$T2D_file" | awk -v snp_col="$T2D_snp_col" -v ea_col="$T2D_ea_col" -v nea_col="$T2D_nea_col" -F'\t' '
        BEGIN {
            # Load the list of common keys into memory
            while ((getline key < "'"$common_keys_file"'") > 0) common_keys[key] = 1
        }
        NR > 1 {
            # Recreate the canonical key for the current row
            snp = $snp_col; ea = $ea_col; nea = $nea_col;
            if (ea < nea) { allele_pair = ea "/" nea } else { allele_pair = nea "/" ea }
            current_key = snp "_" allele_pair

            # If the key for this row is in our list of common keys, print the line
            if (current_key in common_keys) {
                print $0
            }
        }
    ' >> "$T2D_common_output_file"
    gzip -f "$T2D_common_output_file"

    # --- Step 5: Extract common SNPs from BMI data using the keys ---
    zcat "$BMI_file" | head -n 1 > "$BMI_common_output_file"
    zcat "$BMI_file" | awk -v snp_col="$BMI_snp_col" -v ea_col="$BMI_ea_col" -v nea_col="$BMI_nea_col" -F'\t' '
        BEGIN {
            while ((getline key < "'"$common_keys_file"'") > 0) common_keys[key] = 1
        }
        NR > 1 {
            snp = $snp_col; ea = $ea_col; nea = $nea_col;
            if (ea < nea) { allele_pair = ea "/" nea } else { allele_pair = nea "/" ea }
            current_key = snp "_" allele_pair
            
            if (current_key in common_keys) {
                print $0
            }
        }
    ' >> "$BMI_common_output_file"
    gzip -f "$BMI_common_output_file"

    # --- Step 6: Cleanup ---
    rm -f "$T2D_key_file" "$BMI_key_file" "$common_keys_file"

    echo "Done processing $pop."
done