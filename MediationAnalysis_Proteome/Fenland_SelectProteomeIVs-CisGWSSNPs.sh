# Default number of threads
THREADS=1

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --thread)
            THREADS=$2
            shift 2
            ;;
        *)
            echo "Usage: $0 [--thread <number>]"
            exit 1
            ;;
    esac
done

# Directory settings
ref_data_dir="MediationAnalysis_Proteome/Fenland/ReferenceData"

gene_region_file="${ref_data_dir}/Fenland_GeneRegionList.txt"
merged_regions_file="${ref_data_dir}/merged_regions.txt"

proteome_GWAS_dir="/mnt/data1/tyamanaka/Fenland_Proteome_Processed"

output_dir="Sumstats/Proteome/Fenland"
output_per_region_dir="${output_dir}/cis_GWS_SNPs_per_Region"
output_per_protein_dir="${output_dir}/cis_GWS_SNPs_per_Protein"

mkdir -p "$output_per_region_dir" "$output_per_protein_dir"

# ===========================================================
# Extract genome-wide significant cis-SNPs for each protein #
# ===========================================================

# Step 1: Create merged cis regions (TSS ±1Mb) file with overlapping regions merged
echo "Step 1: Creating merged cis regions file..."

# Temporary file format: ProteinID Chromosome Raw_Cis_Start Raw_Cis_End
temp_raw_regions="${ref_data_dir}/temp_raw_regions.bed"

awk -F'\t' '
BEGIN { OFS = "\t" }
NR > 1 {
    seqid = $1

    # $3: Chromosome, $4: TSS (column indices from input file)
    chromosome = $3
    tss = $4
    cis_start = tss - 1000000
    cis_end = tss + 1000000

    if (cis_start < 0) { # Adjust coordinates to ensure they are not less than 0
        cis_start = 0
    }   
    print seqid, chromosome, cis_start, cis_end
    }
' "$gene_region_file" > "$temp_raw_regions"


# Write header for the merged regions file
echo -e "ProteinID\tChromosome\tCis_Start\tCis_End" > "$merged_regions_file"

# Get unique ProteinIDs and merge regions for each ProteinID
cut -f1 "$temp_raw_regions" | sort -u | while read -r protein_id; do
    # Filter rows for the current ProteinID using awk, and extract chromosome, start, and end positions
    awk -v pid="$protein_id" 'BEGIN{OFS="\t"} $1 == pid {print $2, $3, $4}' "$temp_raw_regions" | \
    sort -k1,1V -k2,2n | \
    bedtools merge -i - | \
    awk -v pid="$protein_id" 'BEGIN{OFS="\t"} {print pid, $1, $2, $3}' >> "$merged_regions_file"
done

rm "$temp_raw_regions" # Delete the temporary file

echo "Step 1 finished. Merged regions file created: $merged_regions_file"
echo "-----------------------------------------------------------"

# Step 2: Extract cis-GWS SNPs from each region
echo "Step 2: Extracting cis-GWS SNPs for each region..."

process_protein() {
    local protein_id=$1 chrom=$2 cis_start=$3 cis_end=$4
    local proteome_gwas_dir_arg=$5 output_per_region_dir_arg=$6 
    local input_file="${proteome_gwas_dir_arg}/${protein_id}.txt.gz"
    local output_file="${output_per_region_dir_arg}/${protein_id}_chr${chrom}_${cis_start}_${cis_end}.txt"

    if [[ ! -f "$input_file" ]]; then
        # echo "Warning: Input GWAS file not found for $protein_id: $input_file" >&2 
        return 2 # Input file not found
    fi

    # Extract genome-wide significant SNPs from cis-regions
    gunzip -c "$input_file" | awk -v chr_val="$chrom" -v start_val="$cis_start" -v end_val="$cis_end" '
        BEGIN {OFS="\t"; p_threshold = -log(5e-8)/log(10); print "SNP\tchr\tpos\tEA\tNEA\tEAF\tbeta\tse\tpval\tN\tMLOG10P"}
        NR > 1 && $2 == chr_val && $3 >= start_val && $3 <= end_val && $11 >= p_threshold {
            print $0
        }
    ' > "$output_file"

    # Delete the output file if it's empty (contains only the header) or if awk produced no output
    if [ ! -s "$output_file" ] || [ $(wc -l < "$output_file") -le 1 ]; then
        rm -f "$output_file" # The -f option prevents errors if the file doesn't exist
        return 1 # No GWS SNPs were found
    fi
    return 0
}
export -f process_protein # Export the function so it can be used by parallel

# Parallel processing
if [ $(wc -l < "$merged_regions_file") -gt 1 ]; then # Do not execute if the input file contains only the header
    tail -n +2 "$merged_regions_file" | parallel --colsep '\t' -j "$THREADS" process_protein {1} {2} {3} {4} "$proteome_GWAS_dir" "$output_per_region_dir"
else
    echo "Warning: No regions to process in $merged_regions_file after header."
fi

echo "Step 2 finished. SNPs extracted per region."
echo "-----------------------------------------------------------"

# Step 3: Merge cis GWS SNPs files by protein
echo "Step 3: Merging GWS SNPs files by protein..."

# Use find to process .txt files in $output_per_region_dir
# This prevents errors if no .txt files are found
find "$output_per_region_dir" -name "*.txt" -type f -print0 | while IFS= read -r -d $'\0' protein_region_file; do
    # Extract the Protein name component from the filename
    protein_name=$(basename "$protein_region_file" | sed 's/_chr[0-9XYM]*_[0-9]*_[0-9]*\.txt//')
    merged_protein_file="${output_per_protein_dir}/${protein_name}_cis_GWS.txt"

    if [ ! -f "$merged_protein_file" ]; then
        # If the target merged file doesn't exist yet, write the header to it
        head -n 1 "$protein_region_file" > "$merged_protein_file"
    fi
    # Append the data lines (skipping the header) from the source file
    tail -n +2 "$protein_region_file" >> "$merged_protein_file"
done

echo "Step 3 finished. SNPs merged per protein."
echo "-----------------------------------------------------------"

# Step 4: Keep only proteins with at least one GWS SNP
echo "Step 4: Cleaning up protein files with no GWS SNPs..."

# Use find to process files in $output_per_protein_dir
find "$output_per_protein_dir" -name "*_cis_GWS.txt" -type f -print0 | while IFS= read -r -d $'\0' file; do
    line_count=$(wc -l < "$file")
    # Delete files that have only a header line (1 line) or are empty (0 lines)
    if [ "$line_count" -le 1 ]; then
        rm "$file"
    fi
done

echo "Step 4 finished. Cleanup complete."
echo "==========================================================="
echo "All steps completed."