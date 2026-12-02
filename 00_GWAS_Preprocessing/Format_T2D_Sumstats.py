import os
import pandas as pd
import numpy as np
from mpmath import mp, mpf, log10
import gwaslab as gl


# =========================================
# Configuration and Parameter Definitions #
# =========================================
# Reference VCF for rsID assignment (dbSNP Build 157, GRCh37)
ref_rsid_vcf = "ReferenceData/dbsnp/GCF_000001405.25.gz"

# Set high precision for -log10(P) calculation
mp.dps = 10  # mpmath precision (decimal places)

# Input and output directory paths
input_dir = "Sumstats/T2D/Original"
output_dir = "Sumstats/T2D/Processed"
os.makedirs(output_dir, exist_ok=True) # Create output directory if it doesn't exist

# Define populations: input file prefix to output file prefix
pop_map = {"EUR": "EUR", "EAS": "EAS", "AFA": "AFR", "HIS": "AMR"}

# Set of valid alleles (single character, uppercase) for SNP filtering
valid_alleles = {"A", "T", "C", "G"}

# Mapping of original column indices to standard internal column names
ORIGINAL_COLUMN_NAMES_TO_NEW_NAMES = {
    "Chromsome": "chr",
    "Position": "pos",
    "EffectAllele": "EA",
    "NonEffectAllele": "NEA",
    "EAF": "EAF",
    "Beta": "beta",
    "SE": "se",
    "Pval": "P",
    "Ncases": "N_case",
    "Ncontrols": "N_control"
}

# ======================================
# Define function to compute -log10(P) #
# ======================================
def compute_mlog10p_numeric_output(pval_str):
    """
    Computes -log10(P) from a P-value string using high precision.
    Returns np.nan for invalid inputs, np.inf for P=0.
    """
    if not isinstance(pval_str, str) or pd.isna(pval_str): # Handle non-string or actual NaN
        return np.nan

    pval_str_cleaned = pval_str.strip()
    # Handle common string representations of missing data
    if pval_str_cleaned.upper() in ["NA", "", "NONE"]:
        return np.nan

    try:
        val_mpf = mpf(pval_str_cleaned) # Convert string to mpmath float for high precision

        if val_mpf == 0: # P-value is exactly zero
            return np.inf # -log10(0) is infinity

        # P-values must be in the range (0, 1]
        if not (0 < val_mpf <= 1):
            return np.nan # P-values outside this range are invalid

        mlog10_val = -log10(val_mpf)
        return float(mlog10_val) # Convert mpmath float to standard Python float (can be inf)

    except (ValueError, TypeError, OverflowError): # Handle errors during conversion or math operations
        return np.nan


# ===========================
# Loop over each population #
# ===========================
for pop in pop_map:
    input_file = os.path.join(input_dir, f"{pop}_Metal_LDSC-CORR_Neff.v2.txt")
    output_file = os.path.join(output_dir, f"{pop_map[pop]}_T2DGWAS_processed.txt.gz")

    print(f"Processing {input_file}...")

    # Step 1: Load and initially filter the original summary statistics
    try:
        # Read all columns as strings initially to preserve P-value precision and handle "NA" strings.
        # keep_default_na=False and na_filter=False prevent pandas from interpreting "NA" as np.nan automatically.
        df = pd.read_csv(input_file, sep='\t', dtype=str, keep_default_na=False, na_filter=False)
    except FileNotFoundError:
        print(f"Error: Input file {input_file} not found. Skipping.")
        continue

    df.columns = df.columns.str.strip() # Strip whitespace from column names

    # Step 1a: rename columns
    # Rename columns based on their original index using the global mapping
    # This relies on the fixed order of columns in the input file.
    try:
        df = df.rename(columns=ORIGINAL_COLUMN_NAMES_TO_NEW_NAMES)
    except IndexError:
        print(f"Error: Could not rename columns by index for file {input_file}. "
              f"A specified column index was out of bounds. Skipping.")
        continue

    # Step 1b: Basic data cleaning and type conversion
    # Convert allele columns to uppercase for consistent validation
    df['EA'] = df['EA'].str.upper()
    df['NEA'] = df['NEA'].str.upper()
    # Filter for valid single-nucleotide alleles
    df = df[(df['EA'].isin(valid_alleles)) & (df['NEA'].isin(valid_alleles))]

    # Convert relevant columns to numeric types, coercing errors to NaN
    numeric_cols_float = ['beta', 'se', 'EAF', 'N_case', 'N_control']
    for col in numeric_cols_float:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    df['pos'] = pd.to_numeric(df['pos'], errors='coerce', downcast='integer') # Position should be integer

    # Drop rows with essential data missing (NaNs after conversion)
    essential_cols_for_dropna = ['chr', 'pos', 'EA', 'NEA', 'beta', 'se', 'P', 'EAF', 'N_case', 'N_control']
    df.dropna(subset=essential_cols_for_dropna, inplace=True)

    # Step 1c: Derive N (total sample size) and SNPID
    df['N'] = df['N_case'] + df['N_control']
    df['SNPID'] = df['chr'].astype(str) + ":" + df['pos'].astype(str) + ":" + df['EA'].astype(str) + ":" + df['NEA'].astype(str)

    # Select and reorder columns for further processing
    # The 'P' column is still string here; will be converted to numeric later for gwaslab
    df = df[['SNPID', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'P', 'N']]

    # Step 1d: Remove multiallelic SNPs and duplicates
    # A multiallelic site here means different allele pairs (EA/NEA combinations) at the same chr:pos
    df['allele_pair'] = df.apply(lambda x: ":".join(sorted([x['EA'], x['NEA']])), axis=1) # Standardize allele pair representation
    df['chr_pos'] = df['chr'].astype(str) + ":" + df['pos'].astype(str)

    # Count unique allele pairs per chr:pos
    allele_counts = df.groupby('chr_pos')['allele_pair'].nunique()
    multiallelic_sites = allele_counts[allele_counts > 1].index # Identify sites with more than one unique allele pair
    df = df[~df['chr_pos'].isin(multiallelic_sites)] # Filter out multiallelic sites

    # Drop duplicate entries for the same chr:pos and standardized allele_pair (e.g. A/T vs T/A if not handled by sorting)
    df = df.drop_duplicates(subset=['chr_pos', 'allele_pair'], keep='first')
    df = df.drop(columns=['allele_pair', 'chr_pos']) # Remove temporary columns

    # Step 1e: Sort by chromosome and position
    df['chr_sort_key'] = df['chr'].astype(str).str.upper() \
        .replace('X', '23').replace('Y', '24').replace('MT', '25').replace('M', '25')
    df['chr_sort_key'] = pd.to_numeric(df['chr_sort_key'], errors='coerce').fillna(99) # Place non-standard chroms last
    df['pos'] = df['pos'].astype(int) # Ensure 'pos' is integer for sorting
    df = df.sort_values(by=['chr_sort_key', 'pos']).drop(columns=['chr_sort_key'])

    # Step 2: Compute -log10(P) as MLOG10P
    df['MLOG10P'] = df['P'].apply(compute_mlog10p_numeric_output)

    # Prepare 'P' column for gwaslab: convert to numeric.
    df['P_numeric'] = pd.to_numeric(df['P'], errors='coerce')

    # Step 3: Use GWASLab for rsID assignment and final formatting
    try:
        # Initialize gwaslab Sumstats object
        sumstats = gl.Sumstats(df,
                               snpid="SNPID", chrom="chr", pos="pos", ea="EA", nea="NEA",
                               eaf="EAF", beta="beta", se="se",
                               p="P_numeric",     # Use the numerically converted P-value column
                               n="N",
                               mlog10p="MLOG10P", # This is already numeric (float, can contain np.inf, np.nan)
                               build="19")        # Specify genome build (GRCh37)

        sumstats.basic_check() # Perform basic sanity checks on the Sumstats object

        # Assign rsIDs using the reference VCF.
        sumstats.assign_rsid(ref_rsid_vcf=ref_rsid_vcf,
                             chr_dict=gl.get_number_to_NC(build="19"),
                             n_cores=4)

        # Liftover from Build 37 to Build 38
        sumstats.liftover(n_cores=4,
                          from_build="19",
                          to_build="38",
                          remove=True)


        # Prepare the final DataFrame for output
        temp_df = sumstats.data.rename(columns={
            'rsID': 'SNP', 'CHR': 'chr', 'POS': 'pos', 'EA': 'EA', 'NEA': 'NEA',
            'EAF': 'EAF', 'BETA': 'beta', 'SE': 'se', 'P': 'pval', 'N': 'N',
            'MLOG10P': 'MLOG10P'
        })

        # Select and order final output columns
        output_cols = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'N', 'MLOG10P']
        temp_df = temp_df[output_cols]

        # Remove rows where rsID (SNP column) was not assigned
        temp_df = temp_df.dropna(subset=['SNP'])

        print(f"Saving processed data for {pop} to {output_file}...")
        # Save to a gzip-compressed tab-delimited file.
        temp_df.to_csv(output_file, sep='\t', index=False, compression='gzip', na_rep='NA')
        print(f"Successfully processed and saved {pop}.")

    except Exception as e:
        # Catch any other exceptions during gwaslab processing
        print(f"An error occurred during GWASLab processing for {pop}: {e}")
        import traceback
        print("Traceback:")
        print(traceback.format_exc())
        print(f"Skipping saving for {pop} due to this error.")
        continue # Continue to the next population

print("All populations processed.")
