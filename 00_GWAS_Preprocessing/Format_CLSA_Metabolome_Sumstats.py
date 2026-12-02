import os
import pandas as pd
import glob
import logging
import re
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm
import numpy as np
from mpmath import mp, mpf, log10

# --- Configuration ---
# Input and output directories
input_dir = "Sumstats/Metabolome/CLSA/Original/"
output_dir = "Sumstats/Metabolome/CLSA/Processed/"
os.makedirs(output_dir, exist_ok=True)

# Columns to read from the original CLSA GWAS files
columns_to_use = [
    'rsid', 'effect_allele', 'other_allele', 'effect_allele_frequency', 'beta', 'standard_error', 'p_value',
    'chromosome', 'base_pair_location'
]

# Define data type
dtype_spec = {
    'rsid': str,
    'chromosome': str,
    'base_pair_location': 'Int64',
    'effect_allele': str,
    'other_allele': str,
    'effect_allele_frequency': float,
    'beta': float,
    'standard_error': float,
    'p_value': str
}

# Column renaming map to harmonized output
rename_columns = {
    'rsid': 'SNP',
    'effect_allele': 'EA',
    'other_allele': 'NEA',
    'effect_allele_frequency': 'EAF',
    'beta': 'beta',
    'standard_error': 'se',
    'p_value': 'pval',
    'chromosome': 'chr',
    'base_pair_location': 'pos'
}

# Final output column order
output_columns_order = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'MLOG10P']

# Logging setup
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

mp.dps = 10

# Approximate lower bound for P-values that can be safely handled by NumPy's float (below this, underflow is possible)
NUMPY_FLOAT_P_LOWER_BOUND = np.finfo(float).tiny # Approximately 2.225e-308

def compute_mlog10p_numeric_output(pval_str):
    """
    Computes -log10(P) from a P-value string using high precision.
    Returns np.nan for invalid inputs, np.inf for P=0.
    """
    if not isinstance(pval_str, str) or pd.isna(pval_str):
        return np.nan
    pval_str_cleaned = pval_str.strip()
    if pval_str_cleaned.upper() in ["NA", "", "NONE"]:
        return np.nan

    # Attempt processing with NumPy
    try:
        val_float = float(pval_str_cleaned) # First, convert to Python float

        # Case where Python float becomes 0.0
        if val_float == 0.0:
            # Check if the original string was actually "0" or "0.0"
            if pval_str_cleaned == "0" or pval_str_cleaned == "0.0":
                return np.inf # True P=0
            else:
                # String was not "0", but float became 0 -> possibility of underflow -> proceed to mpmath
                pass

        # If P-value is within the valid range (0, 1] AND not too small
        elif 0 < val_float <= 1 and val_float >= NUMPY_FLOAT_P_LOWER_BOUND:
            # If val_float is greater than tiny and less than or equal to 1, calculate with numpy
            return -np.log10(val_float)

        # Otherwise (negative value, value > 1, or a positive value smaller than tiny) -> evaluate strictly with mpmath
        else:
            pass

    except (ValueError, OverflowError): # float conversion failed (e.g., non-numeric string or exponent too large)
        pass

    # High-precision calculation with mpmath (if not processed with numpy)
    try:
        val_mpf = mpf(pval_str_cleaned)
        if val_mpf == 0: # Strict zero check with mpmath
            return np.inf
        if not (0 < val_mpf <= 1): # Strict range check with mpmath
            return np.nan
        mlog10_val = -log10(val_mpf)
        return float(mlog10_val)
    except (ValueError, TypeError, OverflowError): # If mpmath also cannot process it
        return np.nan



def process_file(filepath, output_dir):
    filename = os.path.basename(filepath)

    if not filename.endswith(".tsv.gz"):
        return None
    output_basename = filename.replace(".h.tsv.gz", ".txt.gz")
    output_path = os.path.join(output_dir, output_basename)

    if os.path.exists(output_path):
        logging.info(f"Skipping {filename}, output already exists: {output_path}")
        return output_path

    try:
        # Load the file and rename columns
        df = pd.read_csv(filepath, sep='\t', usecols=columns_to_use, dtype=dtype_spec)
        df.rename(columns=rename_columns, inplace=True)

        # Convert the 'chr' column to a numeric type. errors='coerce' turns
        # any non-numeric values (e.g., 'X', 'Y') into NaN (Not a Number).
        df['chr'] = pd.to_numeric(df['chr'], errors='coerce')

        # Drop rows that have missing values in any of the essential columns.
        # This also effectively removes rows where 'chr' could not be converted to a number (i.e., became NaN).
        df.dropna(subset=['SNP', 'chr', 'pos', 'EA', 'NEA', 'beta', 'se', 'pval'], inplace=True)

        # Filter the DataFrame to keep only autosomal chromosomes (1-22).
        df = df[df['chr'].between(1, 22)]
        df['chr'] = df['chr'].astype(int)


        # Calculate MLOG10P from the 'pval' string column before it's converted to numeric
        df['MLOG10P'] = df['pval'].apply(compute_mlog10p_numeric_output)


        # Filter out non-standard alleles (keep only A, T, C, G SNPs)
        df = df[df['EA'].isin(['A', 'T', 'C', 'G']) & df['NEA'].isin(['A', 'T', 'C', 'G'])]


        # Remove duplicates by SNP + allele combination (keep first)
        df.drop_duplicates(subset=['SNP', 'EA', 'NEA'], inplace=True)

        # Multiallelic SNP filter: remove SNPs with multiple allele pairs (e.g., A:T and A:C)
        df['allele_pair'] = df.apply(lambda x: ':'.join(sorted([x['EA'], x['NEA']])), axis=1)
        allele_counts = df.groupby('SNP')['allele_pair'].nunique()
        multiallelic_snps = allele_counts[allele_counts > 1].index
        df = df[~df['SNP'].isin(multiallelic_snps)]
        df.drop(columns=['allele_pair'], inplace=True)

        # Select and reorder columns for output
        df = df[output_columns_order]

        # Sort by chromosome and position
        df = df.sort_values(by=['chr', 'pos'])

        # Save the processed GWAS summary stats
        df.to_csv(output_path, sep='\t', index=False, compression='gzip', na_rep='NA')
        logging.info(f"Saved processed file: {output_path}")
        return output_path
    except Exception as e:
        logging.error(f"Error processing file {filename}: {e}", exc_info=True)
        return None

def main():
    # List all .tsv.gz files in the input directory
    input_files = glob.glob(os.path.join(input_dir, "*.tsv.gz"))
    results = []

    # Process files in parallel
    with ProcessPoolExecutor(max_workers=30) as executor:
        futures = {executor.submit(process_file, file, output_dir): file for file in input_files}
        for future in tqdm(as_completed(futures), total=len(futures), desc="Processing files"):
            result = future.result()
            if result:
                results.append(result)

    logging.info(f"Processed {len(results)} files successfully.")

if __name__ == "__main__":
    main()
