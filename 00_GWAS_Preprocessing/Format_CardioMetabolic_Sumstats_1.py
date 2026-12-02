import os
import pandas as pd
import glob
import logging
import re
from tqdm import tqdm
import numpy as np
from mpmath import mp, mpf, log10

# ==========
# Settings #
# ==========
# Set mpmath precision for -log10(P) calculations
mp.dps = 10

# Lower bound for P-values that can be safely handled by NumPy float;
# values smaller than this will be processed with mpmath for -log10(P)
NUMPY_FLOAT_P_LOWER_BOUND = np.finfo(float).tiny # Approximately 2.225e-308

# Final output columns
OUTPUT_COLUMNS_ORDER = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'MLOG10P']

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')


# =================================
# Function to calculate -log10(P) #
# =================================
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
        val_float = float(pval_str_cleaned)

        if val_float == 0.0:
            # Check if the original string was actually "0" or "0.0"
            if pval_str_cleaned == "0" or pval_str_cleaned == "0.0":
                return np.inf  # True P=0
            else:
                # String was not "0", but float became 0 -> possibility of underflow
                pass # Proceed to mpmath for high-precision calculation

        # If P-value is within the valid range (0, 1] AND not too small
        elif 0 < val_float <= 1 and val_float >= NUMPY_FLOAT_P_LOWER_BOUND:
            return -np.log10(val_float)

        # Otherwise (negative value, value > 1, or a positive value smaller than tiny), evaluate with mpmath
        else:
            pass

    except (ValueError, OverflowError):
        # If float conversion fails (e.g., non-numeric string or exponent too large)
        pass

    # High-precision calculation with mpmath
    try:
        val_mpf = mpf(pval_str_cleaned)
        if val_mpf == 0:
            return np.inf
        if not (0 < val_mpf <= 1):
            return np.nan
        mlog10_val = -log10(val_mpf)
        return float(mlog10_val)
    except (ValueError, TypeError, OverflowError):
        # If mpmath also cannot process it
        return np.nan


# ===============================
# Summary statistics formatting #
# ===============================
# Function to process each file
def process_file(filepath, output_path, columns_to_use, dtype_spec, rename_columns, use_snpid=False):

    filename = os.path.basename(filepath)

    if os.path.exists(output_path):
        logging.info(f"Skipping {filename}, output already exists: {output_path}")
        return output_path

    try:
        # Load the file and rename columns
        df = pd.read_csv(filepath, sep='\s+', usecols=columns_to_use, dtype=dtype_spec)
        df.rename(columns=rename_columns, inplace=True)

        has_chr_pos = 'chr' in df.columns and 'pos' in df.columns

        # Convert alleles to uppercase (just in case)
        df['EA'] = df['EA'].str.upper()
        df['NEA'] = df['NEA'].str.upper()

        if use_snpid:
            # Generate SNPID using chr:pos:EA:NEA format
            df['SNP'] = df['chr'].astype(str) + ":" + df['pos'].astype(str) + ":" + df['EA'].astype(str) + ":" + df['NEA'].astype(str)
        else:
            # Clean SNP column by extracting rsID only
            df['SNP'] = df['SNP'].str.extract(r'^(rs\d+)', expand=False)


        # Dynamically define essential columns for dropna
        essential_cols_subset = ['SNP', 'EA', 'NEA', 'beta', 'se', 'pval']
        if has_chr_pos:
            df['chr'] = pd.to_numeric(df['chr'], errors='coerce')
            essential_cols_subset.extend(['chr', 'pos'])

        # Drop rows that have missing values in any of the essential columns.
        df.dropna(subset=essential_cols_subset, inplace=True)

        # Conditional processing based on presence of chr and pos
        if has_chr_pos:
            # Filter for autosomal chromosomes (1-22) only.
            df = df[df['chr'].between(1, 22)]
            df['chr'] = df['chr'].astype(int)


        # Calculate MLOG10P
        df['MLOG10P'] = df['pval'].apply(compute_mlog10p_numeric_output)

        # Filter out non-standard alleles (keep only A, T, C, G).
        df = df[df['EA'].isin(['A', 'T', 'C', 'G']) & df['NEA'].isin(['A', 'T', 'C', 'G'])]

        # Remove duplicates by SNP + allele combination.
        df.drop_duplicates(subset=['SNP', 'EA', 'NEA'], inplace=True)

        # Filter out multi-allelic SNPs.
        df['allele_pair'] = df.apply(lambda x: ':'.join(sorted([x['EA'], x['NEA']])), axis=1)
        allele_counts = df.groupby('SNP')['allele_pair'].nunique()
        multiallelic_snps = allele_counts[allele_counts > 1].index
        df = df[~df['SNP'].isin(multiallelic_snps)]
        df.drop(columns=['allele_pair'], inplace=True)

        # Select and reorder columns for output.
        # Some columns might not exist, so select only the columns that are present in the dataframe.
        final_columns = [col for col in OUTPUT_COLUMNS_ORDER if col in df.columns]
        df = df[final_columns]

        # Sort by chromosome and position (when the file has them).
        if has_chr_pos:
            df = df.sort_values(by=['chr', 'pos'])

        # Save the processed file.
        df.to_csv(output_path, sep='\t', index=False, compression='gzip', na_rep='NA')
        logging.info(f"Saved processed file: {output_path}")
        return output_path
    except FileNotFoundError:
        logging.error(f"ERROR: Input file not found: {filepath}")
        return None
    except Exception as e:
        logging.error(f"Error processing file {filename}: {e}", exc_info=True)
        return None

# Function to apply formatting to all files
def main():
    """
    Reads metadata and executes sequential processing for each file.
    """
    gwas_list_file = '00_GWAS_Preprocessing/CardioMetabolic_GWAS_FormatList.txt'

    try:
        gwas_list_df = pd.read_csv(gwas_list_file, sep='\t', header=0)
    except FileNotFoundError:
        logging.error(f"Configuration file not found: {gwas_list_file}")
        return

    # Mapping from harmonized roles to final output column names.
    HARMONIZED_RENAMES = {
        'SNP': 'SNP', 'chr': 'chr', 'pos': 'pos', 'EA': 'EA', 'NEA': 'NEA',
        'EAF': 'EAF', 'beta': 'beta', 'se': 'se', 'pval': 'pval'
    }

    # Mapping from harmonized roles to data types.
    HARMONIZED_DTYPES = {
        'SNP': str, 'chr': str, 'pos': 'Int64', 'EA': str, 'NEA': str,
        'EAF': float, 'beta': float, 'se': float, 'pval': str
    }

    # Process each row of the GWAS list.
    results = []
    for _, row in tqdm(gwas_list_df.iterrows(), total=gwas_list_df.shape[0], desc="Processing GWAS files"):
        filename_prefix = row['filename_prefix']


        # Generate input and output paths.
        input_file = f"Sumstats/CardioMetabolic/Original/{filename_prefix}_GWAS.txt.gz"
        output_file = f"Sumstats/CardioMetabolic/Processed/Formatted/{filename_prefix}_GWAS_formatted.txt.gz"

        # Create the output directory if it does not exist.
        os.makedirs(os.path.dirname(output_file), exist_ok=True)

        # --- Build dynamic settings for each file ---

        # Mapping from the GWAS list column headers to standard roles.
        list_col_to_role = {
            'SNP_col': 'SNP', 'chr_col': 'chr', 'pos_col': 'pos', 'EA_col': 'EA',
            'NEA_col': 'NEA', 'EAF_col': 'EAF', 'beta_col': 'beta', 'se_col': 'se',
            'pval_col': 'pval'
        }

        columns_to_use = []
        dtype_spec = {}
        rename_columns = {}

        use_snpid = pd.isna(row.get('SNP_col'))  # Use SNPID if SNP_col is missing

        for list_col, role in list_col_to_role.items():
            # Get the actual column name from the GWAS list row.
            actual_col_name = row.get(list_col)

            # Add settings only if the column name is not NA and actually exists.
            if pd.notna(actual_col_name):
                columns_to_use.append(actual_col_name)
                dtype_spec[actual_col_name] = HARMONIZED_DTYPES[role]
                rename_columns[actual_col_name] = HARMONIZED_RENAMES[role]

        # If no columns are specified for the file, skip it.
        if not columns_to_use:
            logging.warning(f"No columns specified for file {input_file}. Skipping.")
            continue

        # Execute file processing.
        result = process_file(input_file, output_file, columns_to_use, dtype_spec, rename_columns, use_snpid)
        if result:
            results.append(result)

    logging.info(f"Number of files processed successfully: {len(results)}")

if __name__ == "__main__":
    main()
