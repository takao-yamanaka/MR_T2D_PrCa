import os
import pandas as pd
import numpy as np
from mpmath import mp, mpf, log10

# =========================================
# Configuration and Parameter Definitions #
# =========================================
# Set high precision for -log10(P) calculation
mp.dps = 10  # mpmath precision (decimal places)

# Input/output paths for each ancestry
file_pairs = {
    "AFR": {
        "input": "Sumstats/PrCa/Original/MVP_R4.1000G_AGR.Phe_185.AFR.GIA.dbGaP.txt.gz",
        "output": "Sumstats/PrCa/Processed/AFR_PrCaGWAS_processed.txt.gz"
    },
    "AMR": {
        "input": "Sumstats/PrCa/Original/MVP_R4.1000G_AGR.Phe_185.AMR.GIA.dbGaP.txt.gz",
        "output": "Sumstats/PrCa/Processed/AMR_PrCaGWAS_processed.txt.gz"
    }
}

# Set of valid alleles (single character, uppercase) for SNP filtering
valid_alleles = {"A", "T", "C", "G"}

# Mapping of original column names to standardized names
ORIGINAL_COLUMN_NAMES_TO_NEW_NAMES = {
    "SNP_ID": "SNP",
    "chrom": "chr",
    "pos": "pos",
    "alt": "EA",
    "ref": "NEA",
    "af": "EAF",
    "or": "OR",
    "ci": "CI",
    "pval": "pval",
    "num_samples": "N"
}

# ======================================
# Define function to compute -log10(P) #
# ======================================
def compute_mlog10p(pval):
    if pd.isna(pval):
        return np.nan
    try:
        val = mpf(pval)
        if val == 0:
            return np.inf
        if not (0 < val <= 1):
            return np.nan
        return float(-log10(val))
    except:
        return np.nan

# =========================
# Main processing function
# =========================
def process_file(input_path, output_path):
    print(f"Processing {input_path}...")

    # Load input file
    df = pd.read_csv(input_path, sep='\t', compression='gzip')

    # Rename columns using global mapping
    df = df.rename(columns=ORIGINAL_COLUMN_NAMES_TO_NEW_NAMES)

    # Clean alleles
    df['EA'] = df['EA'].str.upper()
    df['NEA'] = df['NEA'].str.upper()
    df = df[df['EA'].isin(valid_alleles) & df['NEA'].isin(valid_alleles)]

    # Split CI and compute beta, se
    df[['lower_ci', 'upper_ci']] = df['CI'].str.split(',', expand=True).astype(float)
    df['beta'] = np.log(df['OR'])
    df['se'] = (np.log(df['upper_ci']) - np.log(df['lower_ci'])) / (2 * 1.96)

    # Convert types
    df['chr'] = pd.to_numeric(df['chr'], errors='coerce')
    df['pos'] = pd.to_numeric(df['pos'], errors='coerce')
    df['EAF'] = pd.to_numeric(df['EAF'], errors='coerce')
    df['pval'] = pd.to_numeric(df['pval'], errors='coerce')
    df['N'] = pd.to_numeric(df['N'], errors='coerce')

    # Drop rows with missing essential values
    df.dropna(subset=['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'N'], inplace=True)

    # Remove multiallelic SNPs and duplicates
    # A multiallelic site here means different allele pairs (EA/NEA combinations) at the same chr:pos
    # We exclude such sites and retain only the first occurrence among bi-allelic duplicates
    df['allele_pair'] = df.apply(lambda x: ":".join(sorted([x['EA'], x['NEA']])), axis=1)
    df['chr_pos'] = df['chr'].astype(str) + ":" + df['pos'].astype(str)
    allele_counts = df.groupby('chr_pos')['allele_pair'].nunique()
    multiallelic_sites = allele_counts[allele_counts > 1].index
    df = df[~df['chr_pos'].isin(multiallelic_sites)]
    df = df.drop_duplicates(subset=['chr_pos'], keep='first')
    df = df.drop(columns=['allele_pair', 'chr_pos'])

    # Sort by chromosome and position
    df['chr_sort_key'] = df['chr'].astype(str).str.upper().replace('X', '23').replace('Y', '24') \
                         .replace('MT', '25').replace('M', '25')
    df['chr_sort_key'] = pd.to_numeric(df['chr_sort_key'], errors='coerce').fillna(99)
    df = df.sort_values(by=['chr_sort_key', 'pos']).drop(columns=['chr_sort_key'])

    # Compute -log10(P)
    df['MLOG10P'] = df['pval'].apply(compute_mlog10p)

    # Reorder columns
    df = df[['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'N', 'MLOG10P']]
    df['chr'] = df['chr'].astype(int)
    df['pos'] = df['pos'].astype(int)

    # Save as gzip
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    df.to_csv(output_path, sep='\t', index=False, compression='gzip')
    print(f"Saved to {output_path}")

# Run processing for all defined populations
for pop, conf in file_pairs.items():
    process_file(conf['input'], conf['output'])

print("All populations processed.")
