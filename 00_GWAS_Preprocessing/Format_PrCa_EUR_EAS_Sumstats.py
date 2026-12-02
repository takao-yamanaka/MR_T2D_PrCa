import os
import pandas as pd
import numpy as np
from mpmath import mp, mpf, log10
import gwaslab as gl

# =========================================
# Configuration and Parameter Definitions #
# =========================================
# Reference VCF for rsID assignment (dbSNP Build 157, GRCh38)
ref_rsid_vcf = "ReferenceData/dbsnp/GCF_000001405.40.gz"

# Set high precision for -log10(P) calculation
mp.dps = 10  # mpmath precision (decimal places)

# Input and output directory paths
input_dir = "Sumstats/PrCa/Original"
output_dir = "Sumstats/PrCa/Processed"
os.makedirs(output_dir, exist_ok=True)  # Create output directory if it doesn't exist

# Define populations and input sample sizes
pop_config = {
    "EUR": {"file": "GCST90274714.h.tsv.gz", "N": 726828},
    "EAS": {"file": "GCST90274716.h.tsv.gz", "N": 106599}
}

# Set of valid alleles (single character, uppercase) for SNP filtering
valid_alleles = {"A", "T", "C", "G"}

# Mapping of original column names to standardized names
ORIGINAL_COLUMN_NAMES_TO_NEW_NAMES = {
    "chromosome": "chr",
    "base_pair_location": "pos",
    "effect_allele": "EA",
    "other_allele": "NEA",
    "beta": "beta",
    "standard_error": "se",
    "effect_allele_frequency": "EAF",
    "p_value": "P"
}

# ======================================
# Define function to compute -log10(P) #
# ======================================
def compute_mlog10p(pval_str):
    """
    Computes -log10(P) using high precision.
    Returns np.nan for invalid input, np.inf if p=0.
    """
    if not isinstance(pval_str, str) or pd.isna(pval_str):
        return np.nan
    pval_str = pval_str.strip()
    if pval_str.upper() in ["NA", "", "NONE"]:
        return np.nan
    try:
        val = mpf(pval_str)
        if val == 0:
            return np.inf
        if not (0 < val <= 1):
            return np.nan
        return float(-log10(val))
    except:
        return np.nan

# ===========================
# Loop over each population #
# ===========================
for pop, conf in pop_config.items():
    input_path = os.path.join(input_dir, conf["file"])
    output_path = os.path.join(output_dir, f"{pop}_PrCaGWAS_processed.txt.gz")
    print(f"Processing {input_path}...")

    # Step 1: Load and preprocess data
    try:
        df = pd.read_csv(input_path, sep='\t', dtype=str, compression='gzip',
                         keep_default_na=False, na_filter=False)
    except FileNotFoundError:
        print(f"File not found: {input_path}. Skipping.")
        continue

    # Step 1a: Rename columns and validate alleles
    df.columns = df.columns.str.strip()
    df = df.rename(columns=ORIGINAL_COLUMN_NAMES_TO_NEW_NAMES)

    df['EA'] = df['EA'].str.upper()
    df['NEA'] = df['NEA'].str.upper()
    df = df[df['EA'].isin(valid_alleles) & df['NEA'].isin(valid_alleles)]

    # Step 1b: Convert numeric columns and drop rows with missing essential values
    for col in ['chr', 'pos', 'beta', 'se', 'EAF']:
        df[col] = pd.to_numeric(df[col], errors='coerce')

    df.dropna(subset=['chr', 'pos', 'EA', 'NEA', 'beta', 'se', 'EAF', 'P'], inplace=True)

    # Step 1c: Derive total sample size and create SNPID
    df['N'] = conf['N']
    df['SNPID'] = df['chr'].astype(str) + ":" + df['pos'].astype(str) + ":" + df['EA'] + ":" + df['NEA']  # SNPID column is required for the GWASlab input.

    # Step 1d: Remove multiallelic SNPs and duplicates
    # A multiallelic site here means different allele pairs (EA/NEA combinations) at the same chr:pos
    # We exclude such sites and retain only the first occurrence among bi-allelic duplicates
    df['allele_pair'] = df.apply(lambda x: ":".join(sorted([x['EA'], x['NEA']])), axis=1)
    df['chr_pos'] = df['chr'].astype(str) + ":" + df['pos'].astype(str)
    allele_counts = df.groupby('chr_pos')['allele_pair'].nunique()
    multiallelic_sites = allele_counts[allele_counts > 1].index
    df = df[~df['chr_pos'].isin(multiallelic_sites)]
    df = df.drop_duplicates(subset=['chr_pos', 'allele_pair'], keep='first')
    df.drop(columns=['allele_pair', 'chr_pos'], inplace=True)

    # Step 1e: Sort by chromosome and position
    df['chr_sort_key'] = df['chr'].astype(str).str.upper() \
        .replace('X', '23').replace('Y', '24').replace('MT', '25').replace('M', '25')
    df['chr_sort_key'] = pd.to_numeric(df['chr_sort_key'], errors='coerce').fillna(99)
    df = df.sort_values(by=['chr_sort_key', 'pos']).drop(columns=['chr_sort_key'])

    # Step 2: Compute -log10(P) as MLOG10P and convert P to numeric
    df['MLOG10P'] = df['P'].apply(compute_mlog10p)
    df['P_numeric'] = pd.to_numeric(df['P'], errors='coerce')

    # Step 3: Use GWASLab for rsID assignment and final formatting
    try:
        sumstats = gl.Sumstats(df,
                               snpid="SNPID", chrom="chr", pos="pos", ea="EA", nea="NEA",
                               eaf="EAF", beta="beta", se="se",
                               p="P_numeric", n="N", mlog10p="MLOG10P", build="38")
        sumstats.basic_check()

        # Assign rsIDs using the reference VCF
        sumstats.assign_rsid(ref_rsid_vcf=ref_rsid_vcf,
                             chr_dict=gl.get_number_to_NC(build="38"), n_cores=40)

        # Prepare final output DataFrame
        temp_df = sumstats.data.rename(columns={
            'rsID': 'SNP', 'CHR': 'chr', 'POS': 'pos', 'EA': 'EA', 'NEA': 'NEA',
            'EAF': 'EAF', 'BETA': 'beta', 'SE': 'se', 'P': 'pval', 'N': 'N', 'MLOG10P': 'MLOG10P'
        })
        temp_df = temp_df[['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'N', 'MLOG10P']]
        temp_df.dropna(subset=['SNP'], inplace=True)

        print(f"Saving processed data for {pop} to {output_path}...")
        temp_df.to_csv(output_path, sep='\t', index=False, compression='gzip', na_rep='NA')
        print(f"Successfully processed and saved {pop}.")

    except Exception as e:
        print(f"An error occurred during GWASLab processing for {pop}: {e}")
        import traceback
        print("Traceback:")
        print(traceback.format_exc())
        print(f"Skipping saving for {pop} due to this error.")
        continue

print("All populations processed.")
