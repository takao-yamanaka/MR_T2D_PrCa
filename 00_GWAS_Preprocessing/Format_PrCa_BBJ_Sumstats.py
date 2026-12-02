import os
import pandas as pd
import logging
import numpy as np
from mpmath import mp, mpf, log10

# ==========
# Settings #
# ==========
mp.dps = 10
NUMPY_FLOAT_P_LOWER_BOUND = np.finfo(float).tiny
OUTPUT_COLUMNS_ORDER = ['SNP', 'chr', 'pos', 'EA', 'NEA', 'EAF', 'beta', 'se', 'pval', 'MLOG10P']

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')


def compute_mlog10p_numeric_output(pval_str):
    if not isinstance(pval_str, str) or pd.isna(pval_str):
        return np.nan
    pval_str_cleaned = pval_str.strip()
    if pval_str_cleaned.upper() in ["NA", "", "NONE"]:
        return np.nan

    try:
        val_float = float(pval_str_cleaned)

        if val_float == 0.0:
            if pval_str_cleaned == "0" or pval_str_cleaned == "0.0":
                return np.inf
        elif 0 < val_float <= 1 and val_float >= NUMPY_FLOAT_P_LOWER_BOUND:
            return -np.log10(val_float)

    except (ValueError, OverflowError):
        pass

    try:
        val_mpf = mpf(pval_str_cleaned)
        if val_mpf == 0:
            return np.inf
        if not (0 < val_mpf <= 1):
            return np.nan
        return float(-log10(val_mpf))
    except (ValueError, TypeError, OverflowError):
        return np.nan


def process_file(filepath, output_path, columns_to_use, dtype_spec, rename_columns):
    filename = os.path.basename(filepath)

    try:
        df = pd.read_csv(filepath, sep='\t', usecols=columns_to_use, dtype=dtype_spec)
        df.rename(columns=rename_columns, inplace=True)

        df['chr'] = pd.to_numeric(df['chr'], errors='coerce')
        df.dropna(subset=['SNP', 'chr', 'pos', 'EA', 'NEA', 'beta', 'se', 'pval'], inplace=True)

        df = df[df['chr'].between(1, 22)]
        df['chr'] = df['chr'].astype(int)

        df['MLOG10P'] = df['pval'].apply(compute_mlog10p_numeric_output)

        df = df[df['EA'].isin(['A', 'T', 'C', 'G']) & df['NEA'].isin(['A', 'T', 'C', 'G'])]

        df.drop_duplicates(subset=['SNP', 'EA', 'NEA'], inplace=True)

        df['allele_pair'] = df.apply(lambda x: ':'.join(sorted([x['EA'], x['NEA']])), axis=1)
        allele_counts = df.groupby('SNP')['allele_pair'].nunique()
        multiallelic_snps = allele_counts[allele_counts > 1].index
        df = df[~df['SNP'].isin(multiallelic_snps)]
        df.drop(columns=['allele_pair'], inplace=True)

        final_columns = [col for col in OUTPUT_COLUMNS_ORDER if col in df.columns]
        df = df[final_columns]

        df = df.sort_values(by=['chr', 'pos'])

        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        df.to_csv(output_path, sep='\t', index=False, compression='gzip', na_rep='NA')

        logging.info(f"Saved processed file: {output_path}")
        return output_path

    except FileNotFoundError:
        logging.error(f"ERROR: Input file not found: {filepath}")
        return None
    except Exception as e:
        logging.error(f"Error processing file {filename}: {e}", exc_info=True)
        return None


# ======================
# BBJ PrCa GWAS only
# ======================
input_file = "Sumstats/PrCa_BBJ/Original/GCST90269956.h.tsv.gz"
output_file = "Sumstats/PrCa_BBJ/Processed/BBJ_PrCaGWAS_processed.txt.gz"

columns_to_use = [
    "rsid",
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "effect_allele_frequency",
    "beta",
    "standard_error",
    "p_value"
]

dtype_spec = {
    "rsid": str,
    "chromosome": str,
    "base_pair_location": "Int64",
    "effect_allele": str,
    "other_allele": str,
    "effect_allele_frequency": float,
    "beta": float,
    "standard_error": float,
    "p_value": str
}

rename_columns = {
    "rsid": "SNP",
    "chromosome": "chr",
    "base_pair_location": "pos",
    "effect_allele": "EA",
    "other_allele": "NEA",
    "effect_allele_frequency": "EAF",
    "beta": "beta",
    "standard_error": "se",
    "p_value": "pval"
}

process_file(input_file, output_file, columns_to_use, dtype_spec, rename_columns)
