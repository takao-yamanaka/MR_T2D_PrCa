"""
Proxy SNP Finder for Mendelian Randomization (Single-Exposure, Multi-Outcome Version)

This script finds proxy SNPs for a set of IVs across multiple outcome GWAS files by:

1. **Direct matching**
   - For each IV SNP, look up the same rsID in the outcome GWAS.
   - If alleles match (allowing for strand flips), align β and EAF to the IV’s effect allele and record a direct hit.

2. **Proxy discovery**
   - If no direct hit is found, query the LDLink API (using your token) for proxy SNPs.
   - Cache LDLink responses for the duration of the run to avoid repeated API calls.

3. **Proxy matching & selection**
   - Search each proxy in the outcome GWAS.
   - Apply user-defined R² and MAF thresholds to LDLink data.
   - Choose the proxy with highest R² that appears in the outcome GWAS.
   - Align alleles to the IV’s effect allele and flip β/EAF only if needed.

4. **Output generation**
   - **Per Outcome GWAS:**
     Write `<OutcomeStem>_Outcome_withProxy_<IVStem>.txt` containing:
     ```
     SNP, beta.outcome, se.outcome, pval.outcome, eaf.outcome,
     effect_allele.outcome, other_allele.outcome,
     proxy.used, proxy_snp.outcome, proxy_r2.outcome
     ```
   - **Aggregated reports (all outcomes):**
     - Failed SNPs: `<FailedReportBase>_<IVStem>_ALL_OUTCOMES.txt`
       Columns: Outcome_File_Stem, Failed_SNP, Reason
     - “No results” entries: `<NoResultsBase>_<IVStem>_ALL_OUTCOMES.txt`
       One message per outcome file with no harmonized SNPs.
   - **Critical errors:**
     `ERROR_Outcome_<OutcomeStem>_<IVStem>.log` if a pair fails catastrophically.

**Requirements**
- Python ≥3.6, pandas, tqdm
- Internet access & LDLink API token
- Standard library `tempfile` for per-run cache

**Input formats**
- **Outcome GWAS:** TSV (or .gz) with headers for
  `SNP/rsid`, `beta/BETA`, `se/SE`, `pval/P/Pvalue` (or `MLOG10P`),
  `effect_allele/A1/EA`, `other_allele/A2/NEA`, optional `eaf/EAF`.
- **IV file:** TSV (headered or headerless) with first three columns
  `SNP`, `EA`, `NEA`; any additional columns are preserved.

**Example**
```bash
python IVs_ProxySearch_MultipleOutcome.py \
  --outcome_gwas_files data/outcomes/*.gz \
  --iv_file data/my_exposure_ivs.txt \
  --output_dir results/ \
  --population EUR \
  --ldlink_token YOUR_TOKEN \
  --genome_build grch37 \
  --r2_threshold 0.8 \
  --maf_threshold 0.01 \
  --failed_snps_report_basename iv_failed_snps \
  --no_results_report_basename iv_no_results

"""

import pandas as pd
import time
from tqdm import tqdm
import sys
import os
import gzip
import logging
import io
import subprocess
import argparse
import glob
import json
import tempfile # For temporary cache directory

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

def load_outcome_gwas(file_path):
    """
    Load and parse the outcome GWAS summary statistics file.
    It standardizes column names and ensures required columns are present.
    If 'eaf' (effect allele frequency) is missing, it's added as a column of Nones.
    Handles gzipped or plain text files.
    Recognizes various common column header names.
    """
    logging.info(f"Loading outcome GWAS data from {file_path}")

    if file_path.endswith('.gz'):
        with gzip.open(file_path, 'rt') as f:
            header_line = f.readline().strip()
    else:
        with open(file_path, 'r') as f:
            header_line = f.readline().strip()

    if not header_line:
        raise ValueError(f"GWAS file {file_path} has an empty or missing header line.")
    header = header_line.split('\t')

    column_mapping = {
        'SNP': ['SNP', 'rsid'],
        'beta': ['beta', 'BETA', 'Beta', 'effect', 'Effect'],
        'se': ['se', 'SE', 'StdErr', 'standard_error', 'Standard_error'],
        'pval': ['pval', 'P', 'Pvalue', 'P_value', 'p_value'],
        'eaf': ['eaf', 'EAF', 'Freq1', 'frequency', 'effect_allele_frequency'],
        'effect_allele': ['effect_allele', 'A1', 'Allele1', 'EA', 'Allele_1', 'EFFECT_ALLELE'],
        'other_allele': ['other_allele', 'A2', 'Allele2', 'A0', 'NEA', 'Allele_2', 'NON_EFFECT_ALLELE', 'OTHER_ALLELE'],
    }
    actual_columns = {}
    missing_required_columns = []
    for col_standard, alternatives in column_mapping.items():
        found = False
        for alt in alternatives:
            if alt in header:
                actual_columns[col_standard] = alt
                found = True
                break
        if not found and col_standard != 'eaf':
            if col_standard == 'pval' and 'MLOG10P' in header:
                actual_columns[col_standard] = 'MLOG10P'
                found = True
            else:
                missing_required_columns.append(f"{col_standard} (tried: {', '.join(alternatives)})")


    if missing_required_columns:
        raise ValueError(f"Required columns not found in the GWAS file {file_path}: {', '.join(missing_required_columns)}\nAvailable columns: {', '.join(header)}")

    usecols_standard = [c for c in column_mapping.keys() if c in actual_columns]
    usecols_original = [actual_columns[c] for c in usecols_standard]

    try:
        if file_path.endswith('.gz'):
            with gzip.open(file_path, 'rt') as f:
                df = pd.read_csv(f, sep='\t', usecols=usecols_original, dtype=str, comment='#', skip_blank_lines=True)
        else:
            df = pd.read_csv(file_path, sep='\t', usecols=usecols_original, dtype=str, comment='#', skip_blank_lines=True)
    except pd.errors.EmptyDataError:
        raise ValueError(f"GWAS file {file_path} is empty or contains no data after header.")
    except ValueError as e:
        raise ValueError(f"Error parsing GWAS file {file_path} with identified columns. Ensure format is correct. Pandas error: {e}")

    if 'MLOG10P' in df.columns:
        df['MLOG10P'] = pd.to_numeric(df['MLOG10P'], errors='coerce')
        df['pval'] = df['MLOG10P'].apply(
            lambda x: float('nan') if pd.isna(x) else (0.0 if x == float('inf') else 10 ** (-x))
        )
        df.drop(columns=['MLOG10P'], inplace=True)

    df = df.rename(columns={v: k for k, v in actual_columns.items() if k in usecols_standard})
    if 'effect_allele' in df.columns: df['effect_allele'] = df['effect_allele'].str.upper()
    if 'other_allele' in df.columns: df['other_allele'] = df['other_allele'].str.upper()

    if 'eaf' not in df.columns: df['eaf'] = pd.NA
    else: df['eaf'] = pd.to_numeric(df['eaf'], errors='coerce')
    for col in ['beta', 'se', 'pval']:
        if col in df.columns: df[col] = pd.to_numeric(df[col], errors='coerce')
    df = df.dropna(subset=['SNP'])
    logging.info(f"Loaded outcome GWAS data from {file_path}. Shape: {df.shape}")
    return df

def load_iv_data(file_path):
    """
    Load and parse an Instrumental Variable (IV) file.
    It expects 'SNP', 'EA' (Effect Allele), and 'NEA' (Non-Effect Allele) columns.
    Handles files with or without a header line.
    Other columns in the IV file are preserved.
    """
    logging.info(f"Loading IV data from {file_path}")
    try:
        with open(file_path, 'r') as f:
            first_line_content = f.readline()
            if not first_line_content.strip():
                 raise ValueError("IV file is empty or has an empty first line.")
            first_line_cols = first_line_content.strip().split('\t')

        has_header = False
        potential_snp_cols = {'snp', 'rsid', 'variant_id', 'id', 'markername'}
        potential_ea_cols = {'ea', 'effect_allele', 'a1', 'allele1', 'alt', 'effect'}
        potential_nea_cols = {'nea', 'other_allele', 'a2', 'allele2', 'a0', 'ref', 'noneffect_allele'}

        df_peek = pd.read_csv(file_path, sep='\t', nrows=0)
        snp_col_name = next((col for col in df_peek.columns if col.lower() in potential_snp_cols), None)
        ea_col_name = next((col for col in df_peek.columns if col.lower() in potential_ea_cols), None)
        nea_col_name = next((col for col in df_peek.columns if col.lower() in potential_nea_cols), None)

        if snp_col_name and ea_col_name and nea_col_name:
            has_header = True
            df = pd.read_csv(file_path, sep='\t', dtype=str)
            rename_map = {snp_col_name: 'SNP', ea_col_name: 'EA', nea_col_name: 'NEA'}
            df = df.rename(columns=rename_map)
            if not all(core_col in df.columns for core_col in ['SNP', 'EA', 'NEA']):
                raise ValueError("Failed to map inferred header columns to SNP, EA, NEA.")

        if not has_header:
            if len(first_line_cols) < 3:
                raise ValueError(f"IV file without a clearly identifiable header must contain at least 3 columns (SNP, EA, NEA). Found {len(first_line_cols)} in the first line: '{first_line_content.strip()}'")
            logging.info("IV file seems headerless or header not recognized. Assuming SNP, EA, NEA as first three columns, and naming any additional columns 'extra_col_X'.")
            col_names = ['SNP', 'EA', 'NEA'] + [f'extra_col_{i}' for i in range(len(first_line_cols) - 3)]
            df = pd.read_csv(file_path, sep='\t', header=None, names=col_names, dtype=str)

    except pd.errors.EmptyDataError:
        raise ValueError(f"IV file {file_path} is empty or contains no data rows.")
    except Exception as e:
        raise ValueError(f"Error reading IV file {file_path}: {e}")

    if 'SNP' not in df.columns or 'EA' not in df.columns or 'NEA' not in df.columns:
        raise ValueError(f"Required columns (SNP, EA, NEA) not found or inferable in IV file: {file_path}. Found columns: {list(df.columns)}")

    df = df.dropna(subset=['SNP'])
    df['SNP'] = df['SNP'].astype(str)
    df['EA'] = df['EA'].astype(str).str.upper()
    df['NEA'] = df['NEA'].astype(str).str.upper()
    logging.info(f"Loaded IV data. Shape: {df.shape}")
    return df

class LDlinkTokenError(Exception):
    """LDLink rejected the API token (invalid or expired). Every later query would fail too, so the run stops."""


# curl limits, so that a stalled LDLink connection cannot block a worker forever
CURL_CONNECT_TIMEOUT = 30   # seconds
CURL_MAX_TIME = 300         # seconds for one request (dense regions can take a while)
# A transient failure (network error, HTTP 5xx/429, busy server, unreadable reply) is retried with back-off. If all
# retries fail, the failure is cached only for this long, so later outcome/IV files query the SNP again.
TRANSIENT_RECHECK_SECONDS = 1800
_TRANSIENT_HINTS = ("concurrent", "please wait", "too many", "busy", "try again", "timeout", "timed out",
                    "unavailable", "rate limit", "internal server error", "bad gateway", "gateway", "maintenance",
                    "temporarily")
_LD_REQUIRED_COLS = ("RS_Number", "Correlated_Alleles", "R2", "MAF")
_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def build_snp_index(outcome_data):
    """rsID -> row positions in outcome_data (file order). Built once per outcome table, so that an IV or proxy
    lookup does not scan the whole table (~10M rows, ~0.5 s per scan)."""
    return outcome_data.groupby('SNP', sort=False).indices


def _outcome_rows(outcome_data, snp, snp_index=None):
    """Rows of outcome_data for one rsID: the same rows, in the same order, as outcome_data[outcome_data['SNP'] == snp]."""
    if snp_index is None:
        return outcome_data[outcome_data['SNP'] == snp]
    pos = snp_index.get(snp)
    return outcome_data.iloc[pos] if pos is not None else outcome_data.iloc[0:0]


def _is_token_error(msg):
    m = msg.lower()
    return "invalid or expired api token" in m or (
        "token" in m and any(k in m for k in ("invalid", "expired", "blocked", "unauthori", "not registered")))


def _query_ldlink_once(snp, population, ldlink_token, genome_build):
    """
    One LDLink ldproxy request. Returns (kind, payload):
      ("ok", DataFrame)    proxy table with RS_Number, Correlated_Alleles, R2 and MAF
      ("definitive", str)  LDLink answered that there is no LD data for this variant (cached for the run)
      ("transient", str)   network/server problem or unreadable reply (retried)
    Raises LDlinkTokenError if the token is rejected.
    """
    url = (f"https://ldlink.nih.gov/LDlinkRest/ldproxy?var={snp}&pop={population}&r2_d=r2&window=500000"
           f"&genome_build={genome_build}&token={ldlink_token}")
    cmd = ['curl', '-k', '-sS', '--connect-timeout', str(CURL_CONNECT_TIMEOUT), '--max-time', str(CURL_MAX_TIME),
           '-w', '\n__HTTP_STATUS__%{http_code}', '-X', 'GET', url]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=CURL_MAX_TIME + 60)
    except subprocess.TimeoutExpired:
        return "transient", "curl did not finish within the time limit"
    if r.returncode != 0:
        return "transient", f"curl exit code {r.returncode} ({r.stderr.strip()[:200]})"

    body, sep, code = r.stdout.rpartition('\n__HTTP_STATUS__')
    if not sep:
        body, code = r.stdout, ""
    code = code.strip()
    text = body.strip()
    server_error = code.startswith('5') or code == '429'

    # JSON error object, e.g. {"error": "rs123 is not in 1000G reference panel."}
    if text.startswith('{'):
        try:
            obj = json.loads(text)
        except json.JSONDecodeError:
            obj = None
        if isinstance(obj, dict) and 'error' in obj:
            msg = str(obj['error']).strip()
            if _is_token_error(msg):
                raise LDlinkTokenError(msg)
            if server_error or any(k in msg.lower() for k in _TRANSIENT_HINTS):
                return "transient", f"HTTP {code}: {msg}"
            return "definitive", f"error: {msg}"
        return "transient", f"unexpected JSON reply (HTTP {code}): {text[:200]}"

    if not text:
        return "transient", f"empty reply (HTTP {code})"
    if _is_token_error(text[:500]):
        raise LDlinkTokenError(text.splitlines()[0][:300])
    if server_error:
        return "transient", f"HTTP {code}: {text.splitlines()[0][:200]}"

    # Proxy table (tab-separated; header RS_Number ... R2 Correlated_Alleles ...)
    lines = [l for l in body.split('\n')
             if l.strip() and not l.startswith('#') and not l.lower().startswith('query snp:')]
    data = None
    if lines:
        try:
            data = pd.read_csv(io.StringIO('\n'.join(lines)), sep='\t', na_values=['NA', '.', '-'])
        except Exception:
            data = None
    if data is not None and all(c in data.columns for c in _LD_REQUIRED_COLS):
        if data.empty:
            return "definitive", "empty_no_proxies_found"
        return "ok", data
    if (data is not None and 'RS_Number' in data.columns and 'Correlated_Alleles' not in data.columns
            and len(data) == 1 and str(data['RS_Number'].iloc[0]) == snp):
        return "definitive", "empty_no_proxies_query_snp_only"

    # Plain-text message (no table)
    first = text.splitlines()[0][:200]
    low = text.lower()
    if low.startswith('<') or any(k in low for k in _TRANSIENT_HINTS):   # HTML pages come from gateways/proxies
        return "transient", f"HTTP {code}: {first}"
    if len(text) < 300 and any(k in low for k in ("error", "not valid", "not in", "not found", "monoallelic")):
        return "definitive", f"error: LDLink_text_error: {first}"
    return "transient", f"unrecognised reply (HTTP {code}): {first}"


def _fetch_ld_from_api(snp, population, ldlink_token, genome_build="grch38", max_retries=5, initial_delay=10):
    """
    Fetch LD data for one SNP from the LDLink API, retrying transient failures with exponential back-off.
    Returns (result, cacheable): result is a DataFrame (proxy table) or a status/error string; cacheable is False
    for a transient failure that should be tried again later. Raises LDlinkTokenError.
    """
    last = "unknown failure"
    for attempt in range(max_retries):
        kind, payload = _query_ldlink_once(snp, population, ldlink_token, genome_build)
        if kind in ("ok", "definitive"):
            return payload, True
        last = payload
        logging.warning(f"Transient LDLink failure for SNP {snp} (attempt {attempt + 1}/{max_retries}): {payload}")
        if attempt < max_retries - 1:
            time.sleep(initial_delay * (2 ** attempt))
    msg = f"error: transient LDLink failure after {max_retries} attempts: {last}"
    logging.error(f"{msg} (SNP {snp})")
    return msg, False


def get_ld_data_with_cache(snp, population, ldlink_token, genome_build, cache_dir, max_retries=5, initial_delay=10):
    """
    Fetch LD data, using a cache for the current script run (stored in `cache_dir`).
    Proxy tables and definitive "no LD data" answers are reused for the whole run; transient failures only for
    TRANSIENT_RECHECK_SECONDS, after which the SNP is queried again.
    """
    cache_filepath = os.path.join(cache_dir, f"{snp}_{population}_{genome_build}.json")
    if os.path.exists(cache_filepath):
        try:
            with open(cache_filepath, 'r') as f_cache:
                cached_content = json.load(f_cache)
            if "error" in cached_content:
                age = time.time() - cached_content.get("time", 0)
                if not cached_content.get("transient") or age < TRANSIENT_RECHECK_SECONDS:
                    logging.info(f"Cache hit (error/empty) for {snp} ({population}, {genome_build}): {cached_content['error']}")
                    return cached_content['error']
                logging.info(f"Cached transient failure for {snp} is {age / 60:.0f} min old; querying LDLink again.")
            elif "data_json_orient_split" in cached_content:
                df_data = pd.read_json(io.StringIO(cached_content['data_json_orient_split']), orient='split')
                logging.info(f"Cache hit (success) for {snp} ({population}, {genome_build})")
                return df_data
        except Exception as e:
            logging.warning(f"Error reading or parsing cache file {cache_filepath}: {e}. Will fetch from API.")

    logging.info(f"Cache miss for {snp} ({population}, {genome_build}). Fetching from LDLink API.")
    api_result, cacheable = _fetch_ld_from_api(snp, population, ldlink_token, genome_build, max_retries, initial_delay)
    try:
        with open(cache_filepath, 'w') as f_cache:
            if isinstance(api_result, pd.DataFrame):
                json.dump({"data_json_orient_split": api_result.to_json(orient='split')}, f_cache)
            else:
                json.dump({"error": api_result, "transient": not cacheable, "time": time.time()}, f_cache)
    except Exception as e:
        logging.error(f"Error writing cache file {cache_filepath}: {e}")
    return api_result


def find_best_proxy(
    iv_snp_rsid,
    original_iv_ea,
    original_iv_nea,
    outcome_data,
    ld_data_df,
    r2_threshold=0.8,
    maf_threshold=0.01,
    snp_index=None
):
    """
    Identify the best proxy SNP for a given IV SNP based on LDLink data,
    ensuring allele alignment with the original IV alleles.

    Parameters:
    - iv_snp_rsid: str, RSID of the original IV SNP
    - original_iv_ea: str, effect allele of the IV SNP
    - original_iv_nea: str, non-effect allele of the IV SNP
    - outcome_data: pd.DataFrame, outcome GWAS data with columns ['SNP','effect_allele','other_allele','beta','se','pval','eaf']
    - ld_data_df: pd.DataFrame, raw LDLink proxy data with ['RS_Number','Correlated_Alleles','R2','MAF']
    - r2_threshold: float, minimum R² for proxy
    - maf_threshold: float, minimum MAF for proxy

    Returns:
    - pd.Series with proxy info ('SNP','beta','se','pval','eaf','target_a1','target_a2','proxy_a1','proxy_a2','R2'),
      or None if no valid proxy is found.
    """
    # 1) Validate
    required_cols = ['RS_Number','Correlated_Alleles','R2','MAF']
    if not isinstance(ld_data_df, pd.DataFrame) or ld_data_df.empty: return None
    if not all(c in ld_data_df.columns for c in required_cols): return None

    # 2) Exclude original SNP
    ld_proxies = ld_data_df[ld_data_df['RS_Number'] != iv_snp_rsid].copy()
    if ld_proxies.empty: return None

    # 3) Numeric conversion & drop NA
    ld_proxies['R2']  = pd.to_numeric(ld_proxies['R2'], errors='coerce')
    ld_proxies['MAF'] = pd.to_numeric(ld_proxies['MAF'], errors='coerce')
    ld_proxies = ld_proxies.dropna(subset=['R2','MAF'])

    # 4) Threshold filter & sort
    valid_proxies = (ld_proxies
        .query("R2>=@r2_threshold and MAF>=@maf_threshold")
        .sort_values('R2', ascending=False))
    if valid_proxies.empty: return None

    # Iterate candidates, highest R2 first. A candidate is used only if the outcome GWAS has a row for it whose
    # alleles are exactly the two proxy alleles (or their complements, for a non-palindromic proxy reported on the
    # other strand) and whose beta and se are available; otherwise the next candidate is tried. All rows of the
    # rsID are checked, so another allele of a multi-allelic site is never used.
    for _, proxy_row in valid_proxies.iterrows():
        pid = proxy_row['RS_Number']
        # Correlated_Alleles 'A=C,G=T': IV allele A is in phase with proxy allele C, IV allele G with proxy allele T
        try:
            iv_to_proxy = {}
            for pair in str(proxy_row['Correlated_Alleles']).split(','):
                iv_allele, proxy_allele = pair.split('=')
                iv_to_proxy[iv_allele.strip().upper()] = proxy_allele.strip().upper()
        except ValueError:
            continue
        p1, p2 = iv_to_proxy.get(original_iv_ea), iv_to_proxy.get(original_iv_nea)
        if p1 is None or p2 is None or p1 == p2:
            continue
        out_rows = _outcome_rows(outcome_data, pid, snp_index)
        if out_rows.empty:
            continue
        palindromic = _COMPLEMENT.get(p1) == p2
        for _, out in out_rows.iterrows():
            out_ea = str(out['effect_allele']).upper()
            out_oa = str(out['other_allele']).upper()
            if {out_ea, out_oa} == {p1, p2}:
                a1 = p1                    # outcome allele in phase with the IV effect allele
            elif (not palindromic and p1 in _COMPLEMENT and p2 in _COMPLEMENT
                  and {out_ea, out_oa} == {_COMPLEMENT[p1], _COMPLEMENT[p2]}):
                a1 = _COMPLEMENT[p1]       # the same proxy reported on the opposite strand
            else:
                continue                   # different alleles (e.g. another allele of a multi-allelic site)
            b, s = out['beta'], out['se']
            if pd.isna(b) or pd.isna(s):
                continue
            e, p = out.get('eaf', pd.NA), out['pval']
            if a1 != out_ea:               # the outcome effect allele is in phase with the IV non-effect allele
                b = -b
                if pd.notnull(e) and isinstance(e, (int, float)):
                    e = 1 - e
            return pd.Series({
                'SNP': pid,
                'beta': b, 'se': s, 'pval': p, 'eaf': e,
                'target_a1': original_iv_ea, 'target_a2': original_iv_nea,
                'proxy_a1': p1, 'proxy_a2': p2,
                'R2': proxy_row['R2']
            })

    return None


def write_report(content_list, header, output_file_path, report_type_message, iv_file_basename_for_report=None):
    """
    Write a report file: a header line, then one line per item (tuples are tab-separated).
    """
    with open(output_file_path, 'w') as f:
        if iv_file_basename_for_report:
            f.write(f"Report for IV file: {iv_file_basename_for_report}\n")
        f.write(header + "\n")
        if isinstance(content_list, list) and content_list:
            if all(isinstance(item, tuple) for item in content_list):
                for item_tuple in content_list:
                    f.write("\t".join(map(str, item_tuple)) + "\n")
            elif all(isinstance(item, str) for item in content_list):
                 for item_str in content_list:
                    f.write(item_str + "\n")
        elif isinstance(content_list, str):
            f.write(content_list + "\n")
    logging.info(f"{report_type_message} written to {output_file_path}")

def process_iv_file_against_outcome(
    iv_data,
    iv_file_path,
    iv_filename_stem,
    outcome_data,
    outcome_file_path,
    outcome_filename_stem,
    population,
    ldlink_token,
    output_dir,
    genome_build,
    r2_threshold,
    maf_threshold,
    cache_dir
):
    """
    Process a single pre-loaded IV dataset against a single pre-loaded outcome dataset.
    Outputs a harmonized data file specific to this IV-Outcome pair.
    Returns a list of failed SNPs for this pair and a "no results" message if applicable.
    Uses a temporary cache for LDLink API calls within the current run.
    """
    results_for_df = []
    failed_snps_current_pair = []

    total_snps_in_iv = len(iv_data)
    direct_matches_count = 0
    proxies_found_count = 0

    current_processing_desc = f"IV: {iv_filename_stem} vs Outcome: {outcome_filename_stem}"
    snp_index = build_snp_index(outcome_data)  # once per outcome table

    for _, iv_row in tqdm(iv_data.iterrows(), total=total_snps_in_iv, desc=current_processing_desc):
        original_iv_snp_rsid = iv_row['SNP']
        original_iv_ea = iv_row['EA'].upper()
        original_iv_nea = iv_row['NEA'].upper()
        found_data_for_iv_snp = None

        try:
            outcome_direct_matches = _outcome_rows(outcome_data, original_iv_snp_rsid, snp_index)
            if not outcome_direct_matches.empty:
                for _, outcome_row_direct in outcome_direct_matches.iterrows():
                    outcome_ea_direct = str(outcome_row_direct['effect_allele']).upper()
                    outcome_oa_direct = str(outcome_row_direct['other_allele']).upper()
                    if ({original_iv_ea, original_iv_nea} == {outcome_ea_direct, outcome_oa_direct}
                            and pd.notnull(outcome_row_direct['beta']) and pd.notnull(outcome_row_direct['se'])):
                        beta_outcome = outcome_row_direct['beta']
                        eaf_outcome = outcome_row_direct.get('eaf', pd.NA)

                        if original_iv_ea != outcome_ea_direct: # Alleles are flipped
                            if pd.notnull(beta_outcome):
                                beta_outcome = -beta_outcome
                            if pd.notnull(eaf_outcome) and isinstance(eaf_outcome, (int, float)):
                                eaf_outcome = 1 - eaf_outcome
                        # If original_iv_ea == outcome_ea_direct, no change to beta or eaf needed for alignment.

                        found_data_for_iv_snp = {
                            'SNP': original_iv_snp_rsid, 'beta.outcome': beta_outcome,
                            'se.outcome': outcome_row_direct['se'], 'pval.outcome': outcome_row_direct['pval'],
                            'eaf.outcome': eaf_outcome,
                            'effect_allele.outcome': original_iv_ea, 'other_allele.outcome': original_iv_nea,
                            'mr_keep.outcome': True, 'proxy.outcome': False,
                            'target_snp.outcome': original_iv_snp_rsid, 'proxy_snp.outcome': "NA",
                            'target_a1.outcome': original_iv_ea, 'target_a2.outcome': original_iv_nea,
                            'proxy_a1.outcome': "NA", 'proxy_a2.outcome': "NA", 'proxy_r2.outcome': "NA"
                        }
                        direct_matches_count += 1
                        break

            if found_data_for_iv_snp:
                results_for_df.append(found_data_for_iv_snp)
                continue

            time.sleep(0.11)  # pause between LDlink requests
            # Use the caching wrapper for fetching LD data
            ld_data_for_snp = get_ld_data_with_cache(
                original_iv_snp_rsid, population, ldlink_token, genome_build, cache_dir
            )

            if isinstance(ld_data_for_snp, str): # Error or empty status from cache/API
                failed_snps_current_pair.append((original_iv_snp_rsid, ld_data_for_snp))
            elif isinstance(ld_data_for_snp, pd.DataFrame) and not ld_data_for_snp.empty:
                best_proxy_info = find_best_proxy(original_iv_snp_rsid, original_iv_ea, original_iv_nea,outcome_data, ld_data_for_snp, r2_threshold, maf_threshold, snp_index=snp_index)
                if best_proxy_info is not None:
                    proxy_beta = best_proxy_info['beta']
                    proxy_eaf = best_proxy_info.get('eaf', pd.NA)

                    proxies_found_count += 1
                    found_data_for_iv_snp = {
                        'SNP': original_iv_snp_rsid, 'beta.outcome': proxy_beta,
                        'se.outcome': best_proxy_info['se'], 'pval.outcome': best_proxy_info['pval'],
                        'eaf.outcome': proxy_eaf,
                        'effect_allele.outcome': original_iv_ea, 'other_allele.outcome': original_iv_nea,
                        'mr_keep.outcome': True, 'proxy.outcome': True,
                        'target_snp.outcome': original_iv_snp_rsid, 'proxy_snp.outcome': best_proxy_info['SNP'],
                        'target_a1.outcome': original_iv_ea, 'target_a2.outcome': original_iv_nea,
                        'proxy_a1.outcome': best_proxy_info['proxy_a1'], 'proxy_a2.outcome': best_proxy_info['proxy_a2'],
                        'proxy_r2.outcome': best_proxy_info['R2']
                    }
                    results_for_df.append(found_data_for_iv_snp)
                else:
                    failed_snps_current_pair.append((original_iv_snp_rsid, "No valid proxy found (criteria: R2, MAF, in outcome, or allele issues)"))
            else:  # empty proxy table
                reason = "No LD data (e.g., empty DataFrame from LDLink, or query SNP not in LD panel)"
                if isinstance(ld_data_for_snp, str) : reason = ld_data_for_snp
                failed_snps_current_pair.append((original_iv_snp_rsid, reason))

        except LDlinkTokenError:
            raise
        except Exception as e:
            logging.error(f"Runtime error processing IV SNP {original_iv_snp_rsid} for {current_processing_desc}: {str(e)}", exc_info=True)
            failed_snps_current_pair.append((original_iv_snp_rsid, f"Runtime error during processing: {str(e)}"))

    harmonized_output_filepath = os.path.join(output_dir, f"{outcome_filename_stem}_Outcome_withProxy_{iv_filename_stem}.txt")
    no_results_message_for_this_pair = None

    if results_for_df:
        results_df_outcome_part = pd.DataFrame(results_for_df)
        final_harmonized_df = pd.merge(iv_data, results_df_outcome_part, on='SNP', how='inner')

        iv_cols_to_keep = [col for col in iv_data.columns if col not in ['EA', 'NEA']]
        if 'SNP' not in iv_cols_to_keep:
            iv_cols_to_keep = ['SNP'] + iv_cols_to_keep
        else:
            iv_cols_to_keep.remove('SNP')
            iv_cols_to_keep = ['SNP'] + iv_cols_to_keep

        outcome_proxy_cols_ordered = [
            'beta.outcome', 'se.outcome', 'pval.outcome', 'eaf.outcome',
            'effect_allele.outcome', 'other_allele.outcome', 'mr_keep.outcome',
            'proxy.outcome', 'target_snp.outcome', 'proxy_snp.outcome',
            'target_a1.outcome', 'target_a2.outcome', 'proxy_a1.outcome',
            'proxy_a2.outcome', 'proxy_r2.outcome'
        ]

        final_output_columns = iv_cols_to_keep + [col for col in outcome_proxy_cols_ordered if col in final_harmonized_df.columns]

        final_output_columns_unique = []
        for col in final_output_columns:
            if col not in final_output_columns_unique:
                final_output_columns_unique.append(col)

        final_harmonized_df_processed = final_harmonized_df[final_output_columns_unique]

        final_harmonized_df_processed.to_csv(harmonized_output_filepath, sep='\t', index=False, na_rep='NA')
        logging.info(f"Harmonized data for {current_processing_desc} saved to {harmonized_output_filepath}")
    else:
        no_results_message_for_this_pair = (
            f"IV file '{iv_filename_stem}' (path: {iv_file_path}) yielded no results "
            f"(no direct matches or proxies found) against outcome '{outcome_filename_stem}' (path: {outcome_file_path})."
        )
        logging.warning(f"No SNPs or proxies found for {current_processing_desc}. No main output file created for this pair. A 'no results' entry will be added to the aggregated report.")

    snps_failed_count = len(failed_snps_current_pair)
    logging.info(f"Summary for {current_processing_desc}:")
    logging.info(f"  Total IV SNPs processed: {total_snps_in_iv}")
    logging.info(f"  Direct matches found in outcome: {direct_matches_count}")
    logging.info(f"  Proxies found and used: {proxies_found_count}")
    logging.info(f"  SNPs failed (no LD, no proxy, or error): {snps_failed_count}")
    if total_snps_in_iv != (direct_matches_count + proxies_found_count + snps_failed_count):
         logging.warning(f"  SNP count discrepancy for {current_processing_desc}.")
    return failed_snps_current_pair, no_results_message_for_this_pair

def main(args):
    """
    Main function to orchestrate the processing of a single IV file against multiple outcome files.
    Generates harmonized files for each successful IV-Outcome pair and aggregated reports.
    Uses a temporary directory for caching LDLink API results during the run.
    """
    os.makedirs(args.output_dir, exist_ok=True) # Create output directory if it doesn't exist

    all_failed_snps_data_for_aggregated_report = []
    all_no_results_messages_for_aggregated_report = []

    try:
        iv_data_full = load_iv_data(args.iv_file)
    except FileNotFoundError:
        logging.error(f"IV file not found: {args.iv_file}. Exiting.")
        sys.exit(1)
    except ValueError as e:
        logging.error(f"Error loading IV file {args.iv_file}: {e}. Exiting.")
        sys.exit(1)

    outcome_gwas_files_to_process = []
    for pattern in args.outcome_gwas_files:
        expanded_files = glob.glob(pattern)
        if not expanded_files:
            logging.warning(f"No outcome GWAS files found matching pattern: {pattern}")
        outcome_gwas_files_to_process.extend(expanded_files)

    if not outcome_gwas_files_to_process:
        logging.error("No outcome GWAS files found matching the provided patterns. Exiting.")
        sys.exit(1)

    logging.info(f"Found {len(outcome_gwas_files_to_process)} outcome GWAS files to process against IV file: {args.iv_file}")
    iv_filename_stem = os.path.splitext(os.path.basename(args.iv_file))[0]

    # Create a temporary directory for caching LDLink results for this run
    # This directory will be automatically removed when the 'with' block exits
    with tempfile.TemporaryDirectory(prefix="ldlink_cache_", dir=args.output_dir) as temp_cache_dir:
        logging.info(f"Using temporary cache directory for LDLink results: {temp_cache_dir}")

        for outcome_gwas_file_path in outcome_gwas_files_to_process:
            logging.info(f"--- Processing new Outcome GWAS file: {outcome_gwas_file_path} ---")
            outcome_basename = os.path.basename(outcome_gwas_file_path)
            name_part = outcome_basename
            if name_part.lower().endswith(".gz"): name_part = os.path.splitext(name_part)[0]
            common_primary_extensions = ['.gwas', '.summary', '.assoc', '.txt', '.tsv', '.csv', '.out', '.metal', '.ma']
            cleaned_stem = name_part
            for ext in common_primary_extensions:
                if cleaned_stem.lower().endswith(ext):
                    cleaned_stem = os.path.splitext(cleaned_stem)[0]
                    break
            outcome_filename_stem = cleaned_stem
            if not outcome_filename_stem:
                 outcome_filename_stem = os.path.splitext(os.path.basename(outcome_gwas_file_path))[0]

            try:
                outcome_data = load_outcome_gwas(outcome_gwas_file_path)
            except ValueError as e:
                logging.error(f"Error loading outcome GWAS {outcome_gwas_file_path}: {e}. Skipping this outcome.")
                for _, iv_row_load_fail in iv_data_full.iterrows():
                    all_failed_snps_data_for_aggregated_report.append(
                        (outcome_filename_stem, iv_row_load_fail['SNP'], f"Failed to load/parse outcome GWAS: {e}")
                    )
                continue
            except FileNotFoundError:
                logging.error(f"Outcome GWAS file not found: {outcome_gwas_file_path}. Skipping this outcome.")
                for _, iv_row_fnf in iv_data_full.iterrows():
                     all_failed_snps_data_for_aggregated_report.append(
                        (outcome_filename_stem, iv_row_fnf['SNP'], "Outcome GWAS file not found at specified path")
                    )
                continue

            try:
                failed_snps_this_pair, no_results_msg_this_pair = process_iv_file_against_outcome(
                    iv_data=iv_data_full,
                    iv_file_path=args.iv_file,
                    iv_filename_stem=iv_filename_stem,
                    outcome_data=outcome_data,
                    outcome_file_path=outcome_gwas_file_path,
                    outcome_filename_stem=outcome_filename_stem,
                    population=args.population,
                    ldlink_token=args.ldlink_token,
                    output_dir=args.output_dir,
                    genome_build=args.genome_build,
                    r2_threshold=args.r2_threshold,
                    maf_threshold=args.maf_threshold,
                    cache_dir=temp_cache_dir
                )
                if failed_snps_this_pair:
                    for snp_id, reason in failed_snps_this_pair:
                        all_failed_snps_data_for_aggregated_report.append((outcome_filename_stem, snp_id, reason))
                if no_results_msg_this_pair:
                    all_no_results_messages_for_aggregated_report.append(no_results_msg_this_pair)
            except LDlinkTokenError:
                raise
            except Exception as e:
                logging.error(f"Unexpected critical error processing IV file '{args.iv_file}' against outcome '{outcome_gwas_file_path}': {str(e)}. Recording failure.", exc_info=True)
                for _, iv_row_crit_err in iv_data_full.iterrows():
                    all_failed_snps_data_for_aggregated_report.append(
                        (outcome_filename_stem, iv_row_crit_err['SNP'], f"Critical error during processing pair: {str(e)}")
                    )
                error_log_stem = f"ERROR_Outcome_{outcome_filename_stem}_IV_{iv_filename_stem}"
                error_log_path = os.path.join(args.output_dir, f"{error_log_stem}.log")
                with open(error_log_path, 'w') as f_err:
                    f_err.write(f"Critical error during processing of this IV-Outcome pair:\n"
                                f"IV File: {args.iv_file}\nOutcome File: {outcome_gwas_file_path}\n"
                                f"Error: {str(e)}\nTraceback in main log.\n")
                logging.info(f"Error log for this pair written to {error_log_path}")

        logging.info(f"Temporary cache directory {temp_cache_dir} has been removed.")


    if all_failed_snps_data_for_aggregated_report:
        failed_report_base_stem, failed_report_base_ext = os.path.splitext(args.failed_snps_report_basename)
        report_ext = failed_report_base_ext if failed_report_base_ext else '.txt'
        aggregated_failed_snps_filepath = os.path.join(
            args.output_dir,
            f"{failed_report_base_stem}_{iv_filename_stem}_ALL_OUTCOMES{report_ext}"
        )
        write_report(
            content_list=all_failed_snps_data_for_aggregated_report,
            header="Outcome_File_Stem\tFailed_SNP\tReason",
            output_file_path=aggregated_failed_snps_filepath,
            report_type_message="Aggregated failed SNPs report",
            iv_file_basename_for_report=iv_filename_stem
        )
    else:
        logging.info(f"No SNPs failed proxy finding for IV file {iv_filename_stem} across all outcomes.")

    if all_no_results_messages_for_aggregated_report:
        no_results_base_stem, no_results_base_ext = os.path.splitext(args.no_results_report_basename)
        report_ext = no_results_base_ext if no_results_base_ext else '.txt'
        aggregated_no_results_filepath = os.path.join(
            args.output_dir,
            f"{no_results_base_stem}_{iv_filename_stem}_ALL_OUTCOMES{report_ext}"
        )
        write_report(
            content_list=all_no_results_messages_for_aggregated_report,
            header="No_Results_Messages_Aggregated (IV_File vs Outcome_File pairs yielding no results)",
            output_file_path=aggregated_no_results_filepath,
            report_type_message="Aggregated 'no results' report",
            iv_file_basename_for_report=iv_filename_stem
        )
    else:
        logging.info(f"All IV-Outcome pairs yielded some results for IV file {iv_filename_stem}.")
    logging.info("Script finished processing all specified outcome files.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Proxy SNP Finder for MR (Multi-Outcome, Aggregated Reports) using LDLink API.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument('--outcome_gwas_files', type=str, nargs='+', required=True,
                        help="Paths or glob patterns for outcome GWAS summary statistics files (.gz compressed allowed).")
    parser.add_argument('--iv_file', type=str, required=True,
                        help="Path to the single IV file (tab-separated, with SNP, EA, NEA columns).")
    parser.add_argument('--output_dir', type=str, required=True,
                        help="Directory to save output files.")
    parser.add_argument('--failed_snps_report_basename', type=str, default="failed_snps_report",
                        help="Base name for the AGGREGATED failed SNPs report.\nFilename: [basename]_[IVStem]_ALL_OUTCOMES.txt. Default: failed_snps_report")
    parser.add_argument('--no_results_report_basename', type=str, default="no_results_report",
                        help="Base name for the AGGREGATED 'no results' report.\nFilename: [basename]_[IVStem]_ALL_OUTCOMES.txt. Default: no_results_report")
    parser.add_argument('--population', type=str, required=True,
                        help="Population code for LDLink API (e.g., EUR, ASN, ALL). See LDLink docs.")
    parser.add_argument('--ldlink_token', type=str, required=True,
                        help="LDLink API access token. Register at https://ldlink.nih.gov/?tab=apiaccess.")
    parser.add_argument('--genome_build', type=str, default="grch38",
                        choices=["grch37", "grch38", "grch38_high_coverage"],
                        help="Genome build for LD calculations (default: grch38). Match your data.")
    parser.add_argument('--r2_threshold', type=float, default=0.8,
                        help="Minimum R² for a valid proxy (default: 0.8).")
    parser.add_argument('--maf_threshold', type=float, default=0.01,
                        help="Minimum MAF for proxy SNPs from LDLink (default: 0.01).")
    args = parser.parse_args()
    try:
        main(args)
    except LDlinkTokenError as e:
        logging.error(f"LDLink token error (Invalid or expired API token): {e} -- stopping. "
                      "Renew the token at https://ldlink.nih.gov/?tab=apiaccess and run again.")
        sys.exit(3)
