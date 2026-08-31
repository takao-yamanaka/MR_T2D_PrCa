#!/usr/bin/env bash
set -euo pipefail

########################################
# Load LDlink tokens from external file
########################################

TOKENS_FILE="ldlink_tokens.txt"  # path to file listing LDlink tokens (one per line)

if [[ ! -f "$TOKENS_FILE" ]]; then
  echo "ERROR: Token file '$TOKENS_FILE' does not exist." >&2
  exit 1
fi

# Read non-empty lines as tokens
mapfile -t LDLINK_TOKENS < <(grep -v '^[[:space:]]*$' "$TOKENS_FILE")

N_TOKEN=${#LDLINK_TOKENS[@]}
if (( N_TOKEN == 0 )); then
  echo "ERROR: No tokens found in '$TOKENS_FILE'." >&2
  exit 1
fi

echo "Number of LDlink tokens: ${N_TOKEN}"
echo "Step1 MR (metabolome) will use ${N_TOKEN} parallel workers (one per token)."

##################################
# Common paths and input files
##################################

# Step1 MR
Step1MR_IV_file="MR/IVs/EUR_T2DIVs.txt"

# Step2 MR
Step2MR_outcome_file="Sumstats/PrCa/Processed/EUR_PrCaGWAS_processed.txt.gz"

# ======================================
# Extract outcome data for two-step MR  #
# ======================================
# IV data were extracted from the outcome GWAS. If an IV SNP was not present in
# the outcome GWAS, it was replaced with a proxy SNP with r² > 0.8, if available.
# Proxy SNPs were identified using the LDlink API (https://ldlink.nih.gov/).

##################################
# Step1 MR
# - For each cohort separately:
#   * collect all metabolome outcome files
#   * split them into N_TOKEN chunks (round-robin)
#   * launch up to N_TOKEN workers in parallel
#   * each worker:
#       - uses one dedicated LDlink token
#       - processes its own subset of files
#       - writes its own report files and log file
##################################

for cohort in CLSA METSIM; do
  echo "========================================="
  echo "Step1 MR (metabolome) for cohort: ${cohort}"
  echo "========================================="

  output_dir="MediationAnalysis_Metabolome/${cohort}/Step1MR/OutcomeData"
  mkdir -p "$output_dir"

  # Collect all outcome GWAS files for this cohort
  shopt -s nullglob
  files=(/mnt/data1/tyamanaka/${cohort}_Metabolome_Processed/*.txt.gz)
  shopt -u nullglob

  if (( ${#files[@]} == 0 )); then
    echo "WARNING: No outcome files found for cohort '${cohort}'." >&2
    continue
  fi

  echo "Found ${#files[@]} outcome files for cohort ${cohort}."

  # Array to store worker PIDs for this cohort
  pids=()

  for ((i = 0; i < N_TOKEN; i++)); do
    # Build the i-th chunk of files (round-robin split)
    chunk=()
    for ((idx = i; idx < ${#files[@]}; idx += N_TOKEN)); do
      chunk+=( "${files[$idx]}" )
    done

    # Skip if this worker has no files assigned
    if (( ${#chunk[@]} == 0 )); then
      continue
    fi

    LDLINK_TOKEN="${LDLINK_TOKENS[$i]}"

    # Per-worker log file (stdout + stderr)
    log_file="${output_dir}/Step1MR_${cohort}_worker_${i}.log"

    # Per-worker report basenames (Python script will append IV stem etc.)
    failed_basename="iv_failed_snps_worker_${i}"
    no_results_basename="iv_no_results_worker_${i}"

    echo "  Worker $((i+1)) for cohort ${cohort}:"
    echo "    - token index: ${i}"
    echo "    - number of files: ${#chunk[@]}"
    echo "    - log file: ${log_file}"
    echo "    - failed report basename: ${failed_basename}"
    echo "    - no-results report basename: ${no_results_basename}"

    # Run the Python script for this worker's subset of files
    # All stdout and stderr go to the worker-specific log file.
    python IVs_ProxySearch_MultipleOutcome.py \
      --outcome_gwas_files "${chunk[@]}" \
      --iv_file "$Step1MR_IV_file" \
      --output_dir "$output_dir" \
      --failed_snps_report_basename "${failed_basename}" \
      --no_results_report_basename "${no_results_basename}" \
      --ldlink_token "$LDLINK_TOKEN" \
      --population EUR \
      --r2_threshold 0.8 \
      --maf_threshold 0.01 \
      --genome_build grch38 \
      >"${log_file}" 2>&1 &

    pids+=( "$!" )
  done

  # Wait for all workers for this cohort to finish
  echo "Waiting for all Step1 MR (metabolome) workers for cohort ${cohort}..."
  for pid in "${pids[@]}"; do
    wait "$pid"
  done
  echo "Step1 MR (metabolome) completed for cohort ${cohort}."

done



##################################
# Step2 MR (Metabolome -> PrCa)
# - Single core: use only the first token
##################################

for cohort in CLSA METSIM; do
  echo "==============================================="
  echo "Step2 MR (metabolome -> PrCa) for cohort: ${cohort}"
  echo "==============================================="

  output_dir="MediationAnalysis_Metabolome/${cohort}/Step2MR/OutcomeData"
  mkdir -p "$output_dir"

  log_file="${output_dir}/Step2_${cohort}.log"

  python IVs_ProxySearch_MultipleExposure.py \
    --outcome_gwas "$Step2MR_outcome_file" \
    --iv_files "MediationAnalysis_Metabolome/${cohort}/Metabolome_IVs/*" \
    --output_dir "$output_dir" \
    --output_tag PrCa \
    --ldlink_token "$PRIMARY_LDLINK_TOKEN" \
    --population EUR \
    --r2_threshold 0.8 \
    --maf_threshold 0.01 \
    --genome_build grch38 \
    >"${log_file}" 2>&1
done

echo "All metabolome MR steps finished."
