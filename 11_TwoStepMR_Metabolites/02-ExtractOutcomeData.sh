#!/usr/bin/env bash
# IV data from the outcome GWAS (Step 1: T2D IVs in each of the 1,091 CLSA metabolite GWAS; Step 2: metabolite IVs in the PrCa GWAS).
# An IV missing from the outcome GWAS is replaced by a proxy (LDlink ldproxy, EUR, r2 > 0.8, MAF > 1%, GRCh38).
# One worker per LDlink token: TOKENS_FILE holds one token per line.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."   # repository root

MR_BASE="${MR_BASE:-11_TwoStepMR_Metabolites}"
CLSA_GWAS_DIR="${CLSA_GWAS_DIR:-Sumstats/Metabolome/CLSA/Processed}"
PY="${PY:-python}"
TOKENS_FILE="${TOKENS_FILE:-ldlink_tokens.txt}"
Step1MR_IV_file="01_MR/IVs/EUR_T2DIVs.txt"
Step2MR_outcome_file="Sumstats/PrCa/Processed/EUR_PrCaGWAS_processed.txt.gz"
STEP2_WORKERS="${STEP2_WORKERS:-16}"
ts () { date '+%F %T'; }

mapfile -t LDLINK_TOKENS < <(grep -v '^[[:space:]]*$' "$TOKENS_FILE")
N_TOKEN=${#LDLINK_TOKENS[@]}
(( N_TOKEN > 0 )) || { echo "ERROR: no LDlink tokens in $TOKENS_FILE" >&2; exit 1; }
run_workers () {
  # $1 = label, $2 = number of workers, $3 = function that launches worker i
  local label=$1 n=$2 launcher=$3 pids=() i status=0
  for ((i = 0; i < n; i++)); do
    "$launcher" "$i" "$n" && pids+=("$!") || true
  done
  for pid in "${pids[@]}"; do
    wait "$pid" || status=1
  done
  if (( status != 0 )); then
    echo "ERROR: at least one ${label} worker failed; see its log" >&2
    exit 1
  fi
}

# ------------------------------------------------------------
# Step1 MR (T2D -> metabolite): outcome = each CLSA metabolite GWAS
# ------------------------------------------------------------
step1_dir="${MR_BASE}/Step1MR/OutcomeData"
mkdir -p "$step1_dir"
mapfile -t gcst < <(awk -F'\t' 'NR > 1 {print $1}' "${MR_BASE}/ReferenceData/CLSA_MetaboliteList.tsv")
step1_files=()
for g in "${gcst[@]}"; do step1_files+=("${CLSA_GWAS_DIR}/${g}.txt.gz"); done
(( ${#step1_files[@]} == 1091 )) || { echo "ERROR: expected 1,091 metabolites in the metabolite list, found ${#step1_files[@]}" >&2; exit 1; }
echo "[$(ts)] Step1: ${#step1_files[@]} metabolite GWAS files"

launch_step1 () {
  local i=$1 n=$2 chunk=() idx
  for ((idx = i; idx < ${#step1_files[@]}; idx += n)); do chunk+=("${step1_files[$idx]}"); done
  (( ${#chunk[@]} > 0 )) || return 1
  "$PY" common/IVs_ProxySearch_MultipleOutcome.py \
    --outcome_gwas_files "${chunk[@]}" \
    --iv_file "$Step1MR_IV_file" \
    --output_dir "$step1_dir" \
    --failed_snps_report_basename "iv_failed_snps_worker_${i}" \
    --no_results_report_basename "iv_no_results_worker_${i}" \
    --ldlink_token "${LDLINK_TOKENS[$i]}" \
    --population EUR --r2_threshold 0.8 --maf_threshold 0.01 --genome_build grch38 \
    > "${step1_dir}/Step1MR_CLSA_worker_${i}.log" 2>&1 &
}
n1=$(( N_TOKEN < ${#step1_files[@]} ? N_TOKEN : ${#step1_files[@]} ))
run_workers "Step1" "$n1" launch_step1
echo "[$(ts)] Step1 outcome files: $(ls "$step1_dir"/*_Outcome_withProxy_*.txt 2>/dev/null | wc -l)"

# ------------------------------------------------------------
# Step2 MR (metabolite -> PrCa): outcome = PrCa GWAS
# ------------------------------------------------------------
step2_dir="${MR_BASE}/Step2MR/OutcomeData"
mkdir -p "$step2_dir"
shopt -s nullglob
iv_files=("${MR_BASE}"/IVs/*_IVs.txt)
shopt -u nullglob
(( ${#iv_files[@]} > 0 )) || { echo "ERROR: no IV files in ${MR_BASE}/IVs" >&2; exit 1; }
echo "[$(ts)] Step2: ${#iv_files[@]} IV files"

launch_step2 () {
  local i=$1 n=$2 chunk=() idx
  for ((idx = i; idx < ${#iv_files[@]}; idx += n)); do chunk+=("${iv_files[$idx]}"); done
  (( ${#chunk[@]} > 0 )) || return 1
  "$PY" common/IVs_ProxySearch_MultipleExposure.py \
    --outcome_gwas "$Step2MR_outcome_file" \
    --iv_files "${chunk[@]}" \
    --output_dir "$step2_dir" \
    --output_tag PrCa \
    --ldlink_token "${LDLINK_TOKENS[$i]}" \
    --population EUR --r2_threshold 0.8 --maf_threshold 0.01 --genome_build grch38 \
    > "${step2_dir}/Step2MR_CLSA_worker_${i}.log" 2>&1 &
}
n2=$(( STEP2_WORKERS < N_TOKEN ? STEP2_WORKERS : N_TOKEN ))
n2=$(( n2 < ${#iv_files[@]} ? n2 : ${#iv_files[@]} ))
run_workers "Step2" "$n2" launch_step2
echo "[$(ts)] Step2 outcome files: $(ls "$step2_dir"/PrCa_OutcomeData_withProxy_*.txt 2>/dev/null | wc -l)"
echo "[$(ts)] All outcome data extracted."
