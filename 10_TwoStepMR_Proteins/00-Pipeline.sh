#!/usr/bin/env bash
# Two-step MR, plasma proteins (T2D -> protein -> PrCa; UKB-PPP, combined ancestries, 2,940 Olink assays). Requires 01_MR.
#                                                                      [Figure 4, Figure 5A, Supplementary Tables 13 and 14]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."   # repository root
export LC_ALL=C.UTF-8   # UTF-8 collation: sets the SNP order of the harmonised data (Supplementary Tables 3 and 9)
export MR_BASE=10_TwoStepMR_Proteins
export PROTEIN_GWAS_DIR="${PROTEIN_GWAS_DIR:-Sumstats/Proteome/UKBPPP_combined/Processed}"
export GWS_DIR=10_TwoStepMR_Proteins/GWS_SNPs
export PROTEIN_LIST=10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_ProteinList.tsv
export CIS_REGIONS=10_TwoStepMR_Proteins/ReferenceData/UKBPPP_combined_CisRegions.tsv
export TOKENS_FILE="${TOKENS_FILE:-ldlink_tokens.txt}"   # one LDlink token per line
export GWAS_FIXED_N=54219                                # sample size used for every SNP
export PY="${PY:-python}"
RSCRIPT="${RSCRIPT:-Rscript}"
N_CHUNKS="${N_CHUNKS:-24}"
S=10_TwoStepMR_Proteins

status_dir="${MR_BASE}/.pipeline_status"
log_dir="${MR_BASE}/logs"
mkdir -p "$status_dir" "$log_dir"

# Every step leaves a marker in ${MR_BASE}/.pipeline_status, so re-running resumes at the first unfinished step.
step () {
  local name=$1; shift
  if [[ -f "${status_dir}/${name}.done" ]]; then echo "skip ${name} (done)"; return 0; fi
  echo "[$(date '+%F %T')] ${name}"
  if "$@" > "${log_dir}/${name}.log" 2>&1; then
    touch "${status_dir}/${name}.done"
  else
    echo "FAILED ${name}; see ${log_dir}/${name}.log" >&2
    exit 1
  fi
}

# Run an R script in N_CHUNKS parallel parts (Rscript <script> <chunk_index> <n_chunks>)
chunked_R () {
  local script=$1 pids=() i status=0
  for ((i = 0; i < N_CHUNKS; i++)); do
    "$RSCRIPT" "$script" "$i" "$N_CHUNKS" > "${log_dir}/$(basename "$script" .R)_chunk${i}.log" 2>&1 &
    pids+=("$!")
  done
  for pid in "${pids[@]}"; do wait "$pid" || status=1; done
  return $status
}

# 1. Instruments: cis-pQTLs (transcription start site +/- 1 Mb, P < 5e-8, MAF > 1%, MHC removed, LD clumping r2 < 0.001 / 10 Mb, 1000 Genomes EUR)
step 01a_ProteinList     "$PY" "$S/01a-MakeProteinList.py"
step 01b_cisGWS_SNPs     "$PY" -W ignore "$S/01b-SelectIVs_CisGWSSNPs.py"
step 01c_LDclump         chunked_R "$S/01c-SelectIVs_LDclump.R"
# 2. IV data from the outcome GWAS (proxies r2 > 0.8)
step 02a_OutcomeData     bash "$S/02a-ExtractOutcomeData.sh"
step 02b_SampleSize      "$PY" "$S/02b-AddSampleSize.py"
# 3. MR for every protein at each step
step 03_Step1MR          chunked_R "$S/03-Step1MR.R"
step 04_Step1MR_Steiger  chunked_R "$S/04-Step1MR_SteigerFiltering.R"
step 05_Step2MR          chunked_R "$S/05-Step2MR.R"
step 06_Step2MR_Steiger  chunked_R "$S/06-Step2MR_SteigerFiltering.R"
# 4. Summary and two-step MR selection
step 07_Summary          "$RSCRIPT" "$S/07-SummarizeResults.R"
step 08_TwoStepMR        "$RSCRIPT" "$S/08-TwoStepMR.R"
# 5. Colocalisation of the candidate proteins (the log is read by 13_SupplementaryTables for the credible-set counts)
step 09_Colocalization   "$RSCRIPT" "$S/09-Colocalization.R"
