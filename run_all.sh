#!/usr/bin/env bash
# Run the whole pipeline end-to-end and keep a log.  Usage:  bash run_all.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ./config.sh
mkdir -p logs
LOG="logs/run_$(date +%Y%m%d_%H%M%S).log"
{
  start=$(date +%s)
  bash scripts/01_setup_and_download.sh
  bash scripts/02_run_analysis.sh
  log "Step 3: statistics in R"
  in_env "$ENV_R" Rscript scripts/03_statistics.R "$RES_DIR" resources/zymo_expected.tsv
  bash scripts/summarize_results.sh
  log "Finished in $(( ($(date +%s) - start) / 60 )) min"
} 2>&1 | tee "$LOG"
