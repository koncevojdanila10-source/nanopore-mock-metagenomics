# shellcheck shell=bash
###############################################################################
# config.sh — every tunable parameter of the pipeline lives here.
# Any value can be overridden from the command line, e.g.:
#     THREADS=8 N_READS=20000 bash run_all.sh
###############################################################################

# Repository root (works no matter where the scripts are called from)
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# --- Samples: "<name>:<ENA run accession>" ----------------------------------
# ZymoBIOMICS mock community sequenced on ONT GridION (Nicholls et al. 2019,
# GigaScience, doi:10.1093/gigascience/giz043):
#   EVEN — 8 bacteria at equal (12 %) genomic-DNA abundance
#   LOG  — the same 8 bacteria at log-distributed abundance (89 % … 0.0001 %)
if [ -z "${SAMPLES+x}" ]; then
  SAMPLES=("EVEN:ERR3152364" "LOG:ERR3152366")
fi

# --- Size of the run (keep it laptop-friendly) -------------------------------
: "${N_READS:=50000}"            # reads streamed from the start of each run
: "${N_REPS:=5}"                 # random sub-samples (technical replicates) per run
: "${SUBSAMPLE_FRACTION:=0.5}"   # fraction of N_READS put in each replicate
: "${THREADS:=4}"

# --- Kraken2 / Bracken database (Standard-8: ~6 GB download, ~8 GB on disk) --
# Empty = ask the S3 listing API for the newest k2_standard_08gb_* build.
# Set it to a full URL to pin a version, e.g.
#   https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20250402.tar.gz
: "${KRAKEN_DB_URL:=}"
KRAKEN_DB_BUCKET="https://genome-idx.s3.amazonaws.com"
KRAKEN_DB_PREFIX="kraken/k2_standard_08gb_"
KRAKEN_DB_FALLBACK="$KRAKEN_DB_BUCKET/kraken/k2_standard_08gb_20250402.tar.gz"
: "${KRAKEN_MMAP:=1}"            # 1 = --memory-mapping (needed on laptops with <= 16 GB RAM)
: "${KRAKEN_CONFIDENCE:=0}"      # Kraken2 confidence threshold (0 = default)
: "${BRACKEN_READ_LEN:=300}"     # longest k-mer distribution shipped with the DB
: "${BRACKEN_LEVEL:=G}"          # G = genus, S = species
: "${BRACKEN_THRESHOLD:=10}"     # minimum reads for a taxon to be re-estimated

# --- Conda environments ------------------------------------------------------
: "${ENV_TOOLS:=nmeta-tools}"
: "${ENV_R:=nmeta-r}"

# --- Paths (all ignored by git) ----------------------------------------------
# DATA_DIR holds the reads and the 8 GB database. Override it to keep big files
# outside a synced folder (OneDrive/Dropbox), e.g. DATA_DIR=/mnt/c/nmeta_data
: "${DATA_DIR:=$ROOT/data}"
READS_DIR="$DATA_DIR/reads"
DB_DIR="$DATA_DIR/kraken_db"
RES_DIR="$ROOT/results"

# Helper: run a command inside a conda env without `conda activate`
in_env() { local env="$1"; shift; conda run -n "$env" --no-capture-output "$@"; }
log()    { printf '\n[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
