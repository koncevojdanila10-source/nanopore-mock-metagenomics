#!/usr/bin/env bash
###############################################################################
# 01_setup_and_download.sh
#   1) creates the conda environments (tools + R)
#   2) streams the first N_READS reads of each ENA run (no 15 GB download)
#   3) downloads and unpacks the Kraken2/Bracken Standard-8 database
# Every step is skipped if its output already exists, so the script can be
# re-run safely after an interruption.
###############################################################################
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

command -v conda >/dev/null || { echo "conda not found — install Miniforge first (see README)." >&2; exit 1; }
SOLVER=conda; command -v mamba >/dev/null && SOLVER=mamba

# ---------------------------------------------------------------- 1. envs ---
env_exists() { conda env list | awk '{print $1}' | grep -qx "$1"; }
for spec in "$ENV_TOOLS:envs/tools.yml" "$ENV_R:envs/r-stats.yml"; do
  name="${spec%%:*}"; yml="$ROOT/${spec#*:}"
  if env_exists "$name"; then
    log "conda env '$name' already exists — skip"
  else
    log "Creating conda env '$name' from $yml (takes a few minutes once)"
    "$SOLVER" env create -y -n "$name" -f "$yml"
  fi
done

# --------------------------------------------------------------- 2. reads ---
mkdir -p "$READS_DIR"
for s in "${SAMPLES[@]}"; do
  name="${s%%:*}"; acc="${s#*:}"
  out="$READS_DIR/${name}.fastq.gz"
  if [ -s "$out" ]; then log "$out exists — skip"; continue; fi

  log "Querying the ENA Portal API for $acc"
  meta=$(curl -fsS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=sample_title,instrument_model,read_count,base_count,fastq_ftp&format=tsv" \
         | awk 'NR==2')
  [ -n "$meta" ] || { echo "ENA API returned nothing for $acc" >&2; exit 1; }
  # columns: run_accession sample_title instrument_model read_count base_count fastq_ftp
  [ -s "$DATA_DIR/ena_metadata.tsv" ] || \
    printf 'name\trun_accession\tsample_title\tinstrument_model\tread_count\tbase_count\tfastq_ftp\n' > "$DATA_DIR/ena_metadata.tsv"
  grep -q "^${name}"$'\t' "$DATA_DIR/ena_metadata.tsv" || printf '%s\t%s\n' "$name" "$meta" >> "$DATA_DIR/ena_metadata.tsv"
  log "  $(awk -F'\t' '{print "sample: "$2" | instrument: "$3" | reads in full run: "$4}' <<<"$meta")"
  path=$(awk -F'\t' '{print $6}' <<<"$meta" | cut -d';' -f1)
  [ -n "$path" ] || { echo "Could not resolve a FASTQ URL for $acc" >&2; exit 1; }

  # curl | gunzip are cut off by `head` on purpose (SIGPIPE) — that is expected,
  # so the pipeline status is ignored and the result is validated afterwards.
  # A long HTTP stream can drop mid-way, so try up to 3 times.
  got=0
  for attempt in 1 2 3; do
    log "Streaming the first $N_READS reads of $acc -> $out (attempt $attempt/3)"
    set +o pipefail
    curl -fsL "https://${path}" 2>/dev/null | gunzip -c 2>/dev/null | head -n $((N_READS * 4)) | gzip > "$out.tmp"
    set -o pipefail
    got=$(( $(gzip -cd "$out.tmp" | wc -l) / 4 ))
    [ "$got" -ge "$N_READS" ] && break
    echo "  stream stopped after $got reads — retrying in 10 s" >&2
    sleep 10
  done
  if [ "$got" -lt "$N_READS" ]; then
    rm -f "$out.tmp"; echo "Only $got reads received for $acc after 3 attempts — check the connection and re-run." >&2; exit 1
  fi
  mv "$out.tmp" "$out"
done
in_env "$ENV_TOOLS" seqkit stats -a -T "$READS_DIR"/*.fastq.gz | tee "$READS_DIR/read_stats.tsv"

# ------------------------------------------------------------ 3. database ---
mkdir -p "$DB_DIR"
if [ -f "$DB_DIR/hash.k2d" ]; then
  log "Kraken2 database already present in $DB_DIR — skip"
else
  if [ -z "$KRAKEN_DB_URL" ]; then
    log "Asking the S3 listing API for the newest Standard-8 build"
    key=$(curl -fsS "$KRAKEN_DB_BUCKET/?list-type=2&prefix=$KRAKEN_DB_PREFIX" \
          | grep -oE '<Key>[^<]+\.tar\.gz</Key>' | sed 's/<[^>]*>//g' | sort | tail -n 1 || true)
    if [ -n "$key" ]; then KRAKEN_DB_URL="$KRAKEN_DB_BUCKET/$key"
    else KRAKEN_DB_URL="$KRAKEN_DB_FALLBACK"; echo "S3 API unavailable — using pinned build" >&2; fi
  fi
  log "Database: $KRAKEN_DB_URL"
  echo "$KRAKEN_DB_URL" > "$DATA_DIR/kraken_db_version.txt"
  tarball="$DATA_DIR/$(basename "$KRAKEN_DB_URL")"
  avail_gb=$(df -Pk "$DATA_DIR" | awk 'NR==2{print int($4/1024/1024)}')
  [ "$avail_gb" -ge 15 ] || echo "WARNING: only ${avail_gb} GB free; the database needs ~15 GB while unpacking." >&2
  log "Downloading Kraken2 Standard-8 database (~6 GB, resumable)"
  curl -fL -C - -o "$tarball" "$KRAKEN_DB_URL"
  log "Unpacking into $DB_DIR"
  tar -xzf "$tarball" -C "$DB_DIR"
  rm -f "$tarball"
fi
ls "$DB_DIR"/database"${BRACKEN_READ_LEN}"mers.kmer_distrib >/dev/null \
  || { echo "Bracken file for read length $BRACKEN_READ_LEN not found in $DB_DIR" >&2; exit 1; }

log "Step 1 done: environments, reads and database are ready."
