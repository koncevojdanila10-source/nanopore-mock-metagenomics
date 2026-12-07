#!/usr/bin/env bash
###############################################################################
# 02_run_analysis.sh
#   1) read QC with NanoPlot
#   2) N_REPS random sub-samples per run (seqkit sample, different seeds)
#   3) taxonomic classification with Kraken2
#   4) abundance re-estimation at genus level with Bracken
#   5) one long table: sample / group / replicate / genus / reads
###############################################################################
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

[ -f "$DB_DIR/hash.k2d" ] || { echo "No Kraken2 database — run 01_setup_and_download.sh first." >&2; exit 1; }
mkdir -p "$RES_DIR"/{qc,subsamples,kraken,bracken}

MMAP=(); [ "$KRAKEN_MMAP" = "1" ] && MMAP=(--memory-mapping)

for s in "${SAMPLES[@]}"; do
  name="${s%%:*}"
  reads="$READS_DIR/${name}.fastq.gz"
  [ -s "$reads" ] || { echo "Missing $reads" >&2; exit 1; }

  # ----------------------------------------------------------- 1. QC -------
  if [ -s "$RES_DIR/qc/$name/NanoStats.txt" ]; then
    log "NanoPlot for $name exists — skip"
  else
    log "NanoPlot QC: $name"
    in_env "$ENV_TOOLS" NanoPlot --fastq "$reads" -t "$THREADS" -o "$RES_DIR/qc/$name" \
      --N50 --title "$name" >/dev/null 2>&1 \
      || in_env "$ENV_TOOLS" NanoPlot --fastq "$reads" -t "$THREADS" -o "$RES_DIR/qc/$name" --N50
  fi

  for r in $(seq 1 "$N_REPS"); do
    id="${name}_r${r}"
    [ -s "$RES_DIR/bracken/$id.bracken" ] && { log "$id already classified — skip"; continue; }

    # ------------------------------------------------- 2. sub-sample -------
    sub="$RES_DIR/subsamples/$id.fastq.gz"
    in_env "$ENV_TOOLS" seqkit sample -p "$SUBSAMPLE_FRACTION" -s "$r" "$reads" -o "$sub" 2>/dev/null

    # ------------------------------------------------- 3. Kraken2 ----------
    log "Kraken2: $id"
    in_env "$ENV_TOOLS" kraken2 --db "$DB_DIR" --threads "$THREADS" "${MMAP[@]}" \
      --confidence "$KRAKEN_CONFIDENCE" --gzip-compressed \
      --output /dev/null --report "$RES_DIR/kraken/$id.report" "$sub"

    # ------------------------------------------------- 4. Bracken ----------
    in_env "$ENV_TOOLS" bracken -d "$DB_DIR" -i "$RES_DIR/kraken/$id.report" \
      -o "$RES_DIR/bracken/$id.bracken" -r "$BRACKEN_READ_LEN" \
      -l "$BRACKEN_LEVEL" -t "$BRACKEN_THRESHOLD" >/dev/null

    rm -f "$sub"   # sub-samples are cheap to regenerate; save disk space
  done
done

# ------------------------------------------------------- 5. merge tables ---
log "Merging Bracken outputs"
long="$RES_DIR/genus_counts_long.tsv"
printf 'sample\tgroup\treplicate\tgenus\treads\n' > "$long"
rate="$RES_DIR/classification_rate.tsv"
printf 'sample\tgroup\ttotal_reads\tclassified_reads\tclassified_pct\n' > "$rate"

for f in "$RES_DIR"/bracken/*.bracken; do
  id="$(basename "$f" .bracken)"; grp="${id%_r*}"; rep="${id##*_r}"
  # Bracken columns: name taxid level kraken_reads added_reads new_est_reads fraction
  awk -F'\t' -v s="$id" -v g="$grp" -v r="$rep" 'NR>1{print s"\t"g"\t"r"\t"$1"\t"$6}' "$f" >> "$long"
  # Kraken2 report: rank code U = unclassified, R = root (all classified reads)
  awk -F'\t' -v s="$id" -v g="$grp" '
      $4=="U"{u=$2} $4=="R"{c=$2}
      END{t=u+c; printf "%s\t%s\t%d\t%d\t%.2f\n", s, g, t, c, (t>0?100*c/t:0)}' \
      "$RES_DIR/kraken/$id.report" >> "$rate"
done

column -t -s $'\t' "$rate"
log "Step 2 done: $long"
