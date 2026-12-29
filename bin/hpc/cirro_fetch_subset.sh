#!/usr/bin/env bash
# Download only the files of a Cirro dataset whose path matches a pattern.
#
#   bin/hpc/cirro_fetch_subset.sh <project-id> <dataset-id> <dest-dir> [regex]
#
# The default regex takes what is needed to continue a SCRATCH-E2E run after
# annotation, about 29 GB for the 106-library GBM run: the annotated object,
# the BPCells count store it points to, the CNV tables and the finished Numbat
# results. It skips inferCNV's intermediate *.infercnv_obj files (~120 GB),
# which nothing downstream reads.
#
# Needs the Cirro CLI pointed at your organisation's site, e.g. in
# ~/.cirro/config.ini:   [General]  base_url = breakthroughcancer.cirro.bio
set -euo pipefail
PROJECT="${1:?project id}"; DATASET="${2:?dataset id}"; DEST="${3:?destination dir}"
RE="${4:-/annotation/data/[^/]*sctype_agg_annotation_object\.RDS$|/qc/data/bpcells_counts/|/cnv/data/|/cnv/numbat/|/annotation/data/[^/]*\.csv$}"

mkdir -p "$DEST"
# Match the regex against the PATH column only, so `$` anchors work.
export RE
LISTING="$DEST/.cirro_listing.txt"
# Keep the CLI's own output: if it asks you to log in, or errors, you see it.
# PYTHONUNBUFFERED: piped Python output is otherwise held back, hiding the login link.
echo "Listing the dataset's files (up to a minute; a login link appears here if needed)..." >&2
PYTHONUNBUFFERED=1 cirro list-files --project "$PROJECT" --dataset "$DATASET" 2>&1 | tee "$LISTING" \
  | grep --line-buffered -iE 'authorize|user_code|sign in|log in|error|denied|not found' >&2 || true
FILES=(); while IFS= read -r row; do FILES+=("$row"); done < <(awk 'NF==2 && $1 ~ /\// && $2 ~ /^[0-9]+$/ && $1 ~ ENVIRON["RE"] {print $1"\t"$2}' "$LISTING" || true)   # no mapfile: macOS bash 3
if [ ${#FILES[@]} -eq 0 ]; then
  echo "No files matched. First lines of what 'cirro list-files' returned ($LISTING):" >&2
  head -15 "$LISTING" >&2
  exit 1
fi

# Resumable: each pass downloads only files that are missing or the wrong size,
# a few at a time (THREADS, default 2; a site proxy may drop many parallel
# connections), and the whole thing repeats up to PASSES times.
THREADS="${THREADS:-2}"; PASSES="${PASSES:-20}"
localsize() { for f in "$DEST/$1" "$DEST/data/$1"; do [ -f "$f" ] && { stat -c %s "$f" 2>/dev/null || stat -f %z "$f"; return; }; done; echo -1; }
grand=0; for row in "${FILES[@]}"; do grand=$((grand + ${row##*$'\t'})); done
printf "Selected %d files, %s GB, for %s\n" "${#FILES[@]}" "$(awk -v t="$grand" 'BEGIN{printf "%.1f", t/1e9}')" "$DEST"
for pass in $(seq 1 "$PASSES"); do
  total=0; args=()
  for row in "${FILES[@]}"; do
    p=${row%%$'\t'*}; s=${row##*$'\t'}
    [ "$(localsize "$p")" = "$s" ] && continue
    total=$((total + s)); args+=(--file "$p")
  done
  n=$(( ${#args[@]} / 2 ))
  [ "$n" -eq 0 ] && { echo "Done: all ${#FILES[@]} files are under $DEST/ with their Cirro paths."; exit 0; }
  printf "Pass %d: downloading %d files, %s GB, %s at a time\n" "$pass" "$n" "$(awk -v t="$total" 'BEGIN{printf "%.1f", t/1e9}')" "$THREADS"
  cirro download --project "$PROJECT" --dataset "$DATASET" --data-directory "$DEST" --threads "$THREADS" "${args[@]}" 2>&1 \
    | grep -vE '^\s+File |^\s+\^|^Traceback|^\s+(sys\.exit|return|rv =|run\(|self\.|cirro\.|_run_|raise )' || true
  sleep 10
done
echo "Still incomplete after $PASSES passes. Rerun the same command to continue." >&2; exit 1
