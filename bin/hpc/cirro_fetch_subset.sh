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
mapfile -t FILES < <(cirro list-files --project "$PROJECT" --dataset "$DATASET" 2>/dev/null \
                     | awk 'NF==2 && $1 ~ /\// && $1 ~ ENVIRON["RE"] {print $1"\t"$2}' || true)
[ ${#FILES[@]} -gt 0 ] || { echo "No files matched '$RE' (is the CLI logged in to the right site?)" >&2; exit 1; }

total=0; args=()
for row in "${FILES[@]}"; do p=${row%%$'\t'*}; s=${row##*$'\t'}; total=$((total + s)); args+=(--file "$p"); done
printf "Downloading %d files, %s GB, to %s\n" "${#FILES[@]}" "$(awk -v t="$total" "BEGIN{printf \"%.1f\", t/1e9}")" "$DEST"
cirro download --project "$PROJECT" --dataset "$DATASET" --data-directory "$DEST" "${args[@]}"
echo "Done. Files are under $DEST/ with their Cirro paths."
