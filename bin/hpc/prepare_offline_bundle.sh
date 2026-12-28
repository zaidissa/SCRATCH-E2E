#!/usr/bin/env bash
# =============================================================================
#  SCRATCH-E2E: build everything an air-gapped HPC run needs, in one directory.
#
#  Run it ONCE on a machine that has internet AND Singularity/Apptainer, e.g.
#  the HPC login or data-transfer node, from inside a clone of this repo:
#
#      bin/hpc/prepare_offline_bundle.sh /shared/scratch-bundle
#
#  Then run the pipeline on the compute nodes with no internet:
#
#      export NXF_OFFLINE=true
#      /shared/scratch-bundle/bin/nextflow run . -profile hpc \
#          --hpc_bundle /shared/scratch-bundle  ...
#
#  What lands in <bundle>:
#    sif/                 one .sif per pipeline image. Each also gets a .img
#                         symlink named the way Nextflow looks images up
#                         (repo/name:tag -> repo-name-tag.img), so the `hpc`
#                         profile finds them without pulling anything.
#    refs/nichenet/       NicheNet ligand-target networks (~320 MB, Zenodo)
#    refs/celltypist/     all CellTypist models + models.json (CELLTYPIST_FOLDER)
#    refs/cellranger/refdata/
#                         10x GRCh38 GEX 2024-A + VDJ 7.1.0 references, laid
#                         out the way conf/igenomes.config expects
#    bin/nextflow         self-contained Nextflow launcher (needs Java 17+)
#    MANIFEST.txt         what was fetched, sizes, and the repo commit
#
#  It is resumable: anything already present and valid is skipped, so rerun
#  it after a failure or a dropped connection.
#
#  Space: roughly 90-100 GB of .sif files plus ~25 GB of references, and a
#  temporary area of ~2x the largest image (Numbat, ~45 GB unpacked) while a
#  single image is being converted. The temporary area is <bundle>/tmp unless
#  SINGULARITY_TMPDIR / APPTAINER_TMPDIR is already set. It is cleaned after
#  each image.
#
#  Options:
#    --skip-images            do not build .sif files
#    --skip-refs              do not download NicheNet / CellTypist
#    --skip-cellranger-refs   do not download the 10x references (~11.5 GB)
#    --mouse                  also download the 10x GRCm39 / GRCm38 references
#    --with-scoda             also build scratch-tme-scoda (only for --run_scoda true;
#                             not on Docker Hub, so it must exist in your registry)
#    --only <pattern>         build only images whose name matches (grep -E)
#    --check                  verify an existing bundle; download nothing
#    --dry-run                print what would be done
# =============================================================================
set -euo pipefail

usage() { sed -n '2,48p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

BUNDLE=""; DO_IMAGES=1; DO_REFS=1; DO_CR=1; MOUSE=0; SCODA=0; ONLY=""; CHECK=0; DRY=0
while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help) usage 0 ;;
    --skip-images) DO_IMAGES=0 ;;
    --skip-refs) DO_REFS=0 ;;
    --skip-cellranger-refs) DO_CR=0 ;;
    --mouse) MOUSE=1 ;;
    --with-scoda) SCODA=1 ;;
    --only) ONLY="${2:?--only needs a pattern}"; shift ;;
    --check) CHECK=1 ;;
    --dry-run) DRY=1 ;;
    -*) echo "unknown option: $1" >&2; usage 1 ;;
    *) [ -z "$BUNDLE" ] && BUNDLE="$1" || { echo "unexpected argument: $1" >&2; usage 1; } ;;
  esac; shift
done
[ -n "$BUNDLE" ] || usage 1

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CONTAINERS="$REPO/conf/containers.config"
[ -f "$CONTAINERS" ] || { echo "cannot find $CONTAINERS (run this from the repo)" >&2; exit 1; }

mkdir -p "$BUNDLE"; BUNDLE="$(cd "$BUNDLE" && pwd)"
SIF="$BUNDLE/sif"; REFS="$BUNDLE/refs"; LOG="$BUNDLE/prepare.log"
mkdir -p "$SIF" "$REFS" "$BUNDLE/bin"

NXF_VER="${NXF_VER:-26.04.6}"
CR_BASE=https://cf.10xgenomics.com/supp
CR_GEX_HUMAN=refdata-gex-GRCh38-2024-A
CR_VDJ_HUMAN=refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0
CR_GEX_MOUSE=refdata-gex-GRCm39-2024-A
CR_VDJ_MOUSE=refdata-cellranger-vdj-GRCm38-alts-ensembl-7.0.0

say()  { printf '%s\n' "$*" | tee -a "$LOG"; }
run()  { if [ "$DRY" = 1 ]; then say "  [dry-run] $*"; else "$@"; fi; }
FAILED=()

# ---- container engine -------------------------------------------------------
ENGINE=""
for e in singularity apptainer; do command -v "$e" >/dev/null 2>&1 && { ENGINE=$e; break; }; done
if [ -z "$ENGINE" ] && [ "$DO_IMAGES" = 1 ] && [ "$CHECK" = 0 ] && [ "$DRY" = 0 ]; then
  echo "Neither singularity nor apptainer is on PATH (try: module load singularity)." >&2; exit 1
fi
ENV_PREFIX=$(echo "${ENGINE:-singularity}" | tr a-z A-Z)   # SINGULARITY / APPTAINER

# ---- image list: read from conf/containers.config, the single source of truth
# Every `container_xxx = 'image'` line; duplicates (e.g. nmf_python reuses the
# cell-communication image) collapse to one file.
mapfile -t IMAGES < <(grep -E "^[[:space:]]*container_[a-z_0-9]+[[:space:]]*=[[:space:]]*'[^']+'" "$CONTAINERS" \
                        | awk -F"'" '{print $2}' | sort -u)
# scCODA is opt-in (--run_scoda true) and its image is not published.
[ "$SCODA" = 1 ] || mapfile -t IMAGES < <(printf '%s\n' "${IMAGES[@]}" | grep -v 'tme-scoda')
if [ -n "$ONLY" ]; then mapfile -t IMAGES < <(printf '%s\n' "${IMAGES[@]}" | grep -E "$ONLY" || true); fi

# Nextflow's own lookup name: strip a protocol, then ':' and '/' -> '-', + .img
# (nextflow.container.SingularityCache.simpleName, checked on 26.04.6).
nfname() { local n="${1#*://}"; n="${n//:/-}"; n="${n//\//-}"; printf '%s' "$n"; }

sif_ok() { [ -s "$1" ] && { [ -z "$ENGINE" ] || "$ENGINE" inspect "$1" >/dev/null 2>&1; }; }

say "== SCRATCH-E2E offline bundle -> $BUNDLE  ($(date))"
say "   repo $REPO @ $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo unknown)"
say "   engine ${ENGINE:-none}; ${#IMAGES[@]} images"

# ---- 1. images ---------------------------------------------------------------
if [ "$DO_IMAGES" = 1 ]; then
  export ${ENV_PREFIX}_TMPDIR="${SINGULARITY_TMPDIR:-${APPTAINER_TMPDIR:-$BUNDLE/tmp}}"
  export ${ENV_PREFIX}_CACHEDIR="${SINGULARITY_CACHEDIR:-${APPTAINER_CACHEDIR:-$BUNDLE/tmp/cache}}"
  TMPV="${ENV_PREFIX}_TMPDIR"; CACHEV="${ENV_PREFIX}_CACHEDIR"
  [ "$CHECK" = 1 ] || run mkdir -p "${!TMPV}" "${!CACHEV}"
  for img in "${IMAGES[@]}"; do
    base=$(nfname "$img"); f="$SIF/$base.sif"; link="$SIF/$base.img"
    if sif_ok "$f"; then
      say "  ok      $img"
    elif [ "$CHECK" = 1 ]; then
      say "  MISSING $img  ($f)"; FAILED+=("$img"); continue
    else
      say "  pull    $img -> $(basename "$f")"
      if run "$ENGINE" pull --force --name "$f.partial" "docker://$img" >>"$LOG" 2>&1 \
         && run mv -f "$f.partial" "$f"; then :; else
        say "  FAILED  $img (see $LOG)"; rm -f "$f.partial"; FAILED+=("$img")
      fi
      # Each image is a fresh pull; keep the layer cache from growing to the
      # sum of every image.
      [ "$DRY" = 1 ] || "$ENGINE" cache clean -f >/dev/null 2>&1 || true
    fi
    [ "$CHECK" = 1 ] || [ ! -e "$f" ] || (cd "$SIF" && ln -sfn "$base.sif" "$base.img")
  done
  [ "$CHECK" = 1 ] || [ "$DRY" = 1 ] || rm -rf "$BUNDLE/tmp"
fi

# ---- 2. NicheNet + CellTypist ------------------------------------------------
if [ "$DO_REFS" = 1 ]; then
  NN="$REFS/nichenet"
  if [ "$CHECK" = 1 ]; then
    for r in lr_network_human ligand_target_matrix weighted_networks; do
      [ -s "$NN/$r.rds" ] && ! head -c 24 "$NN/$r.rds" | grep -q git-lfs \
        && say "  ok      nichenet/$r.rds" || { say "  MISSING nichenet/$r.rds"; FAILED+=("nichenet"); }
    done
  else
    say "  fetch   NicheNet networks -> $NN"
    run bash "$REPO/bin/fetch_nichenet_refs.sh" "$NN" >>"$LOG" 2>&1 || { say "  FAILED  NicheNet"; FAILED+=("nichenet"); }
  fi

  CT="$REFS/celltypist"; CTM="$CT/data/models"
  ANN_IMG=$(grep -E "^[[:space:]]*container_annotation[[:space:]]*=" "$CONTAINERS" | awk -F"'" '{print $2}')
  ANN_SIF="$SIF/$(nfname "$ANN_IMG").sif"
  if [ "$CHECK" = 1 ]; then
    n=$(ls "$CTM"/*.pkl 2>/dev/null | wc -l); [ -s "$CTM/models.json" ] && [ "$n" -gt 0 ] \
      && say "  ok      celltypist ($n models)" || { say "  MISSING celltypist models"; FAILED+=("celltypist"); }
  elif [ -s "$CTM/models.json" ] && ls "$CTM"/*.pkl >/dev/null 2>&1; then
    say "  ok      celltypist ($(ls "$CTM"/*.pkl | wc -l) models)"
  elif sif_ok "$ANN_SIF" || [ "$DRY" = 1 ]; then
    # Download with the pipeline's own CellTypist, inside the annotation image,
    # so the on-disk layout is exactly what that version reads back.
    say "  fetch   CellTypist models -> $CT"
    run mkdir -p "$CT"
    if [ "$DRY" = 1 ]; then say "  [dry-run] $ENGINE exec $ANN_SIF python -c 'models.download_models(force_update=True)'"
    else
      env "${ENV_PREFIX}ENV_CELLTYPIST_FOLDER=$CT" "$ENGINE" exec -B "$CT" "$ANN_SIF" \
        python -c "from celltypist import models; models.download_models(force_update=True)" >>"$LOG" 2>&1 \
        || { say "  FAILED  CellTypist (see $LOG)"; FAILED+=("celltypist"); }
    fi
  else
    say "  SKIP    CellTypist: needs the annotation image first ($ANN_SIF)"; FAILED+=("celltypist")
  fi
fi

# ---- 3. Cell Ranger references -----------------------------------------------
fetch_tar() {  # <url-subdir> <name> <dest>
  local url="$CR_BASE/$1/$2.tar.gz" dest="$3"
  if [ -d "$dest/$2" ] && [ -e "$dest/$2/.complete" ]; then say "  ok      $2"; return; fi
  if [ "$CHECK" = 1 ]; then say "  MISSING $2"; FAILED+=("$2"); return; fi
  say "  fetch   $2"
  run mkdir -p "$dest"
  if run curl -fL --retry 5 -C - -o "$dest/$2.tar.gz" "$url" >>"$LOG" 2>&1 \
     && run tar -xzf "$dest/$2.tar.gz" -C "$dest" && run touch "$dest/$2/.complete"; then
    run rm -f "$dest/$2.tar.gz"
  else say "  FAILED  $2 (see $LOG)"; FAILED+=("$2"); fi
}
if [ "$DO_CR" = 1 ]; then
  RD="$REFS/cellranger/refdata"
  fetch_tar cell-exp "$CR_GEX_HUMAN" "$RD"
  fetch_tar cell-vdj "$CR_VDJ_HUMAN" "$RD"
  if [ "$MOUSE" = 1 ]; then
    fetch_tar cell-exp "$CR_GEX_MOUSE" "$RD"
    fetch_tar cell-vdj "$CR_VDJ_MOUSE" "$RD"
  fi
fi

# ---- 4. Nextflow launcher ----------------------------------------------------
NXF="$BUNDLE/bin/nextflow"
if [ -s "$NXF" ]; then say "  ok      nextflow launcher"
elif [ "$CHECK" = 1 ]; then say "  MISSING nextflow launcher"; FAILED+=("nextflow")
else
  say "  fetch   nextflow $NXF_VER (self-contained dist)"
  run curl -fL --retry 5 -o "$NXF" \
      "https://github.com/nextflow-io/nextflow/releases/download/v$NXF_VER/nextflow-$NXF_VER-dist" >>"$LOG" 2>&1 \
    && run chmod +x "$NXF" || { say "  FAILED  nextflow"; FAILED+=("nextflow"); }
fi

# ---- manifest + summary ------------------------------------------------------
if [ "$DRY" = 0 ]; then
  {
    echo "SCRATCH-E2E offline bundle, written $(date)"
    echo "repo commit: $(git -C "$REPO" rev-parse HEAD 2>/dev/null || echo unknown)"
    echo "nextflow:    $NXF_VER"
    echo; echo "images (conf/containers.config -> file):"
    for img in "${IMAGES[@]}"; do b=$(nfname "$img"); printf '  %-50s %s  %s\n' "$img" "$b.sif" "$(du -h "$SIF/$b.sif" 2>/dev/null | cut -f1)"; done
    echo; echo "reference sizes:"; du -sh "$REFS"/* 2>/dev/null | sed 's/^/  /'
  } > "$BUNDLE/MANIFEST.txt"
fi

say ""
if [ ${#FAILED[@]} -eq 0 ]; then
  say "== Bundle complete: $BUNDLE ($(du -sh "$BUNDLE" 2>/dev/null | cut -f1))"
else
  say "== Incomplete. Missing or failed: ${FAILED[*]}"
  say "   Rerun the same command to retry only these."
  if printf '%s\n' "${FAILED[@]}" | grep -q 'tme-scoda'; then
    say "   scratch-tme-scoda is not on Docker Hub; build it from containers/tme/Dockerfile.scoda and push it first."
  fi
fi
say ""
say "Run on the HPC (compute nodes need no internet):"
say "  module load singularity      # or apptainer; Java 17+ also required"
say "  export NXF_OFFLINE=true"
say "  $NXF run <repo> -profile hpc --hpc_bundle $BUNDLE \\"
say "      --hpc_queue <partition> [--hpc_account <account>] --max_memory <largest node RAM, e.g. 750.GB> ..."
[ ${#FAILED[@]} -eq 0 ] || exit 2
