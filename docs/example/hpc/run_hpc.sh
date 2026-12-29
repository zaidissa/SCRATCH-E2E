#!/bin/bash
# =============================================================================
#  SCRATCH-E2E on the HPC: the Nextflow DRIVER job. It submits every task to
#  LSF (or SLURM) itself, so this job only needs 2 CPUs and a long wall time.
#
#  1. Edit the lines under "EDIT THESE".
#  2. LSF:   bsub < docs/example/hpc/run_hpc.sh
#     SLURM: sbatch docs/example/hpc/run_hpc.sh
#  3. Watch: tail -f <OUTDIR>/nextflow_driver.log   (bjobs / squeue -u $USER)
#  Submitting it again resumes from where it stopped (-resume).
#
#  DATA_DIRS may hold Cell Ranger output in either layout, mixed freely:
#    count : <dir>/<library>/outs/{filtered_feature_bc_matrix.h5, metrics_summary.csv,
#            possorted_genome_bam.bam}
#    multi : <dir>/<run>/outs/per_sample_outs/<sample>/{metrics_summary.csv,
#            count/sample_filtered_feature_bc_matrix.h5, count/sample_alignments.bam}
#  Each library or multi sample is linked (symlinks, no copying) into
#  <OUTDIR>/inputs/<sample>/outs/ under the count names the pipeline reads; QC
#  already understands the multi-style long metrics_summary.csv. A sample name
#  found twice stops the run before anything is submitted.
#
#  The sample table is written from the sample names:
#    sample      = e.g. GBM1_MSK1_S6_CSF (QC matches on this)
#    patient_id  = DFCI<n> / JHU<n> / MSK<n> found in the name (Numbat and
#                  inferCNV group by this)
#    timepoint   = S<n> found in the name
#    sample_type = last _-separated token (CSF, ...)
#  Pass your own table instead with EXP_TABLE=/path/to/table.csv.
#
#  Analysis settings are those of Cirro run 73f388c3 (QC -> stratify,
#  glioblastoma, scType, CellBender off, inferCNV per patient + Numbat).
# =============================================================================
#BSUB -J scratch-e2e
#BSUB -q long
#BSUB -W 240:00
#BSUB -n 2
#BSUB -R "rusage[mem=16]"
#BSUB -M 16
#BSUB -o scratch-e2e-driver.%J.out
#BSUB -e scratch-e2e-driver.%J.err
#SBATCH --job-name=scratch-e2e
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=scratch-e2e-driver-%j.out
# #SBATCH --partition=<partition>     # uncomment if your cluster needs one for this job
# #SBATCH --account=<account>

set -euo pipefail

# ---- EDIT THESE (or set them in the environment / a wrapper .lsf file) --------
BUNDLE="${BUNDLE:-/rsrch8/home/genomic_med/sazaidi/Softwares/SCRATCH-E2e/SCRATCH-E2E}"    # output of prepare_offline_bundle.sh
REPO="${REPO:-/rsrch8/home/genomic_med/sazaidi/Softwares/SCRATCH-E2e/SCRATCH-E2E}"      # pipeline clone
# One or more directories, space-separated; count and multi layouts both work.
DATA_DIRS="${DATA_DIRS:-/rsrch8/home/genomic_med/sazaidi/Softwares/SCRATCH-E2e/SCRATCH-E2E/GBM_DATA_Multi}"
OUTDIR="${OUTDIR:-/rsrch8/home/genomic_med/sazaidi/scratch_runs/gbm_csf}"                 # results + work dir
EXECUTOR="${EXECUTOR:-}"          # lsf | slurm | local; empty = detect (bsub on PATH -> lsf)
QUEUE="${QUEUE:-long}"         # queue for ordinary tasks
HIGHMEM_QUEUE="${HIGHMEM_QUEUE:-}"     # queue for tasks asking > 350 GB (Numbat); empty = QUEUE. See: bqueues
ACCOUNT="${ACCOUNT:-}"           # LSF project (-P) / SLURM account, if required
MAX_CPUS="${MAX_CPUS:-20}"          # most cores one task may get (your bsub used 20)
MAX_MEM="${MAX_MEM:-350.GB}"       # most memory one task may get (Numbat asks 720 GB; capped to this)
MAX_TIME="${MAX_TIME:-240.h}"       # longest wall time the queue allows (long = 240 h)
RUN_NUMBAT="${RUN_NUMBAT:-true}"   # false = inferCNV only (no BAMs needed, much faster)
EXCLUDE="${EXCLUDE:-}"             # sample names to leave out, space-separated (e.g. an empty multi sample)
# -------------------------------------------------------------------------------

module load singularity
module load openjdk/17.0.3+7
export NXF_OFFLINE=true
export NXF_HOME="$OUTDIR/.nextflow_home"         # launcher cache, off $HOME
mkdir -p "$OUTDIR"; cd "$OUTDIR"

# ---- link every library into one count-style tree, then write the table -------
STAGE="$OUTDIR/inputs"; rm -rf "$STAGE"; mkdir -p "$STAGE"
declare -A SEEN
link_sample() {  # <sample> <h5> <metrics> <bam or "">
  local s=$1 o="$STAGE/$1/outs"
  if [ -n "${SEEN[$s]:-}" ]; then
    echo "ERROR: sample '$s' found twice:" >&2; echo "  ${SEEN[$s]}" >&2; echo "  $2" >&2
    echo "Keep one copy (remove one directory from DATA_DIRS)." >&2; exit 1
  fi
  SEEN[$s]=$2
  case " $EXCLUDE " in *" $s "*) echo "exclude $s (EXCLUDE)" >&2; return ;; esac
  [ -f "$3" ] || { echo "skip $s: no metrics_summary.csv" >&2; return; }
  mkdir -p "$o"
  ln -s "$2" "$o/filtered_feature_bc_matrix.h5"
  ln -s "$3" "$o/metrics_summary.csv"
  if [ -n "$4" ] && [ -f "$4" ]; then
    ln -s "$4" "$o/possorted_genome_bam.bam"
    if [ -f "$4.bai" ]; then ln -s "$4.bai" "$o/possorted_genome_bam.bam.bai"; fi
  fi
}
shopt -s nullglob
for D in $DATA_DIRS; do
  D=$(readlink -f "$D")
  for h5 in "$D"/*/outs/filtered_feature_bc_matrix.h5; do                      # count
    d=$(dirname "$h5"); link_sample "$(basename "$(dirname "$d")")" "$h5" "$d/metrics_summary.csv" "$d/possorted_genome_bam.bam"
  done
  for h5 in "$D"/*/outs/per_sample_outs/*/count/sample_filtered_feature_bc_matrix.h5; do   # multi
    c=$(dirname "$h5"); sd=$(dirname "$c")
    link_sample "$(basename "$sd")" "$h5" "$sd/metrics_summary.csv" "$c/sample_alignments.bam"
  done
done
shopt -u nullglob
# Drop libraries whose matrix has no cells. Cell Ranger multi writes a 0-barcode
# h5 for a sample that demultiplexing assigned nothing to, and Read10X_h5 cannot
# read it ("Dataspace has to be simple"), which would stop QC. Read with the QC
# image's own hdf5r, the same library QC uses.
QC_SIF="$BUNDLE/sif/$(grep -E "^[[:space:]]*container_qc[[:space:]]*=" "$REPO/conf/containers.config" | awk -F"'" '{print $2}' | sed 's#[:/]#-#g').sif"
if [ "${SKIP_EMPTY_CHECK:-0}" != 1 ] && [ -s "$QC_SIF" ] && command -v singularity >/dev/null; then
  EMPTY=$(singularity exec -B "$STAGE" -B "$(echo "$DATA_DIRS" | tr ' ' '\n' | xargs -n1 readlink -f | paste -sd, -)" "$QC_SIF" Rscript -e '
    for (f in Sys.glob(file.path(commandArgs(TRUE)[1], "*", "outs", "filtered_feature_bc_matrix.h5"))) {
      n <- tryCatch({ h <- hdf5r::H5File$new(f, "r"); x <- h[["matrix/shape"]][][2]; h$close_all(); x }, error = function(e) -1)
      if (n <= 0) cat(basename(dirname(dirname(f))), n, "\n")
    }' "$STAGE" 2>/dev/null || true)
  if [ -n "$EMPTY" ]; then
    while read -r s n; do
      [ -n "$s" ] || continue
      if [ "$n" = "-1" ]; then echo "drop $s: count matrix unreadable" >&2; else echo "drop $s: 0 cells in its count matrix" >&2; fi
      rm -rf "${STAGE:?}/$s"
    done <<< "$EMPTY"
  fi
else
  echo "note: empty-matrix check skipped (no QC image or singularity on this node)" >&2
fi
N=$(ls "$STAGE" | wc -l)
[ "$N" -gt 0 ] || { echo "ERROR: no Cell Ranger libraries found under: $DATA_DIRS" >&2; exit 1; }
echo "Linked $N libraries into $STAGE ($(ls "$STAGE"/*/outs/possorted_genome_bam.bam 2>/dev/null | wc -l) with a BAM)"

if [ -z "${EXP_TABLE:-}" ]; then
  EXP_TABLE="$OUTDIR/exp_table.csv"
  {
    echo "sample,patient_id,timepoint,sample_type"
    for o in "$STAGE"/*/outs; do
      s=$(basename "$(dirname "$o")")
      pid=$(grep -oE '(DFCI|JHU|MSK)[0-9]+' <<<"$s" | head -1 || true)
      tp=$(grep -oE '_S[0-9]+' <<<"$s" | head -1 | tr -d _ || true)
      echo "$s,${pid:-unknown},${tp:-NA},${s##*_}"
    done
  } > "$EXP_TABLE"
fi
echo "Sample table ($EXP_TABLE):"; { command -v column >/dev/null && column -s, -t < "$EXP_TABLE"; } || cat "$EXP_TABLE"
if grep -q ',unknown,' "$EXP_TABLE"; then
  echo "ERROR: some libraries have no patient id in their name; fix $EXP_TABLE and pass EXP_TABLE=..." >&2; exit 1
fi

# The links point into DATA_DIRS; bind those so they resolve inside the images.
BINDS=$(for D in $DATA_DIRS; do readlink -f "$D"; done | paste -sd, -)

# ---- run -----------------------------------------------------------------------
"$BUNDLE/bin/nextflow" run "$REPO" -profile hpc -resume \
    -work-dir "$OUTDIR/work" \
    --hpc_bundle "$BUNDLE" --hpc_bind "$BINDS" \
    ${EXECUTOR:+--hpc_executor "$EXECUTOR"} ${QUEUE:+--hpc_queue "$QUEUE"} \
    ${HIGHMEM_QUEUE:+--hpc_highmem_queue "$HIGHMEM_QUEUE"} ${ACCOUNT:+--hpc_account "$ACCOUNT"} \
    --max_cpus "$MAX_CPUS" --max_memory "$MAX_MEM" --max_time "$MAX_TIME" \
    --outdir "$OUTDIR/results" \
    --project_name gbm_csf \
    --from qc --to stratify \
    --input_gex_matrices_path "$STAGE/*/outs/*" \
    --input_exp_table "$EXP_TABLE" \
    --genome GRCh38 --organism human --modality GEX \
    --tumor_type glioblastoma --annot_primary sctype \
    --qc_thr_estimate_n_cells 300 --qc_thr_mean_reads_per_cells 25000 \
    --qc_thr_median_genes_per_cell 900 --qc_thr_median_umi_per_cell 1000 \
    --qc_thr_n_feature_rna_min 300 --qc_thr_n_feature_rna_max 7500 \
    --qc_thr_percent_mito 25 --qc_thr_n_observed_cells 300 \
    --ambient_method cellbender --skip_cellbender true \
    --skip_infercnv false --cnv_infercnv_scope patient --cnv_infercnv_max_cells_per_group 0 \
    --stratify_infercnv_sd 2 \
    --run_numbat "$RUN_NUMBAT" --cnv_caller_priority numbat \
    --input_bam_path "$STAGE/*/outs/possorted_genome_bam.bam" \
    --numbat_gene_min_frac 0.01 --numbat_min_snp_reads 0 --numbat_retry_min_snp_reads 10 \
    --numbat_min_cpm 2 --numbat_retry_min_cpm 3 \
    --metaprog_nmf_engine python --bc_integration_method all \
    --skip_cellcomm false --skip_tme false --skip_celltypist true \
    --run_tcr false \
    2>&1 | tee -a "$OUTDIR/nextflow_driver.log"
