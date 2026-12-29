#!/bin/bash
# =============================================================================
#  SCRATCH-E2E on the HPC: the Nextflow DRIVER job. It submits every task to
#  SLURM itself, so this job only needs 2 CPUs and a long wall time.
#
#  1. Edit the five lines under "EDIT THESE".
#  2. sbatch docs/example/hpc/run_hpc.sbatch
#  3. Watch: tail -f <OUTDIR>/nextflow_driver.log  (or squeue -u $USER)
#  Rerunning the same sbatch resumes from where it stopped (-resume).
#
#  The sample table is written from the folder names under DATA, one row per
#  <library>/outs/ that holds filtered_feature_bc_matrix.h5 + metrics_summary.csv:
#    sample      = folder name, e.g. GBM1_DFCI5_S3_CSF (QC matches on this)
#    patient_id  = DFCI<n> / JHU<n> / MSK<n> found in the name (Numbat and
#                  inferCNV group by this)
#    timepoint   = S<n> found in the name
#    sample_type = last _-separated token (CSF, ...)
#  Pass your own table instead with EXP_TABLE=/path/to/table.csv.
#
#  Analysis settings are those of Cirro run 73f388c3 (QC -> stratify,
#  glioblastoma, scType, CellBender off, inferCNV per patient + Numbat).
# =============================================================================
#SBATCH --job-name=scratch-e2e
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=scratch-e2e-driver-%j.out
# #SBATCH --partition=<partition>     # uncomment if your cluster needs one for this job
# #SBATCH --account=<account>

set -euo pipefail

# ---- EDIT THESE ---------------------------------------------------------------
BUNDLE=/rsrch8/home/genomic_med/sazaidi/Softwares/SCRATCH-E2e/SCRATCH-E2E    # output of prepare_offline_bundle.sh
REPO=/rsrch8/home/genomic_med/sazaidi/Softwares/SCRATCH-E2e/SCRATCH-E2E      # pipeline clone
DATA=/rsrch8/home/genomic_med/sazaidi/Softwares/SCRATCH-E2e/SCRATCH-E2E/GBM_DATA   # holds <library>/outs/
OUTDIR=/rsrch8/home/genomic_med/sazaidi/scratch_runs/gbm_csf                 # results + work dir
QUEUE=""          # SLURM partition for the tasks (empty = cluster default)
ACCOUNT=""        # SLURM account, if required
MAX_CPUS=28       # largest node: cores
MAX_MEM=180.GB    # largest node: memory  (Numbat asks 720 GB; it is capped to this)
MAX_TIME=72.h     # longest wall time a partition allows
RUN_NUMBAT=true   # false = inferCNV only (no BAMs needed, much faster)
# -------------------------------------------------------------------------------

module load singularity
module load openjdk/17.0.3+7
export NXF_OFFLINE=true
export NXF_HOME="$OUTDIR/.nextflow_home"         # launcher cache, off $HOME
mkdir -p "$OUTDIR"; cd "$OUTDIR"

# ---- sample table from the folder names --------------------------------------
if [ -z "${EXP_TABLE:-}" ]; then
  EXP_TABLE="$OUTDIR/exp_table.csv"
  {
    echo "sample,patient_id,timepoint,sample_type"
    for h5 in "$DATA"/*/outs/filtered_feature_bc_matrix.h5; do
      d=$(dirname "$h5"); s=$(basename "$(dirname "$d")")
      [ -f "$d/metrics_summary.csv" ] || { echo "skip $s: no metrics_summary.csv" >&2; continue; }
      pid=$(grep -oE '(DFCI|JHU|MSK)[0-9]+' <<<"$s" | head -1 || true)
      tp=$(grep -oE '_S[0-9]+' <<<"$s" | head -1 | tr -d _ || true)
      st=${s##*_}
      echo "$s,${pid:-unknown},${tp:-NA},$st"
    done
  } > "$EXP_TABLE"
fi
echo "Sample table ($EXP_TABLE):"; column -s, -t < "$EXP_TABLE"
if grep -q ',unknown,' "$EXP_TABLE"; then
  echo "ERROR: some libraries have no patient id in their name; fix $EXP_TABLE and pass EXP_TABLE=..." >&2; exit 1
fi

# ---- run -----------------------------------------------------------------------
"$BUNDLE/bin/nextflow" run "$REPO" -profile hpc -resume \
    -work-dir "$OUTDIR/work" \
    --hpc_bundle "$BUNDLE" \
    ${QUEUE:+--hpc_queue "$QUEUE"} ${ACCOUNT:+--hpc_account "$ACCOUNT"} \
    --max_cpus "$MAX_CPUS" --max_memory "$MAX_MEM" --max_time "$MAX_TIME" \
    --outdir "$OUTDIR/results" \
    --project_name gbm_csf \
    --from qc --to stratify \
    --input_gex_matrices_path "$DATA/*/outs/*" \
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
    --input_bam_path "$DATA/*/outs/possorted_genome_bam.bam" \
    --numbat_gene_min_frac 0.01 --numbat_min_snp_reads 0 --numbat_retry_min_snp_reads 10 \
    --numbat_min_cpm 2 --numbat_retry_min_cpm 3 \
    --metaprog_nmf_engine python --bc_integration_method all \
    --skip_cellcomm false --skip_tme false --skip_celltypist true \
    --run_tcr false \
    2>&1 | tee -a "$OUTDIR/nextflow_driver.log"
