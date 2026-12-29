# Running SCRATCH-E2E on an air-gapped HPC (LSF or SLURM, with Singularity)

The compute nodes need no internet. Everything the pipeline would otherwise pull at run time is gathered once into a single **bundle directory**: container images as `.sif` files, reference data, and a Nextflow launcher. The `hpc` profile then points the pipeline at that bundle.

## 1. Build the bundle (once, on a node WITH internet)

Use a login or data-transfer node that can reach Docker Hub, gcr.io, 10x Genomics, Zenodo, the CellTypist server and GitHub, and that has `singularity` (or `apptainer`).

```bash
git clone https://github.com/zaidissa/SCRATCH-E2E.git
cd SCRATCH-E2E
module load singularity                     # whatever your site calls it
bin/hpc/prepare_offline_bundle.sh /shared/project/scratch-bundle
```

What it writes:

| Path in the bundle | What | Size |
|---|---|---|
| `sif/*.sif` | all 16 images listed in `conf/containers.config`, each with a `.img` link under the name Nextflow looks up | ~90-100 GB (Numbat alone ~21 GB: it carries the 1000G phasing panel) |
| `refs/cellranger/refdata/` | 10x GRCh38 GEX 2024-A + VDJ 7.1.0 (add `--mouse` for GRCm39/GRCm38) | ~20 GB unpacked |
| `refs/nichenet/` | NicheNet v2 networks (Zenodo 7074291) | ~320 MB |
| `refs/celltypist/` | every CellTypist model + `models.json` | < 1 GB |
| `bin/nextflow` | self-contained Nextflow 26.04.6 launcher | 42 MB |
| `MANIFEST.txt`, `prepare.log` | what was fetched, the repo commit, and the full log | |

Notes:
- **Temporary space.** Converting an image needs about twice its unpacked size; Numbat is about 45 GB unpacked. The default temporary area is `<bundle>/tmp`, cleaned after each image. Point `SINGULARITY_TMPDIR` somewhere larger if needed.
- **Resumable.** Anything already present is skipped. Rerun the same command after a failure.
- **Check a bundle** without downloading anything: `bin/hpc/prepare_offline_bundle.sh <bundle> --check`.
- **Some sites forbid long jobs on login nodes.** You can build in parts, e.g. `--only numbat`, or `--skip-images` and then `--skip-refs --skip-cellranger-refs`.
- **Images are unchanged.** They are the same images Cirro uses, converted from Docker Hub. `scratch-tme-scoda` is skipped unless you pass `--with-scoda`; it is only used with `--run_scoda true` and is not published.

## 2. Run (on the cluster, no internet)

You need Java 17 or newer and Singularity 3.6 or newer (for `--env`) on the node where Nextflow runs.

```bash
module load singularity java
export NXF_OFFLINE=true
B=/shared/project/scratch-bundle

$B/bin/nextflow run /path/to/SCRATCH-E2E -profile hpc \
    --hpc_bundle $B \
    --hpc_queue  <partition>  --hpc_account <account> \
    --max_cpus 64 --max_memory 750.GB --max_time 168.h \
    -params-file my_run.yml -resume
```

Run the Nextflow driver itself as a long, small job (2 CPUs, 8 GB, for the full wall time), e.g. `bsub`/`sbatch` of `docs/example/hpc/run_hpc.sh`, or in `tmux` on a node where long processes are allowed. It submits every task to the scheduler.

| `hpc` profile parameter | Default | Meaning |
|---|---|---|
| `--hpc_bundle` | required | the bundle directory |
| `--hpc_executor` | detected | `lsf`, `slurm` or `local`. It is detected from `bsub`/`sbatch` on PATH. `local` runs every task inside the current job, like one big bsub. |
| `--hpc_queue` | cluster default | LSF queue (`-q`) / SLURM partition (`-p`) |
| `--hpc_highmem_queue` | none | queue for tasks asking more than `--hpc_highmem_above` (350.GB); in practice, Numbat |
| `--hpc_account` | none | LSF project (`-P`) / SLURM account (`-A`) |
| `--hpc_cluster_options` | `''` | extra `bsub`/`sbatch` flags |
| `--hpc_queue_size` | 50 | max jobs queued at once |
| `--max_cpus` / `--max_memory` / `--max_time` | 32 / 500.GB / 72.h | **set to your largest node and longest partition**. Every request is clamped to these, including Numbat's 720 GB. |

The profile also sets, each overridable on the command line:
- `--nichenet_assets_dir`, `--igenomes_base` and `CELLTYPIST_FOLDER` point into the bundle.
- `--nichenet_fetch_refs` is false and `--annot_celltypist_update` is false, so nothing tries the internet.
- Image pulls time out after 1 minute, so a missing image fails fast instead of hanging.

### Or use the ready driver script

`docs/example/hpc/run_hpc.sh` runs the steps above as one job, with headers for both schedulers. Edit its "EDIT THESE" block, then submit it with `bsub < docs/example/hpc/run_hpc.sh` (LSF) or `sbatch docs/example/hpc/run_hpc.sh` (SLURM).

What it does:
- accepts Cell Ranger output in either layout, `count` (`<lib>/outs/`) or `multi` (`<run>/outs/per_sample_outs/<sample>/`)
- links every sample into one standard tree without copying
- writes the sample table from the sample names
- binds the data directories
- runs QC to stratify with the GBM settings

Submitting it again resumes.

**LSF memory.** Nextflow writes `-M <n>MB` and `rusage[mem=<n>MB]` with explicit units, so a cluster whose default unit is GB needs no change. It reads `$LSF_ENVDIR/lsf.conf` (`LSB_JOB_MEMLIMIT`, `RESOURCE_RESERVE_PER_TASK`) to decide whether limits are per job or per core; LSF sets `LSF_ENVDIR` on its hosts.

## 3. What has to come with you (not in the bundle)

The bundle carries software and public references only. Your data must also be on the cluster:
- the samplesheet, or the Cell Ranger `outs/` directories when starting `--from qc`
- the metadata table
- the **BAMs** if Numbat runs, since its pileup reads them
- any germline VCFs and an Azimuth reference object, if used

A run that was cached on Cirro cannot be resumed here: the work directory lives in Cirro's S3. The first HPC run starts from your chosen `--from` stage.

## 4. If a task fails at start with a pull or "image not found" error

That image is missing from `<bundle>/sif`. Run `prepare_offline_bundle.sh <bundle> --check` on the internet-connected node, then rerun the build. If you changed an image with `--container_<stage>`, the bundle must hold that image too: build it with `--only '<name>'` after editing `conf/containers.config`, or pull it yourself to `<bundle>/sif/<repo>-<name>-<tag>.sif` plus the matching `.img` link.
