#!/bin/bash
# ===========================================================================
# Submit the GC_NYC substitution-parameter estimation on FASRC Cannon.
#
#   sbatch run_gcnyc_params.sbatch <input_dir>
#
# Submit from the directory holding the three scripts; the driver finds its
# python helpers relative to its own location.
#
# EVERYTHING BELOW IS TAKEN FROM sensitivity_phylo_pipeline_generalized.smk,
# which was written after the 11_17 pipeline's cluster handling went wrong.
# Nothing here is guessed.
#
# CONDA — 11_17's `conda: "phylo"` lines were INERT: Snakemake's conda
# directive does nothing without --use-conda, so those rules inherited
# whatever environment was active. The sensitivity Snakefile activates the
# environment explicitly instead, sourcing a shared EasyBuild Anaconda, not a
# home-directory one. `set +u` first because conda's init block references
# unset variables, then strict mode is restored.
#
# PARTITIONS — a comma-separated LIST, not one. SLURM starts the job in
# whichever can run it soonest. The caps below must fit the SMALLEST partition
# in the list, because sbatch rejects a submission naming any partition that
# cannot satisfy it.
#
# RESOURCES — from the measured table in that Snakefile. IQ-TREE's `_default`
# there is 40 GB / 6 h / 1 core, against an observed peak of 25.5 GB and 1.8 h
# on a simulated dataset. This job is 897 taxa x 27,112 sites with the topology
# held FIXED, which is cheaper than those runs, so the default is generous.
#
# ONE core on purpose: TotalCPU ~= Elapsed on every job measured there, so
# nothing is threaded. IQ-TREE was given 8 cores and used one. Fairshare
# charges allocated resources x time, so idle cores are pure cost.
# ===========================================================================
#SBATCH --job-name=gcnyc_gtr
#SBATCH --partition=hsph,sapphire,shared
#SBATCH --cpus-per-task=1
#SBATCH --mem=40000
#SBATCH --time=6:00:00
#SBATCH --output=gcnyc_gtr_%j.out
#SBATCH --error=gcnyc_gtr_%j.err

set -euo pipefail

# SLURM copies the batch script into a spool directory before running it, so
# BASH_SOURCE points at /var/slurmd/spool/... and NOT at the directory this was
# submitted from. SLURM_SUBMIT_DIR is the submission directory; fall back to
# dirname only when running this by hand outside SLURM.
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
    HERE="$SLURM_SUBMIT_DIR"
else
    HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi

if [ ! -f "$HERE/estimate_gcnyc_substitution_params.sh" ]; then
    printf 'STOP: driver not found at %s\n' "$HERE/estimate_gcnyc_substitution_params.sh"
    printf 'Submit from the directory holding the scripts. Nothing was written.\n'
    exit 1
fi

CONDA_SH="/n/sw/eb/apps/centos7/Anaconda3/2019.10/etc/profile.d/conda.sh"
CONDA_ENV="phylo"

INDIR="${1:-}"
if [ -z "$INDIR" ]; then
    printf 'STOP: no input directory given.\n\n'
    printf '  sbatch run_gcnyc_params.sbatch /path/to/inputs\n\n'
    printf 'See DOWNLOAD_INPUTS.md. Nothing was written.\n'
    exit 1
fi

printf 'host        : %s\n' "$(hostname)"
printf 'job id      : %s\n' "${SLURM_JOB_ID:-none}"
printf 'partition   : %s\n' "${SLURM_JOB_PARTITION:-unknown}"
printf 'started     : %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'script dir  : %s\n' "$HERE"
printf 'input dir   : %s\n\n' "$INDIR"

if [ ! -f "$CONDA_SH" ]; then
    printf 'STOP: %s not found.\n' "$CONDA_SH"
    printf 'That path comes from sensitivity_phylo_pipeline_generalized.smk and was\n'
    printf 'confirmed on the cluster 2026-11-13. If the module stack moved, find it\n'
    printf 'with:  conda info --base\n\n'
    printf 'Nothing was written.\n'
    exit 1
fi

# Exactly the incantation the sensitivity pipeline uses in every rule.
set +u
# shellcheck disable=SC1090
source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

printf 'conda env   : %s\n' "${CONDA_DEFAULT_ENV:-none}"
printf 'iqtree      : %s\n\n' "$(command -v iqtree2 || command -v iqtree || echo 'NOT ON PATH')"

THREADS=1 OUTDIR="$HERE/gcnyc_substitution_params_2026-12-20" \
    bash "$HERE/estimate_gcnyc_substitution_params.sh" "$INDIR"

printf '\nfinished    : %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf '\nRight-size the next run with:  seff %s\n' "${SLURM_JOB_ID:-<jobid>}"
