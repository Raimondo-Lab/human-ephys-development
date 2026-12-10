#!/bin/sh
# One bootstrap array task: runs run_boot.R for one row of the manifest named by MANIFEST
# (bundle,variant,N,seed), writing to hpc_boot/boot_res/. Submitted by
# run_feature.sh, which sets --array and MANIFEST.

# Defaults for this job; sbatch options override them.
#SBATCH --nodes=1 --ntasks=40
#SBATCH --mem-per-cpu=2G
#SBATCH --time=6:00:00
#SBATCH --job-name="boot"
#SBATCH --output=hpc_boot/slurm/boot-%A_%a.out

# renv without its sandbox and synchronized check (many array tasks start at once)
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export RENV_CONFIG_SANDBOX_ENABLED=FALSE
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
. hpc_boot/sbatch/site.sh
site_r

MAN="${MANIFEST:?MANIFEST env not set -- submit via run_feature.sh}"
LINE=$(grep -v '^#' "$MAN" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$LINE" ] || { echo "no manifest row ${SLURM_ARRAY_TASK_ID} in $MAN"; exit 1; }

BUNDLE=$(echo "$LINE"  | cut -d, -f1)
VARIANT=$(echo "$LINE" | cut -d, -f2)
N=$(echo "$LINE"       | cut -d, -f3)
SEED=$(echo "$LINE"    | cut -d, -f4)

echo "task=${SLURM_ARRAY_TASK_ID} bundle=$BUNDLE variant=$VARIANT N=$N seed=$SEED cores=${SLURM_NTASKS}"
Rscript hpc_boot/rcode/run_boot.R "$BUNDLE" "$VARIANT" "$N" "$SEED"
