#!/bin/sh
# Runs hpc_boot/matlab/run_analysis.m on the processed bootstrap results in PROC_DIR (default
# hpc_boot/processed_boot_res): STAGE=feature per feature (FEATURE, else the array index), then STAGE=summary.
#   sbatch --export=ALL,STAGE=feature,FEATURE=<feature> hpc_boot/sbatch/matlab_analysis.sh   (all 12: --array=0-11, no FEATURE)
#   sbatch --dependency=afterok:<jobid> --export=ALL,STAGE=summary hpc_boot/sbatch/matlab_analysis.sh

# Defaults for this job; sbatch options override them.
#SBATCH --nodes=1 --ntasks=2
#SBATCH --mem-per-cpu=16G
#SBATCH --time=4:00:00
#SBATCH --job-name="matlab_analysis"
#SBATCH --output=hpc_boot/slurm/matlab_analysis-%A_%a.out

cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
. hpc_boot/sbatch/site.sh
site_matlab
FEATURES="amplitude ap_stability basevm chronaxie halfwidth input_resistance maxdvdt mindvdt rheobase sag_ratio tau threshold"
PROC="${PROC_DIR:-}"

case "${STAGE:?STAGE not set: feature or summary}" in
    feature)
        if [ -n "${FEATURE:-}" ]; then
            FEAT="$FEATURE"
        else
            FEAT=$(echo $FEATURES | cut -d' ' -f$((${SLURM_ARRAY_TASK_ID:?set FEATURE or submit as an array} + 1)))
        fi
        [ -n "$FEAT" ] || { echo "no feature for task ${SLURM_ARRAY_TASK_ID}"; exit 1; }
        matlab -batch "addpath('hpc_boot/matlab'); run_analysis(stage='feature', features={'${FEAT}'}, proc_dir='${PROC}')" ;;
    summary)
        matlab -batch "addpath('hpc_boot/matlab'); run_analysis(stage='summary', proc_dir='${PROC}')" ;;
    *)
        echo "STAGE must be feature or summary"; exit 1 ;;
esac
