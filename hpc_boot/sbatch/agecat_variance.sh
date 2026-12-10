#!/bin/sh
# Within- vs between-subject variability by age category (human) from the processed fixdepth
# bootstrap CSVs in hpc_boot/processed_boot_res/, for FEATURE or, when unset, every human feature
# present. Tables to output/<species>_agecat_variance/.
#   sbatch [--export=ALL,FEATURE=<feature>] hpc_boot/sbatch/agecat_variance.sh   (from the repository root)

# Defaults for this job; sbatch options override them.
#SBATCH --nodes=1 --ntasks=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=0:20:00
#SBATCH --job-name="agecat_var"
#SBATCH --output=hpc_boot/slurm/agecat_var-%j.out

export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
. hpc_boot/sbatch/site.sh
site_r

if [ -n "${FEATURE:-}" ]; then
    echo "=== age-cat variance: $FEATURE (human) ==="
    Rscript hpc_boot/rcode/variance_by_agecat.R "$FEATURE" human
else
    echo "=== age-cat variance: all human features present ==="
    Rscript hpc_boot/rcode/variance_by_agecat.R
fi
echo "done -> output/<species>_agecat_variance/  (feature=${FEATURE:-all})"
