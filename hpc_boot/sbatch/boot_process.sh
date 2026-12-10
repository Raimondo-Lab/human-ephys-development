#!/bin/sh
# Processes the bootstrap results in hpc_boot/boot_res/ (those of FEATURE, or all when it is
# unset) with process_boot_res.R into hpc_boot/processed_boot_res/. Run after the bootstrap
# array; run_feature.sh submits it with FEATURE set.
#     sbatch hpc_boot/sbatch/boot_process.sh      (from the repository root)

# Defaults for this job; sbatch options override them.
#SBATCH --nodes=1 --ntasks=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=0:30:00
#SBATCH --job-name="boot_proc"
#SBATCH --output=hpc_boot/slurm/boot_proc-%j.out

export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
. hpc_boot/sbatch/site.sh
site_r

# FEATURE's files only, by run_boot.R's short name (input_resistance -> ri).
short="${FEATURE:-}"; [ "$FEATURE" = input_resistance ] && short=ri
# boot_<short>_* also matches longer feature names (mindvdt -> mindvdt_ratio, likewise
# halfwidth and maxdvdt); their files are skipped, as in run_feature.sh.
other_feature_file() {   # $1 = file path; true if it belongs to a feature named <FEATURE>_<more>
    for _d in models/"$FEATURE"_*/; do
        [ -d "$_d" ] || continue
        case "$(basename "$1")" in boot_"$(basename "$_d")"_*) return 0 ;; esac
    done
    return 1
}
if [ -n "$short" ]; then set -- hpc_boot/boot_res/boot_"${short}"_*.RData
else                    set -- hpc_boot/boot_res/*.RData; fi
n=0
for f in "$@"; do
    [ -e "$f" ] || { echo "no .RData to process (feature=${FEATURE:-all})"; exit 1; }
    if [ -n "${FEATURE:-}" ] && other_feature_file "$f"; then
        echo "  skip (belongs to a longer feature name): $f"; continue
    fi
    echo "=== processing $f ==="
    Rscript hpc_boot/rcode/process_boot_res.R "$f" || echo "  FAILED: $f"
    n=$((n + 1))
done
echo "processed $n file(s) -> hpc_boot/processed_boot_res/  (feature=${FEATURE:-all})"

