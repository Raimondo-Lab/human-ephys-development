#!/bin/sh
# Submits one feature's bootstrap pipeline as chained Slurm jobs: bootstrap array -> processing ->
# MATLAB, and the age-category variance. The array runs the feature's rows of manifests/paper_runs.csv
# (the paper's seeds), else a manifest made from models/<feature>/*_bundle.rds. Clears the feature's
# earlier results in hpc_boot/boot_res/. Env: SPECIES.
#   sh hpc_boot/sbatch/run_feature.sh <feature>    (from the repository root, not with sbatch)

FEAT="$1"
[ -n "$FEAT" ] || { echo "usage: sh hpc_boot/sbatch/run_feature.sh <feature>"; exit 1; }
ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
MODELS="$ROOT/models/$FEAT"
[ -d "$MODELS" ] || { echo "no models dir: $MODELS  (render features/$FEAT/*_analysis_$FEAT.qmd first)"; exit 1; }
SB="$ROOT/hpc_boot/sbatch"
MAN="$SB/${FEAT}_manifest.csv"

# ---- the manifest: the paper's runs of this feature, else one made from its bundles ----
PAPER="$SB/manifests/paper_runs.csv"
if [ -f "$PAPER" ] && grep -q "^models/$FEAT/" "$PAPER"; then
    echo "# the rows of $FEAT in manifests/paper_runs.csv (bundle,variant,N,seed)" > "$MAN"
    grep "^models/$FEAT/$SPECIES" "$PAPER" >> "$MAN"     # SPECIES set: only that species' rows
else
    # Manifest rows: each bundle's display variant (N = 1000) and, for core and infant_*, its
    # fixdepth variant (N = 10000); run_boot.R draws until N refits have converged.
    echo "# manifest for $FEAT made from its bundles (bundle,variant,N,seed)" > "$MAN"
    # AP features (those with a *_core_by_apnr_bundle.rds): only that bundle, as ap1 and ap10
    # (N = 1000) and ap1_fixdepth (N = 10000).
    ap_mode=0; ls "$MODELS"/*_core_by_apnr_bundle.rds >/dev/null 2>&1 && ap_mode=1
    seed=1001
    for b in "$MODELS"/*_bundle.rds; do
        [ -e "$b" ] || continue
        name=$(basename "$b"); base=${name%_bundle.rds}      # <species>_<token>
        sp=${base%%_*}; tok=${base#*_}
        # SPECIES set: only that species' bundles (the other species' results are reused).
        [ -n "$SPECIES" ] && [ "$sp" != "$SPECIES" ] && { echo "  skip (SPECIES=$SPECIES): $name" >&2; continue; }
        if [ "$ap_mode" = 1 ]; then                          # AP feature: only the by_apnr bundle
            [ "$tok" = core_by_apnr ] || { echo "  skip (AP feature; non-by_apnr): $name" >&2; continue; }
            for v in ap1 ap10; do
                echo "models/$FEAT/$name,$v,1000,$seed" >> "$MAN"; seed=$((seed + 1))
            done
            echo "models/$FEAT/$name,ap1_fixdepth,10000,$seed" >> "$MAN"; seed=$((seed + 1))
            continue
        fi
        # Bundle token (file name after <species>_) -> run_boot.R variant [+ fixdepth variant];
        # other tokens are skipped.
        fix=""
        case "$tok" in
            core)                  var=core;                  fix=fixdepth ;;
            core_sex)              var=sex ;;
            infant_ns2)            var=infant_ns2;            fix=infant_ns2_fixdepth ;;
            infant_ns3)            var=infant_ns3;            fix=infant_ns3_fixdepth ;;
            infant_gamlss_df5)     var=infant_gamlss_df5;     fix=infant_gamlss_df5_fixdepth ;;
            *) echo "  skip (not a bootstrap variant): $name" >&2; continue ;;
        esac
        echo "models/$FEAT/$name,$var,1000,$seed" >> "$MAN"; seed=$((seed + 1))
        [ -n "$fix" ] && { echo "models/$FEAT/$name,$fix,10000,$seed" >> "$MAN"; seed=$((seed + 1)); }
    done
fi
N=$(grep -vc '^#' "$MAN")
[ "$N" -gt 0 ] || { echo "no manifest rows for $FEAT"; exit 1; }
echo "manifest ($N tasks): $MAN"; cat "$MAN"

# ---- clear this feature's earlier bootstrap results ----
# By run_boot.R's short name (input_resistance -> ri).
mkdir -p "$ROOT/hpc_boot/boot_res" "$ROOT/hpc_boot/slurm"
short=$FEAT; [ "$FEAT" = input_resistance ] && short=ri
# boot_<short>_* also matches longer feature names (halfwidth -> halfwidth_ratio, maxdvdt ->
# maxdvdt_ratio, mindvdt -> mindvdt_ratio); their files are kept.
other_feature_file() {   # $1 = file path; true if it belongs to a feature named <FEAT>_<more>
    for _d in "$ROOT"/models/"$FEAT"_*/; do
        [ -d "$_d" ] || continue
        case "$(basename "$1")" in boot_"$(basename "$_d")"_*) return 0 ;; esac
    done
    return 1
}
# Only the bootstrapped species' files (mouse file names carry "_mouse_").
for r in "$ROOT"/hpc_boot/boot_res/boot_"${short}"_*.RData; do
    [ -e "$r" ] || continue
    other_feature_file "$r" && { echo "  keep (belongs to a longer feature name): $(basename "$r")"; continue; }
    case "$r" in *_mouse_*) is_mouse=1 ;; *) is_mouse=0 ;; esac
    [ "$SPECIES" = mouse ] && [ "$is_mouse" = 0 ] && continue
    [ "$SPECIES" = human ] && [ "$is_mouse" = 1 ] && continue
    rm -f "$r"
done

# ---- chain: bootstrap array -> process -> MATLAB ----
A=$(sbatch --parsable --array=1-"${N}"%5 --export=ALL,MANIFEST="$MAN" "$SB/boot_array.sh")
echo "1) bootstrap array : $A"
P=$(sbatch --parsable --dependency=afterok:"$A" --export=ALL,FEATURE="$FEAT" "$SB/boot_process.sh")
echo "2) process (afterok $A) : $P"
# MATLAB feature stage for the features with a maturation analysis (the list in matlab_analysis.sh).
MATLAB_FEATS="amplitude ap_stability basevm chronaxie halfwidth input_resistance maxdvdt mindvdt rheobase sag_ratio tau threshold"
case " $MATLAB_FEATS " in
    *" $FEAT "*)
        M=$(sbatch --parsable --dependency=afterok:"$P" --export=ALL,STAGE=feature,FEATURE="$FEAT" "$SB/matlab_analysis.sh")
        echo "3) MATLAB (afterok $P) : $M" ;;
    *)
        echo "3) MATLAB: skipped ($FEAT has no maturation analysis)" ;;
esac

# Within- and between-subject variance by age category (human), after the processing step and
# alongside the MATLAB job, for the features in AGECAT_FEATS.
AGECAT_FEATS="input_resistance tau sag_ratio rheobase basevm chronaxie"
case " $AGECAT_FEATS " in
    *" $FEAT "*)
        V=$(sbatch --parsable --dependency=afterok:"$P" --export=ALL,FEATURE="$FEAT" "$SB/agecat_variance.sh")
        echo "4) age-cat variance (human; afterok $P) : $V" ;;
    *)
        echo "4) age-cat variance: skipped ($FEAT not in saved-replicate human set: $AGECAT_FEATS)" ;;
esac

echo "submitted $FEAT pipeline. watch: squeue -u \$USER   logs: hpc_boot/slurm/"
