#!/bin/sh
# Points renv at the most populated renv/library/<prefix>/R-<x.y>/<arch> tree for the running
# R version (sets RENV_PATHS_PREFIX and R_LIBS_USER); changes nothing if none is populated.
# Sourced by site_r (hpc_boot/sbatch/site.sh) after R is loaded, from the repository root.

renv_lib_autodetect() {
    _rver=$(R --version 2>/dev/null | sed -n '1s/^R version \([0-9][0-9]*\)\.\([0-9][0-9]*\).*/\1.\2/p')
    if [ -z "$_rver" ]; then
        echo "renv_lib: could not determine the running R version; leaving renv alone"
        return 0
    fi

    # Only trees built for the running R version.
    _best=""
    _best_n=0
    for _d in renv/library/*/"R-$_rver"/*; do
        [ -d "$_d" ] || continue
        _n=$(ls -1 "$_d" 2>/dev/null | wc -l)
        if [ "$_n" -gt "$_best_n" ]; then
            _best_n="$_n"
            _best="$_d"
        fi
    done

    if [ -z "$_best" ] || [ "$_best_n" -eq 0 ]; then
        echo "renv_lib: no populated renv/library/*/R-$_rver/* tree found;" \
             "leaving renv alone -- run Rscript -e 'renv::restore()' to provision it"
        return 0
    fi

    # renv/library/<prefix>/R-<x.y>/<arch>  ->  <prefix>
    _prefix=${_best#renv/library/}
    _prefix=${_prefix%%/*}

    export RENV_PATHS_PREFIX="$_prefix"
    export R_LIBS_USER="$PWD/$_best${R_LIBS_USER:+:$R_LIBS_USER}"
    echo "renv_lib: R $_rver -> $_best ($_best_n packages, RENV_PATHS_PREFIX=$_prefix)"
    return 0
}

renv_lib_autodetect
