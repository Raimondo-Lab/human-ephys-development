# Recipes

[← AGENTS.md](../AGENTS.md)

Common questions, each with where to look and what to run. Paths are relative to the
repository root. Steps marked *(data)* need the data tables, fitted models or per-cell files
(see `data/README.md`).

## Where does a reported result come from?

Look it up in `RESULTS.md`, by figure, table or section of the text. Each row gives the place
in the paper, the result, the file that holds it and the code that writes it, for example:

| Where | Result | File | Written by |
|---|---|---|---|
| Supplementary Table 7 | Median R2, human (12 features, AP #1) | `output/loo/loo_median_r2.csv` | `scripts/loo_median_r2.R` |

The file holds the value as reported. To recompute it, run the code named *(data)*, after the
steps before it in `README.md`, Run order (here, the feature notebooks of step 1, which write
the cross-validation tables `output/loo/`).

## What does the fit of a feature look like?

Open the feature's report, `reports/<species>/<species>_analysis_<feature>.html`
(`FEATURE_NAMES.md` gives the code name of each feature in the paper). Each report follows the
same sections: loading and preparing the data, the stepwise model building (age shape, soma
depth, sex, dispersion), the core model with its residual checks, the **Trajectories** (the
fitted age trajectory with its confidence band, on the fitted and on the original scale), the
partial effects of depth, layer and sex, and the additional analyses (the infant extension and
leave-one-subject-out cross-validation, where they apply).

To rerun it *(data)*: `Rscript render_all.R <feature>` renders the human and the mouse notebook
of that feature and moves the reports to `reports/`.

## A model's parameters and its age effect

- The parameters of each core model: `output/<species>_core_parameters/<feature>.csv`; for the
  human firing-property mixtures, `output/human_core_parameters_mx/`.
- The test of the age effect of every model: `output/age_effect_wald_tests.csv`, written by
  `hpc_boot/rcode/age_effect_wald.R` (`README.md`, Run order, step 2).
- The infant extension, the epilepsy comparison and the cross-validation:
  `output/human_infant_comparison/`, `output/human_epilepsy_comparison/` (written by
  `scripts/epilepsy_comparison.R`) and `output/loo/`.

## A model's trajectory at chosen ages *(data)*

From the fitted model's bundle; see [models.md](models.md).

## The bootstrap of one feature *(data)*

The paper's runs are listed, with their seeds and numbers of replicates, in
`hpc_boot/sbatch/manifests/paper_runs.csv`. On a Slurm cluster,
`sh hpc_boot/sbatch/run_feature.sh <feature>` submits a feature's runs and the steps after them
(`README.md`, Run order, step 3).

A small run on a workstation shows how it works; its numbers are not the paper's:

```sh
Rscript hpc_boot/rcode/run_boot.R models/input_resistance/human_core_bundle.rds core 10 1
Rscript hpc_boot/rcode/process_boot_res.R hpc_boot/boot_res/boot_ri_<time stamp>.RData
```

The first draws 10 replicate datasets from the fitted model and refits each (arguments: bundle,
variant, number of replicates, seed; about half a minute), and writes
`hpc_boot/boot_res/boot_<feature>_<time stamp>.RData` (`ri` for input resistance). The second
summarises the replicate curves on a 1000-point age grid into the tables the MATLAB stage
reads, `hpc_boot/processed_boot_res/human_input_resistance_core.csv` and
`input_resistance_backtransform.csv`.

## Maturation peaks, age mapping, time warping and allometry *(data)*

These read the processed bootstrap results, so the bootstrap runs first. Then, in MATLAB
from the repository root:

```matlab
addpath('hpc_boot/matlab')
run_analysis(stage = 'feature', features = {'input_resistance'})   % one feature
run_analysis(stage = 'summary')                                    % the summary tables
```

The tables are written to `output/maturation_peaks/`, `output/age_equivalence/`,
`output/dtw/` and `output/allometry/`; `RESULTS.md` says which holds each reported value.

## Clustering, developmental stages and Patch-seq

- The clustering and staging of the human neurons: `clustering/human_cluster_master.qmd`
  (report in `reports/`), with its results in `clustering/results/` *(data, for the tables
  with one row per cell)*. Supercluster stability: `clustering/supercluster_stability.R`.
- The projection of the Allen Patch-seq reference: `clustering/patchseq/human_patchseq_master.qmd`.

## SHERPA

The simulator and the app are in the SHERPA archive, which has its own guide (its
`AGENTS.md`). The analyses here that use it, the fidelity suite and the referencing
statistics, are in `sherpa/` and are run as in `README.md`, Run order, step 8.
