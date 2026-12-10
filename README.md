# Developmental electrophysiology of human and mouse cortical neurons: analysis code

Analysis code accompanying the manuscript *Human neurons undergo protracted functional
maturation into adulthood* (Verhoog et al.).

The release holds the code of every primary analysis in the paper, from the per-cell
feature tables to each reported model, number and table: the models of 22 intrinsic
electrophysiological features of layer 2/3 pyramidal neurons in human and mouse cortex,
their bootstrap, the maturation peaks, the age mapping and time warping between species,
the allometry, the clustering and staging of the human neurons, the projection of the
Allen Patch-seq reference, and the analyses of the SHERPA population simulator. The
rendered reports of the notebooks are included.

A short guide for AI assistants, with recipes and a test run, is in [AGENTS.md](AGENTS.md)
and the pages in `docs/`.

## What the release contains

| Folder | Contents |
|---|---|
| `data/` | `MANIFEST.csv`: the input tables (name, dimensions, SHA-256), and the brain-volume curves (see `data/README.md`). The tables themselves, the fitted models and the output tables with one row per cell or subject come with the data release (Zenodo, [doi:10.5281/zenodo.24844971](https://doi.org/10.5281/zenodo.24844971)); `RESULTS.md` marks them. |
| `R/` | Shared R helpers: data loading, preprocessing, model fitting and the parameter tables. |
| `scripts/` | The analyses that run outside the notebooks (named by content). |
| `features/<feature>/` | One human and one mouse Quarto notebook per feature, building its model step by step; `io_curves/`, `resonance/` and `depth_age/` hold the stage comparisons. |
| `hpc_boot/rcode/`, `hpc_boot/sbatch/` | The parametric bootstrap of the fitted models, its Slurm jobs and the seeds of the paper's runs (`hpc_boot/sbatch/manifests/paper_runs.csv`). |
| `hpc_boot/matlab/` | Maturation peaks and normalisation, age mapping, time warping, allometry and the summary tables (MATLAB). |
| `clustering/` | Clustering and staging of the human neurons (`human_cluster_master.qmd`), supercluster stability, and the Patch-seq projection (`patchseq/human_patchseq_master.qmd`), with their results. |
| `sherpa/` | The fidelity suite and the referencing analyses built on the SHERPA population simulator. The simulator itself is archived separately (Zenodo, [doi:10.5281/zenodo.24846691](https://doi.org/10.5281/zenodo.24846691)). |
| `output/` | The tables the analyses write. |
| `reports/` | The rendered notebooks (HTML). |
| `release/seeds_used.csv` | Every seeded result the paper uses: the seed, the number of replicates and the code that ran it. |
| `renv.lock` | The R package versions. |
| `AGENTS.md`, `docs/` | A short guide for AI assistants: where things are, recipes and a test run. |

## Run order

Each step reads the outputs of the steps before it. Paths are relative to the repository
root.

1. **Feature models.** Render the 44 feature notebooks (`Rscript render_all.R`). Each writes
   its fitted models to `models/<feature>/`, its parameter tables to `output/`, its
   leave-one-out cross-validation to `output/loo/`, and its report.
2. **Model-level statistics.** `scripts/exact_t_bundles.R`, then
   `hpc_boot/rcode/age_effect_wald.R` (age-effect tests; it reads the exact-likelihood
   bundles), `scripts/epilepsy_comparison.R`, `scripts/loo_median_r2.R`,
   `scripts/firing_mixture_age_lrt.R`, and the cell tables of the allometry,
   `hpc_boot/rcode/export_allom_cells.R` and `export_infant_allom_cells.R` (the MATLAB stage of
   step 3 reads them).
3. **Bootstrap** (Slurm cluster). `sh hpc_boot/sbatch/run_feature.sh <feature>` takes the
   feature's rows of `hpc_boot/sbatch/manifests/paper_runs.csv` (model bundle, variant, number
   of replicates and seed of each of the paper's runs) and submits three chained
   jobs: the bootstrap (`hpc_boot/rcode/run_boot.R`, one array task per row), the processing
   (`hpc_boot/rcode/process_boot_res.R`, writing `hpc_boot/processed_boot_res/`), and the
   MATLAB feature stage (`hpc_boot/sbatch/matlab_analysis.sh`). For the human features with an
   age-category analysis it also submits the variance job (`hpc_boot/rcode/variance_by_agecat.R`).
4. **Maturation, age mapping, time warping and allometry** (MATLAB). The feature stage of
   step 3, then the summary stage, both through `hpc_boot/matlab/run_analysis.m`:
   `sbatch --export=ALL,STAGE=summary hpc_boot/sbatch/matlab_analysis.sh`. Then
   `maturation_threshold_sensitivity` (stage `warp`, then `summary`).
5. **Clustering.** `quarto render clustering/human_cluster_master.qmd -P run_stability:true`
   (the report then includes the supercluster stability), then
   `CORES=8 Rscript clustering/supercluster_stability.R`. Then
   `scripts/component_concordance.R` and `scripts/irregular_fraction_by_age.R`.
6. **Patch-seq.** `clustering/patchseq/human_patchseq_master.qmd`.
7. **Cross-validation from the matched age.** `scripts/loo_mouse_matched_range.R`.
8. **SHERPA analyses** (R 4.4.2, with a checkout of the SHERPA archive: the folder `SHERPA`
   next to this repository, or the folder named by `SHERPA_REPO`). The scripts read the
   generator data and model bundles from the archive (`shiny_app/generator_data.rds`,
   `shiny_app/model_bundles/`) and the clustering reference from this repository
   (`clustering/results/`, `data/Vars2cluster.csv`). The fidelity suite as reported:

       BOOT_B=1000 SHERPA_REPO=<SHERPA> Rscript --vanilla sherpa/run_stability.R
       SHERPA_REPO=<SHERPA> Rscript --vanilla sherpa/fidelity_summary.R stability

   The suite writes to `sherpa/output/stability/` and stops if that folder already holds a
   run; set `OUT_TAG=<name>` to write elsewhere, or `OVERWRITE=1` to replace it. Then
   `sherpa/export_stability_covariance_data.R`, `export_component_joint_data.R`,
   `export_covariance_overview_data.R` (it reads the cells the previous script writes),
   `referencing_stats.R` and `centile/centile_frontal_panel.R` (behind
   Extended Data Fig. 10d).
9. **Other tables.** `scripts/table_s2_datasets.R`, `scripts/histology_stats.R`,
   `scripts/resonance_age_depth.R`, and the stage-comparison notebooks in
   `features/io_curves/`, `features/resonance/` and `features/depth_age/`
   (`Rscript render_all.R stages`).

## Environment

- **R** 4.5.2 with the packages in `renv.lock` (`renv::restore()`); the SHERPA analyses
  with R 4.4.2 and the packages the SHERPA archive lists.
- **MATLAB** R2024b with the Signal Processing Toolbox and the Statistics and Machine
  Learning Toolbox.
- **Quarto** 1.6.
- **Slurm** for the bootstrap and the MATLAB stages, the only steps that need a cluster. Their
  job scripts (`hpc_boot/sbatch/`) take the account and partition from `SBATCH_ACCOUNT` and
  `SBATCH_PARTITION` (or from sbatch options), and the module names from
  `hpc_boot/sbatch/site.sh`; edit them for your cluster. The other steps run on a workstation.

The results reproduce exactly on the environment of the paper's runs: R 4.5.2 and MATLAB
R2024b on Linux; other platforms can give small differences.

## Where each result comes from

`RESULTS.md` lists every reported figure statistic, table and number with the script that
writes it and the output file that holds it.

## Feature names

The manuscript names some features differently from the code: the code's `isi_ratio` is the
burst index and `mindvdt` the action-potential downstroke. `FEATURE_NAMES.md` gives the full
translation.

## Citing and licence

Please cite the manuscript; citation metadata for the code is in `CITATION.cff`. Jared
Tavares co-developed the GLMM fits. The code is released under the licence in `LICENSE`.
Third-party inputs keep their own terms (see `data/README.md`).
