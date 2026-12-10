# Output tables

The tables the analyses write. Numbers are written in fixed notation. `RESULTS.md` says
which table holds each reported number. The clustering results are in `clustering/results/`
and `clustering/patchseq/results/`; the processed bootstrap results
(`hpc_boot/processed_boot_res/`) are not included, as the bootstrap regenerates them.

## Model parameters (feature notebooks)

| Folder | One file per | Contents | Written by |
|---|---|---|---|
| `human_core_parameters/`, `mouse_core_parameters/` | feature | Long-format coefficient table of the selected core model: fixed effects with confidence intervals, random-effect and dispersion parameters, and the joint Wald test of the age effect at the median soma depth (`effect = age_effect`). | the feature notebooks (chunk `summary-csv`); for five mouse features (burst index, local variation, maximum ratio, amplitude ratio, threshold ratio) through the exact-likelihood fit in `R/exact_t_lmm.R` |
| `human_core_parameters_mx/` | firing feature | For features fitted as `gamlssMX` mixtures: component and mixing coefficients with observed-information Wald errors, and the BIC evidence for the number of components (`effect = model_selection`). Components are named by their empirical mean (`low`, `high`); see `mixture_param_rows()` in `R/functions.R`. | the firing notebooks (chunk `summary-csv-mx`) |
| `component_assignment/` | firing feature | Posterior mixture component of each neuron. | the firing notebooks |
| `human_infant_comparison/` | feature with the infant extension | Likelihood-ratio test and AIC/BIC of the 2 against 3 degrees-of-freedom age spline over the age range extended with infant neurons. | the human resting potential, input resistance, time constant and rheobase notebooks |
| `human_epilepsy_comparison/` | human feature | Likelihood-ratio and AIC comparison of the core model against models adding epilepsy etiology group, age-orthogonalised epilepsy duration and its age interaction. | the human feature notebooks; `scripts/epilepsy_comparison.R` |
| `human_epilepsy_posthoc/` | human feature | Tukey contrasts between etiology groups. | `scripts/epilepsy_comparison.R` |
| `loo/` | feature and species | Leave-one-subject-out cross-validation: R squared and root-mean-square error of held-out predictions, the cells and subjects predicted (`n_cells`, `n_subjects`) and those in the dataset (`n_cells_dataset`, `n_subjects_dataset`); one row per AP number for the action-potential features. `loo_median_r2.csv` and `mouse_matched_range_*.csv` summarise them. | the feature notebooks (chunk `loo-cv`); `scripts/loo_median_r2.R`; `scripts/loo_mouse_matched_range.R` |

Column vocabulary of the parameter tables: `effect` (fixed, random, age_effect,
model_selection), `component` (fixed, random, dispersion, or the mixture component), `term`,
`estimate`, `std.error`, `statistic`, `p.value`, `conf.low`, `conf.high`, `group`,
`feature`, `scale` (the response scale the coefficients refer to: original or log).

## Bootstrap-based statistics

| Folder | Contents | Written by |
|---|---|---|
| `age_effect_wald_tests.csv` | Joint Wald test of the age effect per feature and species. | `hpc_boot/rcode/age_effect_wald.R` |
| `human_agecat_variance/` | Within- and between-subject variance and ICC per age category (`agecat_variance/`), with Bonferroni pairwise contrasts (`pairwise/`). | `hpc_boot/rcode/variance_by_agecat.R` |
| `maturation_peaks/` | Maturation ages (median and interval over bootstrap replicates), the summary table, the infant-extension peak ages and the sensitivity to the maturation threshold. | `hpc_boot/matlab/` (`run_analysis.m` stages; `export_manuscript_stats.m`, `maturation_summary_table.m`, `infant_model_peak_age_table.m`, `maturation_threshold_sensitivity.m`) |
| `age_equivalence/` | Human-mouse age correspondence curves and windows. | `hpc_boot/matlab/export_age_equivalence.m` |
| `dtw/` | Dynamic time warping: brain-volume scale factor, developmental scaling coefficients, and their infant-extension variants. | `hpc_boot/matlab/` (`brainvol_dtw.m`, `brainvol_scale_factor.m`, `export_manuscript_stats.m`, `dtw_infant_model_stats.m`) |
| `allometry/` | Allometric scaling exponents against brain volume (mixed models, with and without the infant extension). | `hpc_boot/matlab/` (`allometry_lmm_compare.m`, `allometry_lmm_infant.m`) |
| `allometry_cells/`, `allometry_cells_infant/` | Per-cell inputs of the allometry models. | `hpc_boot/rcode/export_allom_cells.R`, `hpc_boot/rcode/export_infant_allom_cells.R` |

## Other analyses

| Folder | Contents | Written by |
|---|---|---|
| `clustering_permanova/` | PERMANOVA and dispersion tests between age categories (copies of the tables in `clustering/results/`). | `clustering/human_cluster_master.qmd` |
| `firing_properties/` | Agreement of mixture components across firing properties and e-states, the likelihood-ratio test of age in the mixtures, and the fraction of irregular cells per donor. | `scripts/component_concordance.R`, `scripts/firing_mixture_age_lrt.R`, `scripts/irregular_fraction_by_age.R` |
| `human_depth_age/` | Soma depth and age per e-state: the per-neuron table (`Human_depth_age_by_stage.csv`) and the Kruskal-Wallis and Dunn tests. | `features/depth_age/human_analysis_depth_age.qmd` |
| `human_io_curves/` | Input-output features by age category and e-state: the per-neuron tables (`Human_io_curve_panels.csv`, `Human_io_curve_boxdata.csv`) and the Kruskal-Wallis and Dunn tests. | `features/io_curves/human_analysis_io_curves.qmd` |
| `human_resonance/` | Resonance features per e-state (the per-neuron table `Human_resonance_by_stage.csv`, Kruskal-Wallis, Dunn) and against age and depth. | `features/resonance/human_analysis_resonance.qmd`, `scripts/resonance_age_depth.R` |
| `human_histology/` | Cortical and layer 2/3 thickness against age and by etiology. | `scripts/histology_stats.R` |
| `referencing/` | Referencing of the frontal dataset and of the example test-control cohort against the temporal cortex. | `sherpa/referencing_stats.R` |
| `fidelity/` | Fidelity of the SHERPA generator: summary over 1,000 simulated draws. | `sherpa/fidelity_summary.R` |
| `tables/` | Dataset composition (cells and subjects per dataset and source). | `scripts/table_s2_datasets.R` |
