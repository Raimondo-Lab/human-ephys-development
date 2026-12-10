# Where each result comes from

Every number, table and figure statistic the paper reports, with where it appears, the
file in this repository that holds it and the code that writes it. Paths are relative to
the repository root; rendered notebook reports are in `reports/`. Files marked "data
release" come with the data (see `data/README.md`). "Not in this release" marks a
result whose code is not part of this repository.

## Main figures

| Where | Result | File | Written by |
|---|---|---|---|
| Fig. 1a | Pipeline schematic; arc of recorded neurons by age and cortical depth | `data/Human_core_dataset.csv` (data release) | the data table itself |
| Fig. 1b | Human GAMM trajectories (mean, 95% CI, fitted SD), maturation peak star and IQR, example traces | `output/maturation_peaks/maturation_peak_age.csv`; `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/matlab/maturation_summary_table.m`; `hpc_boot/rcode/process_boot_res.R` |
| Fig. 1c | Mouse GAMM trajectories, as 1b | `output/maturation_peaks/maturation_peak_age.csv`; `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/matlab/maturation_summary_table.m`; `hpc_boot/rcode/process_boot_res.R` |
| Fig. 1d | Human and mouse trajectories as % of own adult value; age correspondence windows | `output/age_equivalence/age_equivalence_windows.csv`; `output/age_equivalence/age_equivalence_curves.csv` | `hpc_boot/matlab/export_age_equivalence.m` |
| Fig. 2a | Maturation peak ages (box) and normalised trajectories with brain growth; inset | `output/maturation_peaks/maturation_summary_table.csv`; `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/maturation_summary_table.m` |
| Fig. 2a | Human median maturation ages (KM, 10,000 fixed-depth replicates) | `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Fig. 2a | Mouse median maturation ages | `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Fig. 2b | DTW of human and mouse brain growth curves; brain growth scale factor | `output/dtw/brainvol_scale_factor_TCV_cerebrum.csv` | `hpc_boot/matlab/brainvol_dtw.m` |
| Fig. 2c | DTW of physiological features; scale factor (days) and developmental scaling coefficient | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Fig. 2d | Developmental scaling coefficients, all features with a significant age effect in both species | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Fig. 2e | Allometry: alpha, marginal R2, species-difference asterisks (main-figure features) | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Fig. 2e | tau_m species difference P (asterisk) | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Fig. 3a | Heat map of 21 z-scored features ordered along PC1; alluvials of age category onto e-state | `clustering/results/human_cluster_data.csv` (data release) | `clustering/human_cluster_master.qmd` (chunks heatmap-supercluster-continuum, alluvial-age-pc1-supercluster, alluvial-pc1-stage) |
| Fig. 3b | PCA coloured by age; two GMM clusters | `clustering/results/human_cluster_data.csv` (data release) | `clustering/human_cluster_master.qmd` (chunk clustcombi) |
| Fig. 3b source data | PCA loadings of 21 features on PC1-PC3 by domain | `clustering/results/pca_loadings.csv` | `clustering/human_cluster_master.qmd` (chunk export-results) |
| Fig. 3b axis labels and source data | Variance explained by PC1-PC3 | `clustering/results/pca_explained_variance.csv` | `clustering/human_cluster_master.qmd` (chunk export-results) |
| Fig. 3c | Trajectory analysis: pseudotime per lineage; e-states | `clustering/results/slingshot_pca_curves.csv`; `clustering/results/human_cluster_data.csv` (data release) | `clustering/human_cluster_master.qmd` (chunks slingshot, dev-group-assignment) |
| Fig. 3d legend | Soma depth differs between e-states, Kruskal-Wallis | `output/human_depth_age/kruskal/SomaDepth.csv` | `features/depth_age/human_analysis_depth_age.qmd` |
| Fig. 3d legend | E-state 1 more superficial, e-state 4 deeper than all others (Dunn, BH) | `output/human_depth_age/dunn/SomaDepth.csv` | `features/depth_age/human_analysis_depth_age.qmd` |
| Fig. 3d | Representative reconstructions | - | by hand |
| Fig. 3e | E-state composition of the population with age | `clustering/results/human_cluster_data.csv` (data release) | `clustering/human_cluster_master.qmd` (chunk devstage-proportion-age) |
| Fig. 3e legend | Age per e-state, KW with post hoc | `output/human_depth_age/kruskal/Age.csv`; `output/human_depth_age/dunn/Age.csv` | `features/depth_age/human_analysis_depth_age.qmd` |
| Fig. 3f | Spike trains and normalised instantaneous firing frequency per e-state | `data/Human_inst_freq_traces.csv` (data release) | feature extraction from the recordings (not in this repository) |
| Fig. 3g legend | Chord diagram: agreement of component assignment between four firing properties | `output/firing_properties/human_firing_component_concordance.csv` | `scripts/component_concordance.R` |
| Fig. 3g | Mixture models of firing properties against age | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | not in this release |
| Fig. 3h | ZAP stimulus, voltage response and impedance profile per e-state | `data/Human_resonance_impedance_profiles.csv` (data release) | feature extraction from the recordings (not in this repository) |
| Fig. 3i | Sag ratio, resonance and cutoff frequency per e-state (KW) | `output/human_resonance/kruskal/{SagRatio,Resonance,Cutoff}.csv`; `output/human_resonance/dunn/*.csv` | `features/resonance/human_analysis_resonance.qmd` |
| Fig. 3j | AIBS Patch-seq reference projected into PCA space; alluvial t-type to nearest e-state | `clustering/patchseq/results/patchseq_projection_uncapped.csv` | `clustering/patchseq/human_patchseq_master.qmd` (chunks prong1-project, prong1-landing) |
| Fig. 3k | Random forest (LAMP5 vs RORB) applied to e-states 3 and 4; Venn diagrams | `clustering/patchseq/results/patchseq_deep_type_scores.csv` (data release) | `clustering/patchseq/human_patchseq_master.qmd` (chunk prong2-scores) |
| Fig. 3k legend | Unclassified neurons excluded from the Venns | `clustering/patchseq/results/patchseq_deep_type_scores.csv` (data release) | `clustering/patchseq/human_patchseq_master.qmd` (chunks prong2-endpoints, prong2-scores) |

## Extended Data figures

| Where | Result | File | Written by |
|---|---|---|---|
| Extended Data Fig. 1a | DAPI-stained slices with layer boundaries | - | by hand |
| Extended Data Fig. 1b legend | Cortical thickness against age | `output/human_histology/histology_thickness_vs_age.csv` | `scripts/histology_stats.R` |
| Extended Data Fig. 1b legend | L2/3 thickness against age | `output/human_histology/histology_thickness_vs_age.csv` | `scripts/histology_stats.R` |
| Extended Data Fig. 1c legend | Cortical thickness by etiology, age-corrected | `output/human_histology/histology_etiology_models.csv`; `output/human_histology/histology_etiology_emmeans.csv`; `output/human_histology/histology_etiology_tukey.csv` | `scripts/histology_stats.R` |
| Extended Data Fig. 1c legend | L2/3 thickness by etiology | `output/human_histology/histology_etiology_models.csv`; `output/human_histology/histology_etiology_emmeans.csv`; `output/human_histology/histology_etiology_tukey.csv` | `scripts/histology_stats.R` |
| Extended Data Fig. 1d | 3D reconstruction, soma depth measurement | - | by hand |
| Extended Data Fig. 1e | Example voltage responses to hyperpolarising steps (infant, adult) | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 1e | I-V relationships of the example neurons; R_N and sag ratio definition | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 1e | Single-exponential fits giving tau_m (examples) | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 1f | Rheobase and chronaxie from delay-current relationship, infant example (Lapicque fit) | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 1f | Rheobase and chronaxie from delay-current relationship, adult example (Lapicque fit) | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 1g | Maturation peak estimation from 10,000 replicates (R_N example); box plot | `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Extended Data Fig. 1g legend | Replicates, curves shown, median, fits without plateau | `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Extended Data Fig. 1h | DTW example (R_N): normalised curves, distance matrix, warping path | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Extended Data Fig. 2a | Human GAMM fits, subthreshold properties (fitted scale) | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2a | Human GAMM fits, excitability | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2b | Trajectories per sublayer (L2, L3A, L3B, L3C) | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2b legend | Soma depth significant fixed effect in all subthreshold models; sag ratio depth x age | `output/human_core_parameters/{basevm,input_resistance,tau,sag_ratio}.csv` | `features/<feature>/human_analysis_<feature>.qmd` (chunk summary-csv) |
| Extended Data Fig. 2b | Trajectories per sublayer | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2b legend | Soma depth significant for rheobase | `output/human_core_parameters/rheobase.csv`; `output/human_core_parameters/chronaxie.csv` | `features/{rheobase,chronaxie}/human_analysis_*.qmd` (chunk summary-csv) |
| Extended Data Fig. 2c | GAMM fits with sex as fixed effect | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R`; `features/<feature>/<species>_analysis_<feature>.qmd` (chunk final-sex) |
| Extended Data Fig. 2c legend | Sex additive and sex x age terms not significant for any feature | `reports/human/human_analysis_<feature>.html` | `features/<feature>/human_analysis_<feature>.qmd` (chunk h-step3-sex) |
| Extended Data Fig. 2d | Fitted variance against age, bootstrap mean and 95% CI | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2d | Fitted variance against age | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2e | Within- and between-subject variance per age category; bars P < 0.05 | `output/human_agecat_variance/agecat_variance/variance_summary_<feature>.csv`; `output/human_agecat_variance/pairwise/pairwise_differences_<feature>.csv` | `hpc_boot/rcode/variance_by_agecat.R` |
| Extended Data Fig. 2e | Within- and between-subject variance per age category | `output/human_agecat_variance/agecat_variance/variance_summary_{rheobase,chronaxie}.csv` | `hpc_boot/rcode/variance_by_agecat.R` |
| Extended Data Fig. 2f | ICC per age category | `output/human_agecat_variance/agecat_variance/variance_summary_<feature>.csv` | `hpc_boot/rcode/variance_by_agecat.R` |
| Extended Data Fig. 2f | ICC per age category | `output/human_agecat_variance/agecat_variance/variance_summary_{rheobase,chronaxie}.csv` | `hpc_boot/rcode/variance_by_agecat.R` |
| Extended Data Fig. 2g | Mouse GAMM fits, subthreshold properties | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 2g | Mouse GAMM fits, excitability | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 3a | Example AP waveform and derivative; threshold at 15 mV/ms | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 3b | AP trains from example infant and adult neurons | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 3c | AP overlay by train position; kinetic features of 100 APs against train position | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 3d | As Extended Data Fig. 3c for phase plane, rise and fall | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 3e | AP stability index: PCA over adaptation ratios; PC1 variance | `data/Human_ap_stability_coef.csv` (data release); `data/Mouse_ap_stability_coef.csv` (data release) | `R/ap_stability.R` |
| Extended Data Fig. 3f | Human GAMM fits, AP kinetics (AP1, AP10) and stability index | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 3g | Mouse GAMM fits, as Extended Data Fig. 3f | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `hpc_boot/rcode/process_boot_res.R` |
| Extended Data Fig. 3h | Human and mouse AP overlay as % adult value, as Fig. 1d | `output/age_equivalence/age_equivalence_windows.csv` | `hpc_boot/matlab/export_age_equivalence.m` |
| Extended Data Fig. 4a | Resonant frequency against age and depth; Spearman rho, P, R2 | `output/human_resonance/resonance_age_depth_fits.csv` | `scripts/resonance_age_depth.R` |
| Extended Data Fig. 4b | 3 dB cutoff frequency against age and depth | `output/human_resonance/resonance_age_depth_fits.csv` | `scripts/resonance_age_depth.R` |
| Extended Data Fig. 4c | Impedance below cutoff against age and depth | `output/human_resonance/resonance_age_depth_fits.csv` | `scripts/resonance_age_depth.R` |
| Extended Data Fig. 4d | Sag ratio per e-state, KW with post hoc | `output/human_resonance/kruskal/SagRatio.csv`; `output/human_resonance/dunn/SagRatio.csv` | `features/resonance/human_analysis_resonance.qmd` |
| Extended Data Fig. 4e | Impedance per e-state, KW with post hoc | `output/human_resonance/kruskal/Impedance.csv`; `output/human_resonance/dunn/Impedance.csv` | `features/resonance/human_analysis_resonance.qmd` |
| Extended Data Fig. 4f | Impedance profiles (Bode plots) per e-state | `data/Human_resonance_impedance_profiles.csv` (data release) | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 5a | Leave-one-subject-out refitted trajectories over the full fit | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `features/<feature>/human_analysis_<feature>.qmd` (chunk loo-cv) |
| Extended Data Fig. 5b | Cross-validation: observed against predicted, R2 | `output/loo/<feature>_human.csv`; `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `features/<feature>/<species>_analysis_<feature>.qmd` (chunk loo-cv) |
| Extended Data Fig. 5c | Cross-validation residuals against age | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | `features/<feature>/<species>_analysis_<feature>.qmd` (chunk loo-cv) |
| Extended Data Fig. 5d | Core data extended with infant recordings; 3 df refit | `data/Human_additional_infant.csv` (data release); `output/human_infant_comparison/<feature>.csv` | `features/<feature>/<species>_analysis_<feature>.qmd` (chunk summary-csv) |
| Extended Data Fig. 5e | Trajectories and maturation peaks for main, 2 df, 3 df and GAMLSS fits | `output/maturation_peaks/infant_model_peak_age.csv` | `hpc_boot/matlab/infant_model_peak_age_table.m` |
| Extended Data Fig. 5f-g | Normalised trajectories with mouse and DTW per model; scale factors | `output/dtw/dtw_infant_scaling_stats_cerebrum.csv` | `hpc_boot/matlab/dtw_infant_model_stats.m` |
| Extended Data Fig. 5h | Developmental scaling coefficients per model | `output/dtw/dtw_infant_scaling_stats_cerebrum.csv` | `hpc_boot/matlab/dtw_infant_model_stats.m` |
| Extended Data Fig. 5i | Percentage sensitivity: mouse maturation ages at 10, 5, 2.5% | `output/maturation_peaks/threshold_sensitivity.csv` | `hpc_boot/matlab/maturation_threshold_sensitivity.m` |
| Extended Data Fig. 5i-k legend | Largest change of medians between 5% and 2.5/10% | `output/maturation_peaks/threshold_sensitivity_summary.csv` | `hpc_boot/matlab/maturation_threshold_sensitivity.m` |
| Extended Data Fig. 5j | Percentage sensitivity: human maturation ages at 10, 5, 2.5% | `output/maturation_peaks/threshold_sensitivity.csv` | `hpc_boot/matlab/maturation_threshold_sensitivity.m` |
| Extended Data Fig. 5k | Percentage sensitivity: DTW scale factors at 10, 5, 2.5% | `output/maturation_peaks/threshold_sensitivity.csv` | `hpc_boot/matlab/maturation_threshold_sensitivity.m` |
| Extended Data Fig. 6 | DTW for all features, scale factors and coefficients | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Extended Data Fig. 6 | Allometric relationships for all features; alpha, marginal R2, asterisks | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Extended Data Fig. 7a | Extraction of input-output features from the f-I relationship (examples) | - | feature extraction from the recordings (not in this repository) |
| Extended Data Fig. 7b | f-I fits by age category and by e-state | `output/human_io_curves/Human_io_curve_panels.csv` (data release) | `features/io_curves/human_analysis_io_curves.qmd` |
| Extended Data Fig. 7c | Input-output features by age category, KW with post hoc | `output/human_io_curves/kruskal/*.csv`; `output/human_io_curves/dunn/*.csv` | `features/io_curves/human_analysis_io_curves.qmd` |
| Extended Data Fig. 7d | Input-output features by e-state, KW with post hoc | `output/human_io_curves/kruskal/*.csv`; `output/human_io_curves/dunn/*.csv` | `features/io_curves/human_analysis_io_curves.qmd` |
| Extended Data Fig. 8a-b | Lineage 1 in PC1-PC2 space, example endpoint neurons, IFF per ISI | `clustering/results/human_cluster_data.csv` (data release); `clustering/results/slingshot_pca_curves.csv` | `clustering/human_cluster_master.qmd` |
| Extended Data Fig. 8a | Lineage 2 in PC1-PC2 space | `clustering/results/human_cluster_data.csv` (data release); `clustering/results/slingshot_pca_curves.csv` | `clustering/human_cluster_master.qmd` |
| Extended Data Fig. 8c | Z-scored features against normalised pseudotime per lineage | `clustering/results/human_feature_trends.csv` (data release); `clustering/results/human_feature_trends_curves.csv` | `clustering/human_cluster_master.qmd` (chunk feature-trends-export) |
| Extended Data Fig. 8d | GAMLSS mixtures (human) and single-population fits (mouse) of five firing properties | `hpc_boot/processed_boot_res/` (written by the bootstrap; not included) | not in this release |
| Extended Data Fig. 8e | Fraction of irregular cells per donor against age: donors | `output/firing_properties/irregular_fraction_donors.csv` (data release) | `scripts/irregular_fraction_by_age.R` |
| Extended Data Fig. 8e | All-4-features calling rule; cells | `output/firing_properties/irregular_fraction_cells.csv` (data release) | `scripts/irregular_fraction_by_age.R` |
| Extended Data Fig. 8e | Logistic fit with donor-resampling band | `output/firing_properties/irregular_fraction_curves.csv` | `scripts/irregular_fraction_by_age.R` |
| Extended Data Fig. 9a | Pairwise Spearman correlations per age category; adult minus infant | `sherpa/data/` (written by the script; not included) | `sherpa/export_covariance_overview_data.R` |
| Extended Data Fig. 9b | Share of correlation change per domain pair; inset | `sherpa/data/` (written by the script; not included) | `sherpa/export_covariance_overview_data.R` |
| Extended Data Fig. 9c | Burst index against upstroke ratio: rho per age category, pooled and per mixture component | `sherpa/data/` (written by the script; not included) | `sherpa/export_component_joint_data.R` |
| Extended Data Fig. 9d | Data behind Extended Data Fig. 9c per age category | `sherpa/data/` (written by the script; not included) | `sherpa/export_component_joint_data.R` |
| Extended Data Fig. 10a | SHERPA generative model, two-stage procedure | - | by hand |
| Extended Data Fig. 10b | Correlation matrices recorded and simulated (mean of 1,000) and difference | `sherpa/output/` (written by the script; not included) | `sherpa/export_stability_covariance_data.R` |
| Extended Data Fig. 10c | Representative simulated population (seed 1678) against the recorded data | `sherpa/output/` (written by the script; not included) | `sherpa/example_seed.R` |
| Extended Data Fig. 10e legend; Results, paragraph 16 | Frontal dataset size | `data/Human_frontal_dataset.csv` (data release) | the data table itself |
| Extended Data Fig. 10e panel labels | Spread factors and their P values | `output/referencing/frontal_alignment.csv` | `sherpa/referencing_stats.R` |
| Extended Data Fig. 10f panel; Methods (Normative referencing) | Test-control referencing: group difference after alignment | `output/referencing/test_control_example.csv` | `sherpa/referencing_stats.R` |

## Supplementary tables

| Where | Result | File | Written by |
|---|---|---|---|
| Supplementary Table 1 | Donor sample (sex, age, hemisphere, epilepsy years, etiology, cells per donor) | `data/Human_core_dataset.csv` (data release) | by hand |
| Supplementary Table 2 | Dataset composition: cells and subjects per dataset and source | `output/tables/table_s2_datasets.csv` | `scripts/table_s2_datasets.R` |
| Supplementary Table 2 | Human rows: temporal, infant extension, frontal, Patch-seq, species total | `output/tables/table_s2_datasets.csv` | `scripts/table_s2_datasets.R` |
| Supplementary Table 2 | Mouse frontal cortex animals | `output/tables/table_s2_datasets.csv` | `scripts/table_s2_datasets.R` |
| Supplementary Table 2 | Mouse rows: temporal, auditory, visual, species total | `output/tables/table_s2_datasets.csv` | `scripts/table_s2_datasets.R` |
| Supplementary Table 3 (human) | human basevm | `output/human_core_parameters/basevm.csv` | `features/basevm/human_analysis_basevm.qmd` (chunk summary-csv) |
| Supplementary Table 3 (human) | human input_resistance | `output/human_core_parameters/input_resistance.csv` | `features/input_resistance/human_analysis_input_resistance.qmd` (chunk summary-csv) |
| Supplementary Table 3 (human) | human tau | `output/human_core_parameters/tau.csv` | `features/tau/human_analysis_tau.qmd` (chunk summary-csv) |
| Supplementary Table 3 (human) | human sag_ratio | `output/human_core_parameters/sag_ratio.csv` | `features/sag_ratio/human_analysis_sag_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 3 (human) | human rheobase | `output/human_core_parameters/rheobase.csv` | `features/rheobase/human_analysis_rheobase.qmd` (chunk summary-csv) |
| Supplementary Table 3 (human) | human chronaxie | `output/human_core_parameters/chronaxie.csv` | `features/chronaxie/human_analysis_chronaxie.qmd` (chunk summary-csv) |
| Supplementary Table 3 (mouse) | mouse basevm | `output/mouse_core_parameters/basevm.csv` | `features/basevm/mouse_analysis_basevm.qmd` (chunk summary-csv) |
| Supplementary Table 3 (mouse) | mouse input_resistance | `output/mouse_core_parameters/input_resistance.csv` | `features/input_resistance/mouse_analysis_input_resistance.qmd` (chunk summary-csv) |
| Supplementary Table 3 (mouse) | mouse tau | `output/mouse_core_parameters/tau.csv` | `features/tau/mouse_analysis_tau.qmd` (chunk summary-csv) |
| Supplementary Table 3 (mouse) | mouse sag_ratio | `output/mouse_core_parameters/sag_ratio.csv` | `features/sag_ratio/mouse_analysis_sag_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 3 (mouse) | mouse rheobase | `output/mouse_core_parameters/rheobase.csv` | `features/rheobase/mouse_analysis_rheobase.qmd` (chunk summary-csv) |
| Supplementary Table 3 (mouse) | mouse chronaxie | `output/mouse_core_parameters/chronaxie.csv` | `features/chronaxie/mouse_analysis_chronaxie.qmd` (chunk summary-csv) |
| Supplementary Table 4 (human) | human threshold_by_apnr | `output/human_core_parameters/threshold_by_apnr.csv` | `features/threshold/human_analysis_threshold_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (human) | human amplitude_by_apnr | `output/human_core_parameters/amplitude_by_apnr.csv` | `features/amplitude/human_analysis_amplitude_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (human) | human halfwidth_by_apnr | `output/human_core_parameters/halfwidth_by_apnr.csv` | `features/halfwidth/human_analysis_halfwidth_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (human) | human maxdvdt_by_apnr | `output/human_core_parameters/maxdvdt_by_apnr.csv` | `features/maxdvdt/human_analysis_maxdvdt_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (human) | human mindvdt_by_apnr | `output/human_core_parameters/mindvdt_by_apnr.csv` | `features/mindvdt/human_analysis_mindvdt_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (mouse) | mouse threshold_by_apnr | `output/mouse_core_parameters/threshold_by_apnr.csv` | `features/threshold/mouse_analysis_threshold_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (mouse) | mouse amplitude_by_apnr | `output/mouse_core_parameters/amplitude_by_apnr.csv` | `features/amplitude/mouse_analysis_amplitude_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (mouse) | mouse halfwidth_by_apnr | `output/mouse_core_parameters/halfwidth_by_apnr.csv` | `features/halfwidth/mouse_analysis_halfwidth_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (mouse) | mouse maxdvdt_by_apnr | `output/mouse_core_parameters/maxdvdt_by_apnr.csv` | `features/maxdvdt/mouse_analysis_maxdvdt_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 4 (mouse) | mouse mindvdt_by_apnr | `output/mouse_core_parameters/mindvdt_by_apnr.csv` | `features/mindvdt/mouse_analysis_mindvdt_by_apnr.qmd` (chunk summary-csv) |
| Supplementary Table 5 (human) | human isi_ratio (two-component mixture) | `output/human_core_parameters_mx/isi_ratio_mx.csv` | `features/isi_ratio/human_analysis_isi_ratio.qmd` (chunk summary-csv-mx) |
| Supplementary Table 5 (human) | human local_variation (two-component mixture) | `output/human_core_parameters_mx/local_variation_mx.csv` | `features/local_variation/human_analysis_local_variation.qmd` (chunk summary-csv-mx) |
| Supplementary Table 5 (human) | human max_freq (two-component mixture) | `output/human_core_parameters_mx/max_freq_mx.csv` | `features/max_freq/human_analysis_max_freq.qmd` (chunk summary-csv-mx) |
| Supplementary Table 5 (human) | human max_ratio (two-component mixture) | `output/human_core_parameters_mx/max_ratio_mx.csv` | `features/max_ratio/human_analysis_max_ratio.qmd` (chunk summary-csv-mx) |
| Supplementary Table 5 (human) | human early_spike_proportion (single-component GAMM) | `output/human_core_parameters/early_spike_proportion.csv` | `features/early_spike_proportion/human_analysis_early_spike_proportion.qmd` (chunk summary-csv-glm) |
| Supplementary Table 5 (human) | overall age row (mixture LRT, all age terms) | `output/firing_properties/human_mixture_age_lrt.csv` | `scripts/firing_mixture_age_lrt.R` |
| Supplementary Table 5 (mouse) | mouse isi_ratio | `output/mouse_core_parameters/isi_ratio.csv` | `features/isi_ratio/mouse_analysis_isi_ratio.qmd` (chunk summary-csv-glm); `R/exact_t_lmm.R` |
| Supplementary Table 5 (mouse) | mouse local_variation | `output/mouse_core_parameters/local_variation.csv` | `features/local_variation/mouse_analysis_local_variation.qmd` (chunk summary-csv-glm); `R/exact_t_lmm.R` |
| Supplementary Table 5 (mouse) | mouse max_freq | `output/mouse_core_parameters/max_freq.csv` | `features/max_freq/mouse_analysis_max_freq.qmd` (chunk summary-csv-glm) |
| Supplementary Table 5 (mouse) | mouse max_ratio | `output/mouse_core_parameters/max_ratio.csv` | `features/max_ratio/mouse_analysis_max_ratio.qmd` (chunk summary-csv-glm); `R/exact_t_lmm.R` |
| Supplementary Table 5 (mouse) | mouse early_spike_proportion | `output/mouse_core_parameters/early_spike_proportion.csv` | `features/early_spike_proportion/mouse_analysis_early_spike_proportion.qmd` (chunk summary-csv-glm) |
| Supplementary Table 6 (human) | human ap_stability | `output/human_core_parameters/ap_stability.csv` | `features/ap_stability/human_analysis_ap_stability.qmd` (chunk summary-csv) |
| Supplementary Table 6 (human) | human amp_ratio | `output/human_core_parameters/amp_ratio.csv` | `features/amp_ratio/human_analysis_amp_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (human) | human halfwidth_ratio | `output/human_core_parameters/halfwidth_ratio.csv` | `features/halfwidth_ratio/human_analysis_halfwidth_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (human) | human thresh_ratio | `output/human_core_parameters/thresh_ratio.csv` | `features/thresh_ratio/human_analysis_thresh_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (human) | human maxdvdt_ratio | `output/human_core_parameters/maxdvdt_ratio.csv` | `features/maxdvdt_ratio/human_analysis_maxdvdt_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (human) | human mindvdt_ratio | `output/human_core_parameters/mindvdt_ratio.csv` | `features/mindvdt_ratio/human_analysis_mindvdt_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (mouse) | mouse ap_stability | `output/mouse_core_parameters/ap_stability.csv` | `features/ap_stability/mouse_analysis_ap_stability.qmd` (chunk summary-csv) |
| Supplementary Table 6 (mouse) | mouse amp_ratio | `output/mouse_core_parameters/amp_ratio.csv` | `features/amp_ratio/mouse_analysis_amp_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (mouse) | mouse halfwidth_ratio | `output/mouse_core_parameters/halfwidth_ratio.csv` | `features/halfwidth_ratio/mouse_analysis_halfwidth_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (mouse) | mouse thresh_ratio | `output/mouse_core_parameters/thresh_ratio.csv` | `features/thresh_ratio/mouse_analysis_thresh_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (mouse) | mouse maxdvdt_ratio (upstroke ratio) | `output/mouse_core_parameters/maxdvdt_ratio.csv` | `features/maxdvdt_ratio/mouse_analysis_maxdvdt_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 6 (mouse) | mouse mindvdt_ratio (downstroke ratio) | `output/mouse_core_parameters/mindvdt_ratio.csv` | `features/mindvdt_ratio/mouse_analysis_mindvdt_ratio.qmd` (chunk summary-csv) |
| Supplementary Table 7 | leave-one-subject-out cross-validation (34 rows) | `output/loo/<feature>_{human,mouse}.csv` | `features/<feature>/{human,mouse}_analysis_*.qmd` (chunk loo-cv) |
| Supplementary Table 7 | Median R2, human (12 features, AP #1) | `output/loo/loo_median_r2.csv` | `scripts/loo_median_r2.R` |
| Supplementary Table 7 | Mouse column: full-range models scored on cells from P6.3 (R2, RMSE, cells \| animals) | `output/loo/mouse_matched_range_scoring.csv`; `output/loo/mouse_matched_range_medians.csv` | `scripts/loo_mouse_matched_range.R` |
| Supplementary Table 7 | Human AP amplitude rows (#1, #10) | `output/loo/amplitude_by_apnr_human.csv` | `features/amplitude/human_analysis_amplitude_by_apnr.qmd` (chunk loo-cv) |
| Supplementary Table 7 | Mouse sag ratio row | `output/loo/sag_ratio_mouse.csv` | `features/sag_ratio/mouse_analysis_sag_ratio.qmd` (chunk loo-cv) |
| Supplementary Table 8 | Third df supported only for Vrest: chi2(1), P, Delta-BIC | `output/human_infant_comparison/basevm.csv` | `features/basevm/human_analysis_basevm.qmd` (chunk summary-csv) |
| Supplementary Table 8 | model flexibility with extended infant data (4 rows) | `output/human_infant_comparison/{input_resistance,tau,basevm,rheobase}.csv` | `features/<feature>/human_analysis_<feature>.qmd` (chunk summary-csv) |
| Supplementary Table 8 | row input_resistance | `output/human_infant_comparison/input_resistance.csv` | `features/input_resistance/human_analysis_input_resistance.qmd` (chunk summary-csv) |
| Supplementary Table 8 | row tau | `output/human_infant_comparison/tau.csv` | `features/tau/human_analysis_tau.qmd` (chunk summary-csv) |
| Supplementary Table 8 | row basevm | `output/human_infant_comparison/basevm.csv` | `features/basevm/human_analysis_basevm.qmd` (chunk summary-csv) |
| Supplementary Table 8 | row rheobase | `output/human_infant_comparison/rheobase.csv` | `features/rheobase/human_analysis_rheobase.qmd` (chunk summary-csv) |
| Supplementary Table 9 | allometric scaling exponents (11 features, human and mouse, species P) | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Supplementary Table 9 | row Vrest mouse | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Supplementary Table 9 | row tau_m mouse | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Supplementary Table 9 | row Rheobase mouse | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Supplementary Table 9 | row AP downstroke mouse | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Supplementary Table 10 | allometry with extended infant data (4 rows), P against mouse | `output/allometry/allometry_lmm_infant_extension_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_infant.m` |
| Supplementary Table 10 | row R_N (alpha, P against mouse) | `output/allometry/allometry_lmm_infant_extension_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_infant.m` |
| Supplementary Table 10 | row tau_m (alpha, P against mouse) | `output/allometry/allometry_lmm_infant_extension_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_infant.m` |
| Supplementary Table 10 | row Vrest (alpha, P against mouse) | `output/allometry/allometry_lmm_infant_extension_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_infant.m` |
| Supplementary Table 10 | row Rheobase (alpha, P against mouse) | `output/allometry/allometry_lmm_infant_extension_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_infant.m` |
| Supplementary Table 11 | Epilepsy etiology and duration LRTs | `output/human_epilepsy_comparison/<feature>.csv` | `scripts/epilepsy_comparison.R` |
| Supplementary Table 11 | Membrane time constant, epilepsy duration | `output/human_epilepsy_comparison/tau.csv` | `scripts/epilepsy_comparison.R` |
| Supplementary Table 11 | AP upstroke velocity, duration x age | `output/human_epilepsy_comparison/maxdvdt_by_apnr.csv` | `scripts/epilepsy_comparison.R` |
| Supplementary Table 11 | AP amplitude, epilepsy duration | `output/human_epilepsy_comparison/amplitude_by_apnr.csv` | `scripts/epilepsy_comparison.R` |
| Supplementary Table 11 footnotes | Tukey contrasts for sag ratio and AP stability | `output/human_epilepsy_posthoc/sag_ratio.csv`; `output/human_epilepsy_posthoc/ap_stability.csv` | `scripts/epilepsy_comparison.R` |

## Text

| Where | Result | File | Written by |
|---|---|---|---|
| Results, paragraph 1 | Human dataset size and age range | `data/Human_core_dataset.csv` (data release) | the data table itself |
| Results, paragraph 2 | Membrane resistance and time constant halve over the first three decades | `output/age_equivalence/age_equivalence_curves.csv` | by hand |
| Results, paragraph 3 | Resonant and cutoff frequency increase significantly with age | `output/human_resonance/resonance_age_depth_fits.csv` | `scripts/resonance_age_depth.R` |
| Results, paragraph 5 | Soma depth a significant covariate in the GAMMs of most features (Supplementary Tables 3-6) | `output/human_core_parameters/*.csv`; `output/human_core_parameters_mx/*.csv`; `output/mouse_core_parameters/*.csv` | `features/<feature>/<species>_analysis_<feature>.qmd` (chunk summary-csv) |
| Results, paragraph 5 | No sex difference in trajectories (Extended Data Fig. 2c) | `reports/human/human_analysis_<feature>.html` | `features/<feature>/<species>_analysis_<feature>.qmd` (chunk h-step3-sex) |
| Results, paragraph 5 | Robust to LOSO refits, cross-validation (Extended Data Fig. 5a-c, Supplementary Table 7) and model specification (Extended Data Fig. 5d-h, Supplementary Table 8) | `output/maturation_peaks/infant_model_peak_age.csv` | see the rows for the figures and tables it cites |
| Results, paragraph 6 | Mouse dataset size and age range | `data/Mouse_core_dataset.csv` (data release) | the data table itself |
| Results, paragraph 6 | Most mouse features mature within 3 to 4 weeks | `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Results, paragraph 7 | Age correspondence example: input resistance | `output/age_equivalence/age_equivalence_windows.csv` | `hpc_boot/matlab/export_age_equivalence.m` |
| Results, paragraph 8 | Mouse features mature around maximum brain volume; human well beyond | `output/maturation_peaks/maturation_peak_age.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Results, paragraph 9 | DTW scale factor, rheobase | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Results, paragraph 9 | DTW scale factor, AP half-width | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Results, paragraph 9 | Brain volume scale factor | `output/dtw/brainvol_scale_factor_TCV_cerebrum.csv` | `hpc_boot/matlab/brainvol_dtw.m` |
| Results, paragraph 9; Summary; Discussion, paragraph 1 | Human physiological maturation up to 7 times slower than brain growth predicts | `output/dtw/dtw_developmental_scaling_cerebrum.csv` | `hpc_boot/matlab/export_manuscript_stats.m` |
| Results, paragraph 10 | Mouse: high alpha and R2; human: lower, mostly non-significant alpha, low R2 | `output/allometry/allometry_lmm_cerebrum.csv` | `hpc_boot/matlab/allometry_lmm_compare.m` |
| Methods (Multivariate analyses) | Two superclusters recovered across 1,000 bootstrap resamples | `clustering/results/supercluster_stability_summary.csv` | `clustering/supercluster_stability.R` (chunk supercluster-stability) |
| Methods (Multivariate analyses) | Median Jaccard, developmental continuum | `clustering/results/supercluster_stability_summary.csv` | `clustering/supercluster_stability.R` |
| Methods (Multivariate analyses) | Median Jaccard, late-emerging cluster | `clustering/results/supercluster_stability_summary.csv` | `clustering/supercluster_stability.R` |
| Methods (Joint developmental model) | Simulations recovering two clusters | `output/fidelity/fidelity_summary.csv` | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Joint developmental model) | Split reproduced the original | `output/fidelity/fidelity_summary.csv` | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Joint developmental model) | Median Jaccard, late-emerging cluster | `output/fidelity/fidelity_summary.csv` | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Joint developmental model) | Median share of cells in the late-emerging cluster | `output/fidelity/fidelity_summary.csv` | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Joint developmental model) | Recorded share in the late-emerging cluster | `output/fidelity/fidelity_summary.csv`; `clustering/results/human_cluster_data.csv` (data release) | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Joint developmental model) | Correlation matrices matched, overall | `output/fidelity/fidelity_summary.csv` | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Joint developmental model) | Correlation matrices matched within age categories | `output/fidelity/fidelity_summary.csv` | `sherpa/run_stability.R`; `sherpa/stability_setup.R`; `sherpa/fidelity_summary.R` |
| Methods (Normative referencing) | No age-dependent trend in the centiles | - | `sherpa/centile/centile_frontal_panel.R` |
| Results, paragraph 11 | Four age categories | `data/Human_core_dataset.csv` (data release) | by hand |
| Results, paragraph 11 | 21 features | `data/Vars2cluster.csv` (data release) | by hand |
| Results, paragraph 11 | PERMANOVA between age categories, F | `clustering/results/permanova_pca_npc.csv`; `output/clustering_permanova/human_permanova_pca_npc.csv` | `clustering/human_cluster_master.qmd` (chunk permanova-pca); `R/permanova_donor.R` |
| Results, paragraph 11 | PERMANOVA R2 | `clustering/results/permanova_pca_npc.csv` | `clustering/human_cluster_master.qmd` (chunk permanova-pca); `R/permanova_donor.R` |
| Results, paragraph 11 | PERMANOVA P | `clustering/results/permanova_pca_npc.csv` | `clustering/human_cluster_master.qmd` (chunk permanova-pca); `R/permanova_donor.R` |
| Results, paragraph 11 | PERMANOVA n | `clustering/results/human_cluster_data.csv` (data release) | `clustering/human_cluster_master.qmd` |
| Results, paragraph 11 | Pairwise PERMANOVA, Bonferroni over six | `clustering/results/pairwise_permanova_pca.csv`; `output/clustering_permanova/human_pairwise_permanova.csv` | `clustering/human_cluster_master.qmd` (chunk permanova-pca) |
| Methods (Multivariate analyses) | PERMDISP between periods | `clustering/results/permanova_pca_npc.csv` | `clustering/human_cluster_master.qmd` (chunk permanova-pca); `R/permanova_donor.R` |
| Results, paragraph 12 | PC loadings by domain | `clustering/results/pca_loadings.csv` | `clustering/human_cluster_master.qmd` (chunk export-results) |
| Results, paragraph 12 | Two highly stable clusters | `clustering/results/supercluster_stability_summary.csv` | `clustering/supercluster_stability.R` |
| Results, paragraph 14 | Nearly all e-state 4 cells belong to the irregular component | `output/firing_properties/human_firing_component_by_estate.csv` | `scripts/component_concordance.R` |
| Results, paragraph 15 | Superficial LAMP5 mapped to e-state 3 | `clustering/patchseq/results/patchseq_landing_capped_counts.csv` | `clustering/patchseq/human_patchseq_master.qmd` (chunk prong1-landing) |
| Results, paragraph 15 | Deep FREM3 and RORB types mapped to e-state 4 | `clustering/patchseq/results/patchseq_landing_capped_counts.csv` | `clustering/patchseq/human_patchseq_master.qmd` (chunk prong1-landing) |
| Methods (Patch-seq) | Wedge 1: RORB vs FREM3 reference cells at common depth (749-1,455 um, 41 cells each), score by type after depth | `clustering/patchseq/results/patchseq_wedge_stats.csv` | `clustering/patchseq/human_patchseq_master.qmd` (chunk wedge-1) |
| Methods (Patch-seq) | Wedge 2: score identifies e-state 4 beyond soma depth (AUC; logistic regression, odds ratio per SD) | `clustering/patchseq/results/patchseq_wedge_stats.csv` | `clustering/patchseq/human_patchseq_master.qmd` (chunk wedge-2) |
| Results, paragraph 15 | Deep-type signature in classified e-state 4 neurons | `clustering/patchseq/results/patchseq_deep_type_scores.csv` (data release) | `clustering/patchseq/human_patchseq_master.qmd` (chunk prong2-endpoints) |
| Results, paragraph 15 | Superficial-type signature in classified e-state 3 neurons | `clustering/patchseq/results/patchseq_deep_type_scores.csv` (data release) | `clustering/patchseq/human_patchseq_master.qmd` (chunk prong2-endpoints) |
| Results, paragraph 16 | Frontal dataset referenced against temporal cortex | `data/Human_frontal_dataset.csv` (data release) | the data table itself |
| Discussion, paragraph 6 | Two-week-old mice correspond to middle childhood for many features | `output/age_equivalence/age_equivalence_curves.csv` | `hpc_boot/matlab/export_age_equivalence.m` |

