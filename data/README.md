# Data

The data tables are not part of the code repository; they come with the data release.
This folder carries `MANIFEST.csv`, which lists every file of the data release with its
SHA-256 checksum, and each table with its dimensions, so a copy of the data can be checked
against the files the results were produced from. The checksums of the tables are computed
with line endings normalised to LF, so they match on any platform; the brain-volume workbook
is checksummed byte for byte. To run the code, place the tables in this folder;
`render_all.R` checks their presence and checksums before rendering.

Subject and cell identifiers are pseudonymous codes (`SubjectSerial`, `CellSerial`); they
carry no personal information. The loaders in `R/functions.R` show which columns each
notebook uses.

## Core datasets (temporal cortex)

| File | Contents | Read by |
|---|---|---|
| `Human_core_dataset.csv` | One row per human neuron of the core cohort (584): subject and cell codes, dataset, sex, age, age category, brain area, soma depth, clinical covariates (etiology, years of epilepsy, onset age) and the single-value features (`Ri`, `Tau`, `SagRatio`, `Rheobase`, `BaseVm`, `Chronaxie`, `IsiRatio`, `LocalVariation`, `MaxFreq`, `MaxRatio`, `EarlySpikeProportion`, and others). | the human feature notebooks, the clustering notebook, `scripts/` |
| `Human_core_ap_stats.csv` | One row per human neuron (488): action-potential waveform properties per AP number (`Amplitude01` ..., `Halfwidth01` ..., `MaxDvdt01` ..., `MinDvdt01` ..., `Thresh01` ...), the late-over-early ratios and the AP-stability index `APstabilityPCA` (see `R/ap_stability.R`). | the human AP waveform, ratio and AP-stability notebooks |
| `Mouse_core_dataset.csv` | One row per mouse neuron of the core cohort (151): subject and cell codes, dataset, age (postnatal days), age category, brain area, layer, soma depth and the single-value features. | the mouse feature notebooks |
| `Mouse_core_ap_stats.csv` | The mouse counterpart of `Human_core_ap_stats.csv` (151). | the mouse AP waveform, ratio and AP-stability notebooks |

## Extensions and comparison datasets

| File | Contents | Read by |
|---|---|---|
| `Human_additional_infant.csv` | Additional infant neurons (73: 67 from Barzó et al., eLife 2025, DANDI 001281, and 6 from this study) that extend the age range of resting potential, input resistance, time constant and rheobase. | the infant sections of those four human notebooks; `scripts/table_s2_datasets.R` |
| `Human_frontal_dataset.csv` | Human frontal-cortex neurons (192). | `sherpa/referencing_stats.R`, `scripts/table_s2_datasets.R` |
| `human_frontal_cortex_dataset.csv` | The same frontal neurons in the column format of the SHERPA referencing tool. | SHERPA referencing |
| `test_control_example.csv` | Example test and control cohort for the referencing analysis (109 neurons). | `sherpa/referencing_stats.R` |
| `mouse_frontal_cortex_dataset.csv`, `mouse_visual_cortex_dataset.csv` | Mouse neurons from frontal (52) and visual (60) cortex. | `scripts/table_s2_datasets.R` |
| `mouse_auditory_cortex_counts.csv` | Cells (199), animals (50) and age range of the mouse auditory-cortex neurons, whose cell-level values are not included. | `scripts/table_s2_datasets.R` |
| `Human_patchseq_dataset.csv`, `Human_patchseq_ap_stats.csv` | The human MTG Patch-seq reference (318 neurons; Berg et al., Nature 598, 151-158, 2021) with transcriptomic type, in the feature format of this study. Its use follows the terms of the original data release. | `clustering/patchseq/human_patchseq_master.qmd` |

## Inputs of single analyses

| File | Contents | Read by |
|---|---|---|
| `Vars2cluster.csv` | The features of the clustering: domain, log transform, polarity and whether each is in the clustering feature set. | `clustering/human_cluster_master.qmd`, `clustering/patchseq/human_patchseq_master.qmd` |
| `Human_ap_stability_coef.csv`, `Mouse_ap_stability_coef.csv` | Coefficients of the AP-stability index: centre, scale and PC1 loading of each ratio. | `R/ap_stability.R` (the definition of the index; Extended Data Fig. 3e) |
| `Human_histology_temporal.csv` | Cortical thickness (depth of the white-matter border) and layer 2/3 thickness per donor (64 donors). | `scripts/histology_stats.R` |
| `Human_io_curve_fits.csv` | Input-output (f-I) curve fits per neuron. | `features/io_curves/human_analysis_io_curves.qmd` |
| `Human_resonance_impedance.csv`, `Human_resonance_impedance_profiles.csv` | Resonance features (resonant and cutoff frequency, impedance) and impedance profiles per neuron. | `features/resonance/human_analysis_resonance.qmd`, `scripts/resonance_age_depth.R` |
| `Human_inst_freq_traces.csv` | Normalised instantaneous firing frequency along the spike train, per neuron. | figure table |
| `figure1_example_cells.csv` | The example neurons shown per feature. | figure table |

## Third-party files

`Human_barzo_dandi_crosswalk.csv` links the pseudonymous subject and cell codes of this study
to the identifiers of the same recordings in the public DANDI archive.

`brain_volume/Fitted_Curves_TCV.xlsx` is the human brain volume trajectory used in the
manuscript. It holds the population-level fitted curves of total cerebrum volume from the
lifespan brain charts of Bethlehem, Seidlitz, White et al., *Brain charts for the human
lifespan*, Nature 604, 525-533 (2022), https://doi.org/10.1038/s41586-022-04554-y. The table
was generated with the code and fitted model the authors share at
https://github.com/brainchart/Lifespan, which is licensed CC BY-NC-ND 4.0. The MATLAB code
reads it from this folder.

| Column | Meaning |
|---|---|
| `AgeTransformed` | Natural logarithm of age in days after conception, the age scale of the brain chart models. |
| `UntransformedAge` | The same age in years relative to birth, taking birth at 280 days after conception (negative values are prenatal). |
| `Male`, `Female` | Median fitted total cerebrum volume, in units of 10,000 mm³ (multiply by 10 for cm³). |
