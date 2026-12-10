# AGENTS.md: a guide to this repository for AI assistants

This file and the pages in `docs/` give an AI assistant, or a person, what is needed to work
with this repository: what it is, where things are, how to find and reproduce a reported
result, and a test run. `README.md` is the reference (contents, run order, environment,
runtimes); this guide points into it.

## What this repository is

The analysis code of *Human neurons undergo protracted functional maturation into adulthood*
(Verhoog et al.), from the per-cell feature tables of human and mouse layer 2/3 pyramidal
neurons to every model, number and table the paper reports: the models of 22
electrophysiological features, their bootstrap, the maturation peaks, the age mapping and
time warping between species, the allometry, the clustering and staging of the human neurons,
the Patch-seq projection, and the analyses of the SHERPA population simulator. SHERPA itself
(the app and the simulator) is archived separately; the SHERPA analyses here need that
archive (`README.md`, Run order, step 8).

## Which copy you have

The data tables (`data/`), the fitted models (`models/`) and the output files with one row per
cell come with the data. If `data/` holds only `MANIFEST.csv`, `README.md` and the
third-party files, this is a code-only copy: the code can be read, and the rendered reports
in `reports/` show what it does on the data, but nothing that reads the tables can run.
`data/README.md` says where the data are.

## Where things are

| Question | Where |
|---|---|
| Where a reported number, table or figure statistic comes from | `RESULTS.md`: for each, the place in the paper, the file that holds it and the code that writes it |
| How a feature's model was built, and its fit | the report `reports/<species>/<species>_analysis_<feature>.html`, rendered from `features/<feature>/<species>_analysis_<feature>.qmd` |
| The names the paper uses for the features | `FEATURE_NAMES.md` (for example, the code's `isi_ratio` is the burst index) |
| A model's parameters | `output/<species>_core_parameters/<feature>.csv` |
| The fitted models | `models/<feature>/<species>_core_bundle.rds` ([docs/models.md](docs/models.md)) |
| The order of the analyses | `README.md`, Run order |
| The input tables | `data/README.md` and `data/MANIFEST.csv` (with checksums) |
| The seeds | `release/seeds_used.csv`; the bootstrap runs in `hpc_boot/sbatch/manifests/paper_runs.csv` |

[docs/recipes.md](docs/recipes.md) answers common questions step by step.

## Environment

R 4.5.2 with the packages in `renv.lock` (`renv::restore()`), Quarto, and MATLAB R2024b for
the maturation, age-mapping, time-warping and allometry steps; the SHERPA analyses run with
R 4.4.2. The bootstrap and the MATLAB stages are run on a Slurm cluster in the paper; all
other steps run on a workstation (`README.md`, Environment).

## Test run

With the data in `data/` and the R packages restored, from the repository root:

1. Keep a copy of `output/human_core_parameters/input_resistance.csv` and
   `output/mouse_core_parameters/input_resistance.csv`.
2. `Rscript render_all.R input_resistance` renders the human and mouse input-resistance
   notebooks (about three minutes on a laptop). They write the fitted models to
   `models/input_resistance/`, the parameter tables to `output/`, and the reports to
   `reports/`.
3. Compare the new parameter tables with the copies. On the environment of the paper's runs
   (R 4.5.2 on Linux) they are identical; other platforms can give small differences.
4. Open `reports/human/human_analysis_input_resistance.html` and look at the Trajectories
   section: the fit on the fitted and on the original scale.

Without the data, the test is to follow one result through `RESULTS.md` to its file and
code, as in the first recipe of [docs/recipes.md](docs/recipes.md).

## Working rules

- To reproduce a result, run the code `RESULTS.md` names, with the settings and seeds it
  uses (`release/seeds_used.csv`); the steps before it in the run order must have run.
- The figures of the paper are not drawn by this code. The notebooks draw their own plots of
  each fit, and the tables behind every figure statistic are in `output/` (see `RESULTS.md`).
- The release starts at the per-cell feature tables in `data/`.
- Subject and cell codes are pseudonymous (`SubjectSerial`, `CellSerial`).
