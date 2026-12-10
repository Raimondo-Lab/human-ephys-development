# Shared set-up of the SHERPA fidelity suite: sources the generator and the suite, loads the
# human model bundles, generator data and projection, and the recorded cells staged as in the
# simulations. Sourced by sherpa/run_stability.R.
if (!exists("HPD")) HPD <- normalizePath(".", winslash = "/")   # repository root
SIM  <- Sys.getenv("SHERPA_REPO", file.path(dirname(HPD), "SHERPA"))
ROOT <- file.path(HPD, "sherpa")

suppressPackageStartupMessages({ library(mclust); library(FNN) })
source(file.path(SIM, "shiny_app/predict_bundle.R"))
source(file.path(SIM, "shiny_app/generate_population.R"))
source(file.path(ROOT, "example_seed.R"))         # EXAMPLE_SEED
source(file.path(ROOT, "stage_population.R"))     # stage_population(), project_all_pcs(), DEV_LEVELS
source(file.path(ROOT, "bootstrap_harness.R"))    # gen_matched()
source(file.path(ROOT, "stability_suite.R"))
features <- list.dirs(file.path(SIM, "shiny_app/model_bundles"), recursive = FALSE, full.names = FALSE)
bundles  <- load_all_bundles(features, "human", bundle_root = file.path(SIM, "shiny_app/model_bundles"))

gen_data <- readRDS(file.path(SIM, "shiny_app/generator_data.rds"))
proj <- readRDS(file.path(HPD, "clustering/results/projection_models.rds"))
ref  <- read.csv(file.path(HPD, "clustering/results/human_cluster_data.csv"), stringsAsFactors = FALSE)
vars <- read.csv(file.path(HPD, "data/Vars2cluster.csv"), stringsAsFactors = FALSE)
feat21  <- names(proj$scale_center)
logflag <- setNames(as.logical(vars$LogTransform)[match(feat21, vars$VariableNames)], feat21)
key2col <- c(input_resistance="Ri", tau="Tau", basevm="BaseVm", sag_ratio="SagRatio",
  rheobase="Rheobase", chronaxie="Chronaxie", threshold="Thresh01", amplitude="Amplitude01",
  halfwidth="Halfwidth01", maxdvdt="MaxDvdt01", mindvdt="MinDvdt01", thresh_ratio="threshRatio",
  amp_ratio="ampRatio", halfwidth_ratio="halfwidthRatio", maxdvdt_ratio="maxdvdtRatio",
  mindvdt_ratio="mindvdtRatio", isi_ratio="IsiRatio", local_variation="LocalVariation",
  max_freq="MaxFreq", max_ratio="MaxRatio", early_spike_proportion="EarlySpikeProportion")
real_ok <- ref[complete.cases(ref[, feat21]) & !is.na(ref$dev_group), ]

# Re-cuts the recorded cells' continuum stages by rank of their stored pseudotime at 0.25 / 0.65, the
# rule stage_population() applies to the simulated cells; the bursting stage is kept.
isb <- real_ok$dev_group == "e-state 4"
z   <- (rank(real_ok$Pseudotime[!isb], ties.method = "first") - 0.5) / sum(!isb)
real_ok$dev_group[!isb] <- as.character(cut(z, c(-Inf, 0.25, 0.65, Inf),
                                            labels = DEV_LEVELS[1:3], include.lowest = TRUE))
