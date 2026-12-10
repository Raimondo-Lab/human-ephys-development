# maxdvdtRatio vs IsiRatio per age category, split by firing mixture component and by supercluster, for the
# recorded cells and one matched simulated draw: the cells, fitted lines and Spearman correlations per group.
# Inputs: SHERPA's model bundles and generator data, clustering/results/, data/Human_core_dataset.csv.
# Outputs: sherpa/data/CJ_cells.csv, CJ_fits.csv and CJ_summary.csv.
#   Rscript sherpa/export_component_joint_data.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), ".."), winslash = "/") else getwd()
# SHERPA checkout: SHERPA_REPO, else the sibling folder SHERPA
SIM <- Sys.getenv("SHERPA_REPO", file.path(dirname(HPD), "SHERPA"))
ROOT <- file.path(HPD, "sherpa"); OUT <- file.path(ROOT, "data")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(glmmTMB); library(gamlss); library(gamlss.mx); library(splines)
})
source(file.path(SIM, "shiny_app/predict_bundle.R"))
source(file.path(SIM, "shiny_app/generate_population.R"))
source(file.path(SIM, "shiny_app/ap_stability.R"))
MB   <- file.path(SIM, "shiny_app/model_bundles")
SEED <- as.integer(Sys.getenv("SEED", "11"))
XV <- "maxdvdtRatio"; YV <- "IsiRatio"          # AP stability x firing
XG <- "maxdvdt_ratio"; YG <- "isi_ratio"        # their generator feature names
LV <- c("Infancy", "Childhood", "Adolescence", "Adulthood")
MIN_N <- 5                                      # smallest group with a correlation and a fitted line

feat_dirs   <- list.dirs(MB, recursive = FALSE, full.names = FALSE)
gen_bundles <- load_all_bundles(feat_dirs, "human", bundle_root = MB)
gen_data    <- readRDS(file.path(SIM, "shiny_app/generator_data.rds"))
proj <- readRDS(file.path(HPD, "clustering/results/projection_models.rds"))
ref  <- read.csv(file.path(HPD, "clustering/results/human_cluster_data.csv"), stringsAsFactors = FALSE)
feat21  <- names(proj$scale_center)
real_ok <- ref[complete.cases(ref[, feat21]) & !is.na(ref$dev_group), ]

## --- real cells: firing component + supercluster ---------------------------
isi_b   <- load_bundle("isi_ratio", "human", bundle_root = MB)
core_df <- read.csv(file.path(HPD, "data/Human_core_dataset.csv"), stringsAsFactors = FALSE)
pc_keys <- core_df$CellSerial[!is.na(core_df$IsiRatio)]
pc_int  <- posterior_component(isi_b)
stopifnot(length(pc_keys) == length(pc_int))
# posterior_component() codes 2 = irregular, 1 = regular
real_comp <- ifelse(pc_int == 2L, "irregular", "regular")[
  match(real_ok$CellSerial, pc_keys)]

## --- matched simulated draw -------------------------------------------------
sc0 <- data.frame(subject_id = real_ok$SubjectSerial, cell_id = real_ok$CellSerial,
                  age = real_ok$Age, soma_depth_um = real_ok$SomaDepth,
                  agecat = real_ok$AgeCat, stringsAsFactors = FALSE)
set.seed(SEED)
s1   <- .stage1_sample(sc0, gen_bundles, gen_data)
comp <- .assign_component(sc0, s1$normal_scores, gen_bundles, gen_data,
                          condition_on_passive = TRUE)
s2   <- .stage2_sample(sc0, comp, gen_bundles, gen_data, stage1_Z = s1$normal_scores)
vo   <- cbind(as.data.frame(s1$values_orig), as.data.frame(s2))

# the simulated cells are staged themselves, so each gets its own supercluster
source(file.path(ROOT, "stage_population.R"))
key2col <- c(input_resistance="Ri", tau="Tau", basevm="BaseVm", sag_ratio="SagRatio",
  rheobase="Rheobase", chronaxie="Chronaxie", threshold="Thresh01", amplitude="Amplitude01",
  halfwidth="Halfwidth01", maxdvdt="MaxDvdt01", mindvdt="MinDvdt01", thresh_ratio="threshRatio",
  amp_ratio="ampRatio", halfwidth_ratio="halfwidthRatio", maxdvdt_ratio="maxdvdtRatio",
  mindvdt_ratio="mindvdtRatio", isi_ratio="IsiRatio", local_variation="LocalVariation",
  max_freq="MaxFreq", max_ratio="MaxRatio", early_spike_proportion="EarlySpikeProportion")
syn <- vo; colnames(syn) <- key2col[colnames(syn)]
vars <- read.csv(file.path(HPD, "data/Vars2cluster.csv"), stringsAsFactors = FALSE)
logflag <- setNames(as.logical(vars$LogTransform)[match(feat21, vars$VariableNames)], feat21)
st <- stage_population(syn, age = sc0$age, agecat = sc0$agecat,
                       proj = proj, logflag = logflag, feat21 = feat21)

D <- rbind(
  data.frame(dataset = "real", AgeCat = real_ok$AgeCat, age = real_ok$Age,
             x = real_ok[[XV]], y = real_ok[[YV]], component = real_comp,
             burst = real_ok$dev_group == "e-state 4", stringsAsFactors = FALSE),
  data.frame(dataset = "sim", AgeCat = sc0$agecat, age = sc0$age,
             x = vo[[XG]], y = vo[[YG]], component = as.character(comp),
             burst = as.character(st$dev_group) == "e-state 4", stringsAsFactors = FALSE))
D <- D[is.finite(D$x) & is.finite(D$y) & D$AgeCat %in% LV & !is.na(D$component), ]
D$AgeCat <- factor(D$AgeCat, levels = LV)
write.csv(D, file.path(OUT, "CJ_cells.csv"), row.names = FALSE)

## --- per-group correlations and fitted lines --------------------------------
# Spearman correlation per group; the fitted lines, lm(log(y) ~ x), are a visual guide only
sp  <- function(d) if (nrow(d) >= MIN_N) as.numeric(cor(d$x, d$y, method = "spearman")) else NA_real_
fitline <- function(d, grp, split, ds, lv) {
  if (nrow(d) < MIN_N) return(NULL)
  m  <- lm(log(y) ~ x, data = d)                      # y is log-scaled on the plot
  xg <- seq(min(d$x), max(d$x), length.out = 60)
  data.frame(dataset = ds, AgeCat = lv, split = split, group = grp,
             x = xg, y = exp(predict(m, data.frame(x = xg))))
}
S <- list(); F <- list()
for (ds in c("real", "sim")) for (lv in LV) {
  d <- D[D$dataset == ds & D$AgeCat == lv, ]
  if (!nrow(d)) next
  di <- d[d$component == "irregular", ]; dr <- d[d$component == "regular", ]
  db <- d[d$burst, ];                    dn <- d[!d$burst, ]
  S[[length(S) + 1]] <- data.frame(dataset = ds, AgeCat = lv, n = nrow(d),
    rho_all = sp(d), rho_irr = sp(di), rho_reg = sp(dr),
    rho_burst = sp(db), rho_nonburst = sp(dn),
    pct_irr = 100 * mean(d$component == "irregular"), pct_burst = 100 * mean(d$burst))
  F[[length(F) + 1]] <- fitline(d,  "all",       "component", ds, lv)
  F[[length(F) + 1]] <- fitline(di, "irregular", "component", ds, lv)
  F[[length(F) + 1]] <- fitline(dr, "regular",   "component", ds, lv)
  F[[length(F) + 1]] <- fitline(d,  "all",       "burst",     ds, lv)
  F[[length(F) + 1]] <- fitline(db, "bursting",  "burst",     ds, lv)
  F[[length(F) + 1]] <- fitline(dn, "nonburst",  "burst",     ds, lv)
}
SS <- do.call(rbind, S); FF <- do.call(rbind, F[!vapply(F, is.null, logical(1))])
write.csv(SS, file.path(OUT, "CJ_summary.csv"), row.names = FALSE)
write.csv(FF, file.path(OUT, "CJ_fits.csv"),    row.names = FALSE)

cat(sprintf("seed %d | %d real + %d simulated cells\n",
            SEED, sum(D$dataset == "real"), sum(D$dataset == "sim")))
for (ds in c("real", "sim")) {
  cat(sprintf("\n--- %s: %s vs %s ---\n", ds, XV, YV))
  cat(sprintf("%-13s %4s %8s %9s %9s %9s %9s %7s %7s\n", "AgeCat", "n",
              "overall", "w/in irr", "w/in reg", "w/in bur", "w/in non", "%irr", "%burst"))
  for (lv in LV) {
    r <- SS[SS$dataset == ds & SS$AgeCat == lv, ]
    if (!nrow(r)) next
    f <- function(z) if (is.na(z)) "     -" else sprintf("%6.3f", z)
    cat(sprintf("%-13s %4d %8s %9s %9s %9s %9s %6.1f%% %6.1f%%\n", lv, r$n,
                f(r$rho_all), f(r$rho_irr), f(r$rho_reg), f(r$rho_burst),
                f(r$rho_nonburst), r$pct_irr, r$pct_burst))
  }
}
cat("\nwrote CJ_cells.csv, CJ_fits.csv, CJ_summary.csv\n")
