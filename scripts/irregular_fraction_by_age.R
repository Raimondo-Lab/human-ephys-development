# Fraction of human cells in the irregular firing component, per donor and against age, for each firing mixture and for cells irregular in all four.
# Inputs: output/component_assignment/human_<feature>_component_assignment.csv (per-cell calls) and data/Human_core_dataset.csv (age, donor, soma depth).
# Outputs: output/firing_properties/irregular_fraction_{cells,donors,curves}.csv, keyed by cell and donor index.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(splines) })
source(here::here("R", "functions.R"))

N_BOOT    <- 1000L                            # donor resamples for the 95% band
SEED      <- 20261113                         # set before each band's resamples
SPLINE_DF <- 3L                               # df of the natural spline in age
AGE_GRID  <- seq(0.5, 56, length.out = 200)   # ages (years) at which curve and band are evaluated
OUT_DIR   <- here::here("output", "firing_properties")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FEATURES <- c(isi_ratio = "Burst index", local_variation = "Local variation",
              max_freq = "Max firing frequency", max_ratio = "Max ratio")
PANEL_LABELS <- c(consensus_4of4 = "Irregular in all 4 features", FEATURES)

# ---- per-cell calls (component_label "high" = irregular) with age, donor and depth ----------
long <- bind_rows(lapply(names(FEATURES), function(f) {
  a <- read.csv(here::here("output", "component_assignment", paste0("human_", f, "_component_assignment.csv")))
  data.frame(CellSerial = a$CellSerial, feature = f, p_irregular = a$prob_high,
             irregular = as.integer(a$component_label == "high"))
}))
meta_all <- bind_rows(lapply(c("IsiRatio", "LocalVariation", "MaxFreq", "MaxRatio"), function(v)
  as.data.frame(load_human(v))[, c("CellSerial", "SubjectSerial", "Age", "SomaDepth")])) |> distinct()
long <- merge(long, meta_all, by = "CellSerial")
stopifnot(!anyNA(long$Age))
wide <- long |> group_by(CellSerial, SubjectSerial, Age, SomaDepth) |>
  summarise(n_features = n(), n_irregular = sum(irregular), .groups = "drop") |>
  mutate(consensus_4of4 = as.integer(n_features == 4 & n_irregular == 4))
donors <- unique(wide[, c("SubjectSerial", "Age")])
donors <- donors[order(donors$Age, donors$SubjectSerial), ]; donors$donor_index <- seq_len(nrow(donors))
message(sprintf("cells %d, donors %d", nrow(wide), nrow(donors)))

# ---- logistic regression of the call on ns(age), band from donor resamples ---------------------
smooth_fit <- function(d) {
  b <- ns(d$Age, df = SPLINE_DF); kn <- attr(b, "knots"); bk <- attr(b, "Boundary.knots")
  # ages outside the data range take the boundary value
  X <- function(a) cbind(1, ns(pmin(pmax(a, bk[1]), bk[2]), knots = kn, Boundary.knots = bk))
  fit1 <- function(dd) { g <- suppressWarnings(glm.fit(X(dd$Age), dd$y, family = binomial())); plogis(X(AGE_GRID) %*% g$coefficients) }
  by_donor <- split(seq_len(nrow(d)), d$SubjectSerial)
  set.seed(SEED)
  B <- replicate(N_BOOT, fit1(d[unlist(by_donor[sample(names(by_donor), replace = TRUE)]), ]))
  data.frame(age = AGE_GRID, frac = as.numeric(fit1(d)), lo = apply(B, 1, quantile, 0.025), hi = apply(B, 1, quantile, 0.975))
}
panel_data <- function(df) {
  d <- data.frame(Age = df$Age, SubjectSerial = df$SubjectSerial, y = df$irr)
  pd <- d |> group_by(SubjectSerial, Age) |> summarise(n = n(), n_irr = sum(y), frac = mean(y), .groups = "drop")
  list(donors = pd, curve = smooth_fit(d))
}
sets <- c(list(consensus_4of4 = transform(wide, irr = consensus_4of4)),
          lapply(setNames(names(FEATURES), names(FEATURES)), function(f) transform(long[long$feature == f, ], irr = irregular)))
PANEL <- lapply(sets, panel_data)

# ---- write ---------------------------------------------------------------------------------
per_feat <- long |> select(CellSerial, feature, p_irregular, irregular) |>
  pivot_wider(names_from = feature, values_from = c(p_irregular, irregular))
cells <- merge(wide, per_feat, by = "CellSerial") |> merge(donors[, c("SubjectSerial", "donor_index")], by = "SubjectSerial")
cells <- cells[order(cells$Age, cells$donor_index, cells$SomaDepth), ]; cells$cell_index <- seq_len(nrow(cells))
write.csv(cells[, c("cell_index", "donor_index", "Age", "SomaDepth", grep("^(p_irregular|irregular)_", names(cells), value = TRUE),
                    "n_features", "n_irregular", "consensus_4of4")],
          file.path(OUT_DIR, "irregular_fraction_cells.csv"), row.names = FALSE)
don <- bind_rows(lapply(names(PANEL), function(k) {
  x <- merge(PANEL[[k]]$donors, donors[, c("SubjectSerial", "donor_index")], by = "SubjectSerial")
  data.frame(panel = k, panel_label = PANEL_LABELS[[k]], donor_index = x$donor_index, age = x$Age,
             n_cells = x$n, n_irregular = x$n_irr, fraction_irregular = x$frac)
}))
write.csv(don[order(don$panel, don$age, don$donor_index), ],
          file.path(OUT_DIR, "irregular_fraction_donors.csv"), row.names = FALSE)
cur <- bind_rows(lapply(names(PANEL), function(k)
  data.frame(panel = k, panel_label = PANEL_LABELS[[k]], age = PANEL[[k]]$curve$age, fraction_fit = PANEL[[k]]$curve$frac,
             band_low_95 = PANEL[[k]]$curve$lo, band_high_95 = PANEL[[k]]$curve$hi)))
write.csv(cbind(cur, model = sprintf("logistic regression on ns(age, %d); band = %d donor resamples", SPLINE_DF, N_BOOT)),
          file.path(OUT_DIR, "irregular_fraction_curves.csv"), row.names = FALSE)
message(sprintf("4-of-4 irregular: %d of %d cells", sum(wide$consensus_4of4), nrow(wide)))
