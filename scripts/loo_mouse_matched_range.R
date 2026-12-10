# Scores the saved mouse leave-one-animal-out predictions only for cells from animals at or above the matched age, the mouse start of the brain-volume DTW fit window; nothing is refitted.
# Inputs: models/<feature>/mouse_{core,by_apnr}_loo_cv_data.rds and output/dtw/brainvol_scale_factor_TCV_cerebrum.csv.
# Outputs: output/loo/mouse_matched_range_scoring.csv (one row per feature, AP features at AP 1 and 10)
#          and output/loo/mouse_matched_range_medians.csv.

REPRO_TOL   <- 1e-9   # tolerance of the full-range score against the stats stored with each model
CUT_ROUNDED <- 6.3    # postnatal days: the matched age rounded to one decimal
OUT_DIR     <- here::here("output", "loo")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cut <- read.csv(here::here("output", "dtw", "brainvol_scale_factor_TCV_cerebrum.csv"))$fit_mouse_age_from   # postnatal days

feats <- data.frame(
  feature = c("input_resistance", "tau", "sag_ratio", "basevm", "rheobase", "chronaxie",
              rep(c("amplitude", "halfwidth", "maxdvdt", "mindvdt", "threshold"), each = 2),
              "ap_stability"),
  label = c("Input resistance", "Membrane time constant", "Sag ratio", "Resting Vm",
            "Rheobase", "Chronaxie",
            "AP amplitude", "AP amplitude", "AP half-width", "AP half-width",
            "AP upstroke", "AP upstroke", "AP downstroke", "AP downstroke",
            "AP threshold", "AP threshold", "AP stability index"),
  apnr = c(rep(NA, 6), rep(c("1", "10"), 5), NA),
  stringsAsFactors = FALSE
)
feats$file <- ifelse(is.na(feats$apnr),
                     file.path("models", feats$feature, "mouse_core_loo_cv_data.rds"),
                     file.path("models", feats$feature, "mouse_by_apnr_loo_cv_data.rds"))
# The mouse sag ratio model has no age term, so its R² is not prediction from age.
feats$no_age_term <- feats$feature == "sag_ratio"

score <- function(d) {
  r <- cor(d$observed, d$predicted)
  c(n_cells = nrow(d), n_animals = length(unique(d$SubjectSerial)),
    r = r, r2 = r^2, rmse = sqrt(mean((d$observed - d$predicted)^2)))
}

rows <- lapply(seq_len(nrow(feats)), function(i) {
  f <- feats[i, ]
  x <- readRDS(here::here(f$file))
  d <- x$loo_df
  st <- x$stats
  if (!is.na(f$apnr)) {
    d <- d[d$APnr == f$apnr, ]
    st <- st[st$APnr == f$apnr, ]
  }
  # Check: scored on all cells, the predictions reproduce the stats stored with the model.
  full <- score(d)
  if (abs(full[["r2"]] - st$r2) > REPRO_TOL || abs(full[["rmse"]] - st$rmse) > REPRO_TOL ||
      full[["n_cells"]] != st$n_cells)
    stop("full-range score does not reproduce the stored stats: ", f$feature, " ", f$apnr)
  m <- d[d$Age >= cut, ]
  mm <- score(m)
  data.frame(
    feature = f$feature, label = f$label, apnr = f$apnr, no_age_term = f$no_age_term,
    scale = st$scale,
    matched_n_cells = mm[["n_cells"]], matched_n_animals = mm[["n_animals"]],
    matched_youngest_age = min(m$Age),
    matched_r = mm[["r"]], matched_r2 = mm[["r2"]],
    matched_rmse = mm[["rmse"]],
    cells_between_6.3_and_cut = sum(d$Age >= CUT_ROUNDED & d$Age < cut),
    stringsAsFactors = FALSE
  )
})
res <- do.call(rbind, rows)

# Median over the 12 features scored at AP 1, without mouse sag ratio (shown as n.a.).
shown11 <- (is.na(res$apnr) | res$apnr == "1") & !res$no_age_term
med <- data.frame(
  set = "11 features shown (AP 1, sag ratio n.a.)",
  matched_r2 = median(res$matched_r2[shown11])
)

write.csv(res, file.path(OUT_DIR, "mouse_matched_range_scoring.csv"), row.names = FALSE)
write.csv(med, file.path(OUT_DIR, "mouse_matched_range_medians.csv"), row.names = FALSE)

print(res[, c("label", "apnr", "matched_r2", "matched_rmse", "matched_n_cells", "matched_n_animals")],
      digits = 3)
print(med, digits = 3)
cat("cut", cut, "| youngest kept", min(res$matched_youngest_age),
    paste0("| cells between P", CUT_ROUNDED, " and cut"), sum(res$cells_between_6.3_and_cut), "\n")
