# Statistics of Supplementary Fig. 1: cortical and L2/3 thickness of temporal cortex against age
# (least-squares line), paediatric against adult L2/3 thickness (Kolmogorov-Smirnov test) and
# thickness by etiology group (glmmTMB, emmeans, Tukey). Input: data/Human_histology_temporal.csv
# (one row per donor). Output: CSVs in output/human_histology/.
#   Rscript scripts/histology_stats.R      (from the repository root)

suppressPackageStartupMessages({
  library(glmmTMB)
  library(emmeans)
})

OUT_DIR   <- "output/human_histology"
PAED_MAX  <- 12   # paediatric: age < 12 y
ADULT_MIN <- 20   # adult: age >= 20 y

h <- read.csv("data/Human_histology_temporal.csv", stringsAsFactors = FALSE, na.strings = "")
# Thickness (um): cortical = depth of the white-matter border; L2/3 = L4 border minus L1 border.
h$cortical_thickness <- h$AvgOfCorticalDepthWM
h$l23_thickness      <- h$AvgOfCorticalThicknessL2and3
measures <- c("cortical_thickness", "l23_thickness")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
sig <- function(d) { n <- vapply(d, is.numeric, logical(1)); d[n] <- lapply(d[n], signif, 6); d }

# Thickness against age: least-squares line, thickness ~ age
age_fits <- do.call(rbind, lapply(measures, function(v) {
  d <- h[is.finite(h[[v]]) & is.finite(h$AgeSurgery), ]
  s <- summary(lm(d[[v]] ~ d$AgeSurgery))
  data.frame(measure = v, n = nrow(d),
             slope_um_per_year = s$coefficients[2, 1], slope_se = s$coefficients[2, 2],
             slope_t = s$coefficients[2, 3], slope_p = s$coefficients[2, 4],
             intercept_um = s$coefficients[1, 1],
             r_squared = s$r.squared, adj_r_squared = s$adj.r.squared)
}))
write.csv(sig(age_fits), file.path(OUT_DIR, "histology_thickness_vs_age.csv"), row.names = FALSE)

# The same lines on an age grid over each measure's donor ages, with 95% confidence bands
# (drawn by scripts/plot_histology_si1.R)
age_curves <- do.call(rbind, lapply(measures, function(v) {
  d <- h[is.finite(h[[v]]) & is.finite(h$AgeSurgery), ]
  m <- lm(thickness ~ age, data = data.frame(thickness = d[[v]], age = d$AgeSurgery))
  g <- data.frame(age = seq(min(d$AgeSurgery), max(d$AgeSurgery), length.out = 101))
  pr <- predict(m, g, interval = "confidence", level = 0.95)
  data.frame(measure = v, age = g$age, fit_um = pr[, "fit"],
             lower_95 = pr[, "lwr"], upper_95 = pr[, "upr"])
}))
write.csv(sig(age_curves), file.path(OUT_DIR, "histology_thickness_vs_age_curves.csv"), row.names = FALSE)

# Paediatric against adult L2/3 thickness: two-sample Kolmogorov-Smirnov test, with the
# asymptotic P as MATLAB's kstest2 computes it
ks_matlab <- function(x, y) {
  D <- unname(suppressWarnings(stats::ks.test(x, y))$statistic)
  ne <- length(x) * length(y) / (length(x) + length(y))
  lambda <- max((sqrt(ne) + 0.12 + 0.11 / sqrt(ne)) * D, 0)
  j <- 1:101
  p <- min(max(2 * sum((-1)^(j - 1) * exp(-2 * lambda^2 * j^2)), 0), 1)
  c(D = D, p = p)
}
v <- h$l23_thickness
x <- v[is.finite(v) & h$AgeSurgery < PAED_MAX]
y <- v[is.finite(v) & h$AgeSurgery >= ADULT_MIN]
k <- ks_matlab(x, y)
ks <- data.frame(measure = "l23_thickness",
                 group1 = sprintf("age < %g y", PAED_MAX), group2 = sprintf("age >= %g y", ADULT_MIN),
                 n1 = length(x), n2 = length(y), ks_D = k[["D"]], p_asymptotic = k[["p"]])
write.csv(sig(ks), file.path(OUT_DIR, "histology_ks_paediatric_adult.csv"), row.names = FALSE)

# Etiology: thickness ~ age + EtiologyGrpHisto (Gaussian, FCD as reference; group OTH and
# donors without a group left out), estimated marginal means and Tukey-adjusted pairs
models <- list(); emms <- list(); tukeys <- list()
for (v in measures) {
  d <- h[is.finite(h[[v]]) & is.finite(h$AgeSurgery) & !is.na(h$EtiologyGrpHisto) &
           h$EtiologyGrpHisto != "OTH", ]
  d$EtiologyGrpHisto <- relevel(factor(d$EtiologyGrpHisto), ref = "FCD")
  d$thickness <- d[[v]]
  m <- glmmTMB(thickness ~ AgeSurgery + EtiologyGrpHisto, data = d, family = gaussian())
  co <- summary(m)$coefficients$cond
  em <- emmeans(m, ~ EtiologyGrpHisto)
  e  <- as.data.frame(summary(em, infer = c(TRUE, FALSE)))
  tk <- as.data.frame(pairs(em, adjust = "tukey"))
  ng <- table(d$EtiologyGrpHisto)
  models[[v]] <- data.frame(measure = v, n = nrow(d),
                            groups = paste(sprintf("%s %d", names(ng), as.integer(ng)), collapse = "; "),
                            age_estimate_um_per_year = co["AgeSurgery", 1],
                            age_se = co["AgeSurgery", 2], age_p = co["AgeSurgery", 4],
                            min_tukey_p = min(tk$p.value), aic = AIC(m))
  emms[[v]] <- data.frame(measure = v, EtiologyGrpHisto = as.character(e$EtiologyGrpHisto),
                          n = as.integer(ng[as.character(e$EtiologyGrpHisto)]),
                          emmean_um = e$emmean, se = e$SE,
                          lower_95 = e[[grep("lower", names(e), value = TRUE)[1]]],
                          upper_95 = e[[grep("upper", names(e), value = TRUE)[1]]])
  stat_col <- intersect(c("t.ratio", "z.ratio"), names(tk))[1]
  tukeys[[v]] <- data.frame(measure = v, contrast = as.character(tk$contrast),
                            estimate_um = tk$estimate, se = tk$SE,
                            statistic = tk[[stat_col]], p_tukey = tk$p.value)
}
write.csv(sig(do.call(rbind, models)), file.path(OUT_DIR, "histology_etiology_models.csv"), row.names = FALSE)
write.csv(sig(do.call(rbind, emms)),   file.path(OUT_DIR, "histology_etiology_emmeans.csv"), row.names = FALSE)
write.csv(sig(do.call(rbind, tukeys)), file.path(OUT_DIR, "histology_etiology_tukey.csv"), row.names = FALSE)

print(sig(age_fits), row.names = FALSE)
print(sig(ks), row.names = FALSE)
print(sig(do.call(rbind, models))[, c("measure", "n", "groups", "age_estimate_um_per_year", "age_p", "min_tukey_p")],
      row.names = FALSE)
