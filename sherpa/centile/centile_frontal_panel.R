# Human frontal cells scored against the temporal reference (SHERPA's bundles) for BaseVm, Ri, Tau and Rheobase:
# strict-MLE offset, centiles, aligned values, mean trajectory, centile trend, an ns(age, DF) shape test of the
# calibrated z, and offset and spread statistics, with the offset and spread calibrated on all cells.
# Input: data/Human_frontal_dataset.csv.
# Outputs (sherpa/centile/): <PFX>_<feature>_{refbands,cells,devtraj,trend}.csv and <PFX>_index.csv.
#   Rscript sherpa/centile/centile_frontal_panel.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), "..", ".."), winslash = "/") else getwd()
# SHERPA checkout: SHERPA_REPO, else the sibling folder SHERPA
SIM <- Sys.getenv("SHERPA_REPO", file.path(dirname(HPD), "SHERPA"))
HPD_T <- file.path(HPD, "sherpa/centile")
suppressPackageStartupMessages({ library(glmmTMB); library(splines) })
source(file.path(SIM, "shiny_app/predict_bundle.R"))
source(file.path(HPD_T, "centile_core.R"))

DEPTH_REF <- 700; DF <- 2; probs <- c(.05,.15,.25,.35,.5,.65,.75,.85,.95)   # depth of the reference bands (um); ns(age) df, as in the human reference; centiles
Z95 <- 1.96                                               # normal quantile of the 95% CI of the centile trend
PFX   <- "PANEL"                                        # prefix of the output files
FEATS <- list(BaseVm   = c(bundle="basevm",           col="BaseVm"),
              Ri       = c(bundle="input_resistance", col="Ri"),
              Tau      = c(bundle="tau",              col="Tau"),
              Rheobase = c(bundle="rheobase",         col="Rheobase"))
fr <- read.csv(file.path(HPD, "data/Human_frontal_dataset.csv"))
idx <- list()

for (nm in names(FEATS)) {
  bd <- FEATS[[nm]]["bundle"]; col <- FEATS[[nm]]["col"]
  b  <- load_bundle(bd, "human", bundle_root = file.path(SIM, "shiny_app/model_bundles"))
  d  <- fr[complete.cases(fr[, c("Age", col, "SomaDepth")]), ]
  D  <- data.frame(age = d$Age, value = d[[col]], depth = d$SomaDepth, subject = as.character(d$SubjectSerial))
  D  <- D[is.finite(.fit_scale(b, D$value)), ]   # drop values the fit scale can't take (e.g. a 0 -> log)

  cal <- calibrate(b, D$value, D$age, D$depth, use_scale = TRUE,   # offset and spread, all cells
                   method = "mle", subject = D$subject)
  sc  <- score(b, D$value, D$age, D$depth, cal)
  D$z <- sc$z; D$centile <- 100 * sc$centile
  pr  <- ref_params(b, D$age, DEPTH_REF)
  D$value_aligned <- back_transform_mean(pr$mu + D$z * pr$sd_tot, b)
  p <- signif(anova(glmmTMB(z ~ 1 + (1|subject), D, family = gaussian()),
                    glmmTMB(z ~ ns(age, DF) + (1|subject), D, family = gaussian()))$`Pr(>Chisq)`[2], 2)

  A_LO <- min(b$dat$Age); A_HI <- max(b$dat$Age); pad <- 0.05 * (max(D$age) - min(D$age))
  ag <- seq(max(A_LO, min(D$age) - pad), min(A_HI, max(D$age) + pad), length.out = 300); P <- ref_params(b, ag, DEPTH_REF)
  bands <- sapply(probs, function(q) back_transform_mean(P$mu + qt(q, P$df) * P$sd_tot, b))   # native scale (log or identity)
  rb <- data.frame(age = ag, bands); names(rb) <- c("age", sprintf("p%02d", round(probs*100)))
  write.csv(rb, file.path(HPD_T, sprintf("%s_%s_refbands.csv", PFX, nm)), row.names = FALSE)
  write.csv(data.frame(age = D$age, value_aligned = D$value_aligned, centile = D$centile),
            file.path(HPD_T, sprintf("%s_%s_cells.csv", PFX, nm)), row.names = FALSE)

  ## mean trajectory of the aligned fit-scale values (dev_curve())
  D$fs <- .fit_scale(b, D$value_aligned)
  agt2 <- seq(min(D$age), max(D$age), length.out = 160)
  dv <- dev_curve(b, D$fs, D$age, D$subject, DF, agt2)
  write.csv(dv, file.path(HPD_T, sprintf("%s_%s_devtraj.csv", PFX, nm)), row.names = FALSE)

  ## centile trend: ns(age, DF) mixed model with 95% CI
  agt <- seq(min(D$age), max(D$age), length.out = 160)
  mc  <- glmmTMB(centile ~ ns(age, DF) + (1|subject), D, family = gaussian())
  prd <- predict(mc, newdata = data.frame(age = agt, subject = D$subject[1]),
                 re.form = NA, se.fit = TRUE, allow.new.levels = TRUE)
  write.csv(data.frame(age = agt, trend = prd$fit, lo = prd$fit - Z95*prd$se.fit, hi = prd$fit + Z95*prd$se.fit),
            file.path(HPD_T, sprintf("%s_%s_trend.csv", PFX, nm)), row.names = FALSE)

  ## offset and spread vs the reference, on all cells
  st_f <- ref_stats(b, D$value, D$age, D$depth, D$subject)
  idx[[nm]] <- data.frame(feat = nm, p = p, ncell = nrow(D), nsubj = length(unique(D$subject)),
    calscale = cal$scale,
    df = DF, is_log = as.integer(st_f$is_log),
    off_full  = st_f$offset, poff_full  = st_f$p_offset, sd_full  = st_f$sd_ratio, psd_full  = st_f$p_sd)
  cat(sprintf("%-9s: shape p=%-6s | calib scale %.2f | offset %+.3f(p=%.2g) | SD %.2f(p=%.2g)\n",
              nm, p, cal$scale, st_f$offset, st_f$p_offset, st_f$sd_ratio, st_f$p_sd))
}
write.csv(do.call(rbind, idx), file.path(HPD_T, sprintf("%s_index.csv", PFX)), row.names = FALSE)
cat(sprintf("exported %s_index.csv + %s_{feat}_{refbands,cells,devtraj,trend}.csv\n", PFX, PFX))
