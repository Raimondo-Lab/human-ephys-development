# Recorded, bootstrap-averaged simulated and difference Spearman correlation matrices of the 21 clustering
# features from one fidelity-suite run, in one feature order, with their summary numbers and the colour ramp.
# Input: sherpa/output/<STORE_TAG>/stability_res.rds. Outputs (sherpa/data/): SC_featorder, SC_cormat_real,
# SC_cormat_sim, SC_cormat_diff, SC_meta and SC_divmap (.csv).
#   [STORE_TAG=<run folder>] Rscript --vanilla sherpa/export_stability_covariance_data.R

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), ".."), winslash = "/") else getwd()
ROOT  <- file.path(HPD, "sherpa")
OUT   <- file.path(ROOT, "data"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# run folder under sherpa/output/, and the quantile of |difference| written as diff_lim
STORE <- Sys.getenv("STORE_TAG", "stability")
CLIP  <- 0.95

res <- readRDS(file.path(ROOT, "output", STORE, "stability_res.rds"))
stopifnot(!is.null(res$real_cor), !is.null(res$sim_cor))

real <- res$real_cor
sim  <- res$sim_cor
stopifnot(identical(dimnames(real), dimnames(sim)))

# number of draws behind the simulated matrix
n_draws <- res$n_cor

# one complete-linkage feature order from the recorded matrix, applied to all three
ord <- hclust(as.dist((1 - real) / 2), method = "complete")$order
fo  <- colnames(real)[ord]
real <- real[fo, fo]; sim <- sim[fo, fo]
dif  <- sim - real

# r and mean |error| on the upper triangle, as in stability_suite.R
off <- upper.tri(real)
r_bootavg   <- cor(sim[off], real[off])
mad_bootavg <- mean(abs(dif[off]))

# the CLIP quantile of |difference|
diff_lim <- as.numeric(quantile(abs(dif[off]), CLIP))

# ---- palette ---------------------------------------------------------------
# The diverging ramp of the clustering component heatmap: ggcorrplot's blue / white / orange with
# each endpoint moved 35% of the way to full saturation (HSV) -> #478EC1 / white / #E45E19.
saturate_more <- function(hex, frac = 0.35) {
  h <- grDevices::rgb2hsv(grDevices::col2rgb(hex))
  grDevices::hsv(h["h", ], h["s", ] + (1 - h["s", ]) * frac, h["v", ])
}
div_cols <- c(saturate_more("#6D9EC1"), "white", saturate_more("#E46726"))

# 256-step ramp interpolated in Lab, as circlize::colorRamp2 does, with grDevices only
lab_ramp <- function(cols, n = 256) {
  lab <- grDevices::convertColor(t(grDevices::col2rgb(cols)) / 255,
                                 from = "sRGB", to = "Lab")
  at  <- seq(0, 1, length.out = nrow(lab))
  x   <- seq(0, 1, length.out = n)
  out <- sapply(1:3, function(k) approx(at, lab[, k], x)$y)
  rgb <- grDevices::convertColor(out, from = "Lab", to = "sRGB")
  pmin(pmax(rgb, 0), 1)
}
ramp <- lab_ramp(div_cols)
cat(sprintf("palette: %s / %s / %s\n", div_cols[1], div_cols[2], div_cols[3]))

# ---- write -----------------------------------------------------------------
wm <- function(m, f) write.table(m, file.path(OUT, f), sep = ",",
                                 row.names = FALSE, col.names = FALSE)
write.csv(data.frame(feature = fo), file.path(OUT, "SC_featorder.csv"), row.names = FALSE)
wm(real, "SC_cormat_real.csv")
wm(sim,  "SC_cormat_sim.csv")
wm(dif,  "SC_cormat_diff.csv")
write.csv(data.frame(red = ramp[, 1], green = ramp[, 2], blue = ramp[, 3]),
          file.path(OUT, "SC_divmap.csv"), row.names = FALSE)
write.csv(data.frame(store = STORE, n_draws = n_draws, n_feat = ncol(real),
                     r_bootavg = r_bootavg, mad_bootavg = mad_bootavg,
                     clip_q = CLIP, diff_lim = diff_lim),
          file.path(OUT, "SC_meta.csv"), row.names = FALSE)

cat(sprintf("store %s | %d draws | %d features\n", STORE, n_draws, ncol(real)))
cat(sprintf("r(real, sim) = %.3f | mean |error| = %.3f | diff p%.0f limit = %.3f\n",
            r_bootavg, mad_bootavg, 100 * CLIP, diff_lim))
cat("wrote SC_* to", OUT, "\n")
