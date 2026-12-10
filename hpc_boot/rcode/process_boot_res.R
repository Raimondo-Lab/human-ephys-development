# Summarises one bootstrap result file (hpc_boot/boot_res/*.RData) into the CSVs read by the
# MATLAB analyses (hpc_boot/processed_boot_res/): each converged replicate's curves are
# spline-interpolated onto a 1000-point age grid and summarised pointwise (mean, 95% interval).
#   Rscript hpc_boot/rcode/process_boot_res.R <boot_res_file.RData> [out_dir]

suppressPackageStartupMessages({ library(stats) })

N_FINE <- 1000L                 # points of the output age grid
PROBS  <- c(0.025, 0.975)       # 95% percentile interval

# pointwise mean + percentile CI of a (replicates x age) matrix
agg <- function(M) list(
  mean = colMeans(M, na.rm = TRUE),
  lo   = apply(M, 2, quantile, probs = PROBS[1], na.rm = TRUE, names = FALSE),
  hi   = apply(M, 2, quantile, probs = PROBS[2], na.rm = TRUE, names = FALSE)
)

# A replicate is kept if it produced a curve and converged (pdHess / gamlss converged).
keep_converged <- function(x) isTRUE(x$success) && isTRUE(x$converged)

# The first n_target converged replicates (all converged ones when fewer converged).
take_converged <- function(fit_res, n_target) {
  conv <- Filter(keep_converged, fit_res)
  if (length(conv) > n_target) conv <- conv[seq_len(n_target)]
  conv
}

# "Ringing" (over-fitted, wavy) curves: counts the turning points whose swing from the
# previous extreme exceeds RING_MIN_PROM x the curve's range, and flags a curve with more
# than RING_MAX_TURNS. Same rule as hpc_boot/matlab/is_ringing.m, on the original scale.
# Longer curves are first thinned to RING_N_POINTS points.
RING_MIN_PROM <- 0.03; RING_MAX_TURNS <- 2L
RING_N_POINTS <- 250L
count_turns <- function(y, min_prom = RING_MIN_PROM) {
  y <- y[is.finite(y)]; n <- length(y)
  if (n < 3L) return(0L)
  rng <- max(y) - min(y)
  if (!is.finite(rng) || rng <= 0) return(0L)
  thr <- min_prom * rng
  turns <- 0L; trend <- 0L; ext <- y[1]
  for (i in 2:n) {
    if (trend >= 0L && y[i] > ext) { ext <- y[i]; trend <-  1L; next }
    if (trend <= 0L && y[i] < ext) { ext <- y[i]; trend <- -1L; next }
    if (trend ==  1L && (ext - y[i]) >= thr) { turns <- turns + 1L; trend <- -1L; ext <- y[i] }
    else if (trend == -1L && (y[i] - ext) >= thr) { turns <- turns + 1L; trend <-  1L; ext <- y[i] }
  }
  turns
}
is_ringing_curve <- function(y_orig) {
  m <- length(y_orig)
  if (m > RING_N_POINTS) y_orig <- y_orig[round(seq(1, m, length.out = RING_N_POINTS))]
  count_turns(y_orig) > RING_MAX_TURNS
}

# Right-open age bins of the per-cell metadata: human 2, 12, 20 years; mouse P7 (end of
# the neonatal week), P21 (weaning), P60 (adult).
age_category_spec <- function(species) {
  if (identical(species, "mouse"))
    list(breaks = c(-Inf, 7, 21, 60, Inf),
         labels = c("Neonate", "Juvenile", "Adolescent", "Adult"))        # postnatal days
  else
    list(breaks = c(-Inf, 2, 12, 20, Inf),
         labels = c("Infant", "Childhood", "Adolescence", "Adulthood"))   # years
}

# Total random-intercept variance of a glmmTMB model on the fit scale (sigma^2_subject +
# sigma^2_cell for the nested AP models); 0 when there is none or it cannot be read.
re_variance <- function(model) {
  v <- tryCatch({
    vc <- glmmTMB::VarCorr(model)$cond
    if (is.null(vc) || !length(vc)) 0 else
      sum(vapply(vc, function(z) sum(attr(z, "stddev")^2), numeric(1)))
  }, error = function(e) NA_real_)
  if (length(v) != 1L || is.na(v)) 0 else v
}

# Summary of a core-style variant (core, ap1, ap10): mean and variance curves on both
# scales, the mean derivative on the original scale, and the layer curves when the model
# has a soma-depth term.
process_full_model <- function(br) {
  meta <- br$meta

  ag    <- meta$age_grid                                 # native 100-pt (scaled)
  agef  <- seq(min(ag), max(ag), length.out = N_FINE)     # fine 1000-pt (scaled)
  age_y <- agef * meta$age_sf                             # original units

  succ <- take_converged(br$fit_res, meta$n_target)   # converged, capped at requested N
  if (!length(succ)) stop("no converged replicates in ", deparse(substitute(br)))

  # interpolate one 100-pt curve up to the 1000-pt grid, then stack replicates
  interp <- function(y) spline(ag, y, xout = agef)$y
  stack  <- function(field) do.call(rbind, lapply(succ, function(r) interp(r[[field]])))

  Mu  <- stack("full_model_mean")        # fit-scale mean,                 n x 1000
  Var <- stack("full_model_variance")    # fitted residual-dispersion var, n x 1000

  # By-AP-number variants (nested cell random effect): add the random-effect variance
  # (subject + cell, from the fitted model br$bootmodel) so the variance is the population
  # variance.
  if (isTRUE(meta$variant %in% c("ap1", "ap10"))) {
    re_var <- re_variance(br$bootmodel)
    if (is.finite(re_var) && re_var > 0) {
      Var <- Var + re_var
      message(sprintf("[process_full_model] %s_%s_%s: +RE var %.4f -> population variance + SD band",
                      meta$species, meta$feature, meta$variant, re_var))
    } else {
      message(sprintf("[process_full_model] %s_%s_%s: RE var unavailable (%.4g); SD stays residual-only",
                      meta$species, meta$feature, meta$variant, re_var))
    }
  }

  mu  <- agg(Mu)                          # mean, fitted scale
  vr  <- agg(Var)                         # variance, fitted scale
  # Back-transform: exp(fit) + shift with lognormal variance, or identity (e.g. threshold).
  sh     <- meta$shift
  bt_exp <- identical(meta$back_transform, "exp")
  bt     <- if (bt_exp) function(x) exp(x) + sh else function(x) x
  gcurve <- if (bt_exp) exp(Mu) else Mu        # original-scale curve (shift cancels in the derivative)
  Var_orig <- if (bt_exp) exp(2 * Mu + Var) * (exp(Var) - 1) else Var   # lognormal var (exp) / fit var (identity)
  vro <- agg(Var_orig)

  # per-replicate derivative d(curve)/d(age) on the original scale, averaged over replicates
  d_orig <- t(apply(gcurve, 1, function(y) c(NA, diff(y) / diff(agef))))

  out <- data.frame(
    age = age_y,
    full_model_mean_means         = mu$mean,
    full_model_mean_ci_lower      = mu$lo,
    full_model_mean_ci_upper      = mu$hi,
    full_model_mean_means_orig    = bt(mu$mean),
    full_model_mean_ci_lower_orig = bt(mu$lo),
    full_model_mean_ci_upper_orig = bt(mu$hi),
    full_model_mean_deriv_means_orig  = colMeans(d_orig, na.rm = TRUE),
    full_model_variance_means         = vr$mean,
    full_model_variance_ci_lower      = vr$lo,
    full_model_variance_ci_upper      = vr$hi,
    full_model_variance_means_orig    = vro$mean,
    full_model_variance_ci_lower_orig = vro$lo,
    full_model_variance_ci_upper_orig = vro$hi,
    full_model_variance_sd_transformed = colMeans(sqrt(Var),      na.rm = TRUE),
    check.names = FALSE, stringsAsFactors = FALSE
  )

  # Layer curves (both scales, with CI), present only when the model has a soma-depth term.
  if (!is.null(succ[[1]][["L2_mean"]])) {
    for (lyr in c("L2", "L3A", "L3B", "L3C")) {
      a <- agg(stack(paste0(lyr, "_mean")))
      out[[paste0(lyr, "_mean_means")]]         <- a$mean
      out[[paste0(lyr, "_mean_ci_lower")]]      <- a$lo
      out[[paste0(lyr, "_mean_ci_upper")]]      <- a$hi
      out[[paste0(lyr, "_mean_means_orig")]]    <- bt(a$mean)
      out[[paste0(lyr, "_mean_ci_lower_orig")]] <- bt(a$lo)
      out[[paste0(lyr, "_mean_ci_upper_orig")]] <- bt(a$hi)
    }
  }
  out
}

# Fixdepth variants: the depth-controlled mean curve (summary), the per-replicate curves
# and simulated datasets (inputs to peak-finding, DTW and the variance decomposition),
# per-replicate flags and per-cell metadata. Rows of curves and sim are replicates;
# columns of sim are cells.
process_fixdepth <- function(br) {
  meta <- br$meta
  ag    <- meta$age_grid
  agef  <- seq(min(ag), max(ag), length.out = N_FINE)
  age_y <- agef * meta$age_sf

  n_conv <- length(Filter(keep_converged, br$fit_res))
  succ   <- take_converged(br$fit_res, meta$n_target)            # converged, capped at requested N
  if (!length(succ)) stop("no converged replicates")
  message(sprintf("[process_fixdepth] %s_%s_%s: %d converged -> using %d (target %d); later converged draws dropped",
                  meta$species, meta$feature, meta$variant, n_conv, length(succ), meta$n_target))

  interp <- function(y) spline(ag, y, xout = agef)$y

  sh          <- meta$shift                                  # additive back-transform shift (sag ratio: 0.9)
  bt          <- if (identical(meta$back_transform, "exp")) function(x) exp(x) + sh else function(x) x
  Mu_fit      <- do.call(rbind, lapply(succ, function(r) interp(r$full_model_mean)))  # fit scale, N x 1000
  curves_orig <- bt(Mu_fit)                                  # original scale (exp+shift, or identity)
  ring        <- apply(curves_orig, 1, is_ringing_curve)           # over-fit "ringing" replicates
  message(sprintf("[process_fixdepth] %s_%s_%s: %d ringing of %d kept -> %d non-ringing for mean/CI",
                  meta$species, meta$feature, meta$variant, sum(ring), length(succ), sum(!ring)))

  # Summary for the figures: converged, non-ringing replicates only.
  mu <- agg(Mu_fit[!ring, , drop = FALSE])
  summary_df <- data.frame(
    age = age_y,
    mean_means         = mu$mean,
    mean_ci_lower      = mu$lo,
    mean_ci_upper      = mu$hi,
    mean_means_orig    = bt(mu$mean),
    mean_ci_lower_orig = bt(mu$lo),
    mean_ci_upper_orig = bt(mu$hi),
    check.names = FALSE, stringsAsFactors = FALSE
  )

  # Matrices for DTW and the variance analysis: all N converged replicates; repmeta flags
  # the ringing ones so the MATLAB side can drop them.
  colnames(curves_orig) <- paste0("V", seq_len(ncol(curves_orig)))  # V1..V1000 (trajectory points)
  sim_mat     <- do.call(rbind, lapply(succ, function(r) r$sim))
  colnames(sim_mat)     <- paste0("X", seq_len(ncol(sim_mat)))      # X1..XN    (cells)
  repmeta <- data.frame(
    replicate = vapply(succ, function(x) as.integer(x$iteration), integer(1)),
    converged = vapply(succ, function(x) isTRUE(x$converged),     logical(1)),
    ringing   = ring,
    warnings  = vapply(succ, function(x) x$warnings, character(1)),
    stringsAsFactors = FALSE
  )

  cells <- meta$cells
  cells$age     <- cells$age_scaled * meta$age_sf
  acat          <- age_category_spec(meta$species)
  cells$age_cat <- cut(cells$age, breaks = acat$breaks, labels = acat$labels, right = FALSE)

  # Per-cell columns: obs is the observed response (fit scale).
  cell_cols <- c("SubjectSerial", "CellSerial", "age", "age_cat", "obs", "soma_depth", "depth_coef")

  list(summary = summary_df,
       curves  = curves_orig,
       sim     = sim_mat,
       repmeta = repmeta,
       cells   = cells[, cell_cols])
}

# Partial / mean variants (sex, infant_*): for each curve in
# meta$curve_fields, the converged non-ringing replicates summarised pointwise on the fit
# and original scales, one row per fine-grid age. Columns: <field>_{means,ci_lower,
# ci_upper,means_orig,ci_lower_orig,ci_upper_orig}, field names e.g. M_mean, F_mean, mean.
process_partial <- function(br) {
  meta <- br$meta

  ag    <- meta$age_grid                                  # native bootstrap grid (scaled)
  agef  <- seq(min(ag), max(ag), length.out = N_FINE)     # fine 1000-pt grid (scaled)
  age_y <- agef * meta$age_sf                             # original units
  sh    <- meta$shift                                     # additive back-transform shift (sag ratio: 0.9)
  bt    <- if (identical(meta$back_transform, "exp")) function(z) exp(z) + sh else identity

  succ <- take_converged(br$fit_res, meta$n_target)   # converged, capped at requested N
  if (!length(succ)) stop("no converged replicates")
  interp <- function(y) spline(ag, y, xout = agef)$y

  out <- data.frame(age = age_y, check.names = FALSE, stringsAsFactors = FALSE)
  for (fld in meta$curve_fields) {
    M    <- do.call(rbind, lapply(succ, function(r) interp(r[[fld]])))
    ring <- apply(M, 1, function(row) is_ringing_curve(bt(row)))   # left out of mean and CI
    if (any(ring))
      message(sprintf("[process_partial] %s/%s: excluded %d/%d ringing curves from mean+CI",
                      meta$variant, fld, sum(ring), nrow(M)))
    a <- agg(M[!ring, , drop = FALSE])
    out[[paste0(fld, "_means")]]         <- a$mean
    out[[paste0(fld, "_ci_lower")]]      <- a$lo
    out[[paste0(fld, "_ci_upper")]]      <- a$hi
    out[[paste0(fld, "_means_orig")]]    <- bt(a$mean)
    out[[paste0(fld, "_ci_lower_orig")]] <- bt(a$lo)
    out[[paste0(fld, "_ci_upper_orig")]] <- bt(a$hi)
  }
  out
}

# ---- CLI ----------------------------------------------------------------------
cli <- commandArgs(trailingOnly = TRUE)
if (!length(cli)) stop("Usage: process_boot_res.R <boot_res_file.RData> [out_dir]")
f <- cli[1]
e <- new.env(); load(f, envir = e)
br   <- e$boot_results
meta <- br$meta
variant <- meta$variant

out_dir <- if (length(cli) >= 2L) cli[2] else
           normalizePath(file.path(dirname(f), "..", "processed_boot_res"), mustWork = FALSE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stub <- with(meta, paste(species, feature, variant, sep = "_"))

# Back-transform sidecar <feature>_backtransform.csv (transform and additive shift, original =
# exp(fitted) + shift; sag ratio 0.9, otherwise 0) for the MATLAB side.
write.csv(data.frame(transform = if (identical(meta$back_transform, "exp")) "exp" else "identity",
                     shift     = meta$shift),
          file.path(out_dir, paste0(meta$feature, "_backtransform.csv")), row.names = FALSE)

if (variant %in% c("core", "ap1", "ap10")) {   # ap1/ap10 = core-style outputs at one AP level (no layers)
  res <- process_full_model(br)
  out_csv <- file.path(out_dir, paste0(stub, ".csv"))
  write.csv(res, out_csv, row.names = FALSE)
  cat(sprintf("wrote %s  [%d rows x %d cols]\n", out_csv, nrow(res), ncol(res)))

} else if (endsWith(variant, "fixdepth")) {     # fixdepth + infant_*_fixdepth (curves/sim/...)
  fd <- process_fixdepth(br)
  p_sum   <- file.path(out_dir, paste0(stub, ".csv"))
  p_curve <- file.path(out_dir, paste0(stub, "_curves.csv"))
  p_sim   <- file.path(out_dir, paste0(stub, "_sim.csv"))
  p_rep   <- file.path(out_dir, paste0(stub, "_repmeta.csv"))
  p_cell  <- file.path(out_dir, paste0(stub, "_cellmeta.csv"))
  write.csv(fd$summary, p_sum,   row.names = FALSE)
  write.csv(fd$curves,  p_curve, row.names = FALSE)   # headers V1..V1000 (points)
  write.csv(fd$sim,     p_sim,   row.names = FALSE)   # headers X1..XN (cells)
  write.csv(fd$repmeta, p_rep,   row.names = FALSE)   # per replicate: converged, ringing, warnings
  write.csv(fd$cells,   p_cell,  row.names = FALSE)
  cat(sprintf("wrote %s  [summary %d x %d]\n", p_sum,   nrow(fd$summary), ncol(fd$summary)))
  cat(sprintf("wrote %s  [curves  %d x %d]\n", p_curve, nrow(fd$curves),  ncol(fd$curves)))
  cat(sprintf("wrote %s  [sim     %d x %d]\n", p_sim,   nrow(fd$sim),     ncol(fd$sim)))
  cat(sprintf("wrote %s  [repmeta %d x %d]\n", p_rep,   nrow(fd$repmeta), ncol(fd$repmeta)))
  cat(sprintf("wrote %s  [cells   %d x %d]\n", p_cell,  nrow(fd$cells),   ncol(fd$cells)))

} else if (!is.null(meta$curve_fields)) {       # sex / infant_* (partial/mean)
  res <- process_partial(br)
  out_csv <- file.path(out_dir, paste0(stub, ".csv"))
  write.csv(res, out_csv, row.names = FALSE)
  cat(sprintf("wrote %s  [%d rows x %d cols]\n", out_csv, nrow(res), ncol(res)))

} else {
  stop("process_boot_res: variant '", variant, "' not implemented")
}
