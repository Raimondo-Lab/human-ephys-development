# Normative-centile functions against a per-feature reference bundle (glmmTMB: ns(age) + soma depth + donor
# random effect, on the bundle's fit scale): reference predictive, site calibration, centiles, offset and
# spread statistics, and the mean trajectory of a scored set. Needs SHERPA's predict_bundle.R (build_newdata(),
# .glmmTMB_student_df(), .glmmTMB_re_var()), loaded by the caller. Sourced by centile_frontal_panel.R.

REF_IQR_SEED <- 1L   # seed of the reference-IQR simulation in ref_iqr()

# Value on the bundle's fit scale: log(y - shift) for log-modelled features, y - shift otherwise.
.fit_scale <- function(bundle, y) {
  sh <- if (is.null(bundle$shift)) 0 else bundle$shift
  if (bundle$back_transform == "exp") log(y - sh) else y - sh
}

# Reference predictive at (age, depth): mean mu and residual sigma on the fit scale, total SD for a new cell
# of a new donor (residual plus the variance of every random-effect term), and the t df (Inf for a
# gaussian() bundle). AP-waveform bundles are evaluated at the first action potential (build_newdata()).
ref_params <- function(bundle, age, depth) {
  nd <- build_newdata(bundle, age, depth)
  mu <- as.numeric(predict(bundle$model, newdata = nd, re.form = NA,
                           type = "response", allow.new.levels = TRUE))
  sg <- as.numeric(predict(bundle$model, newdata = nd, type = "disp",
                           allow.new.levels = TRUE))
  nu <- .glmmTMB_student_df(bundle$model)
  re <- tryCatch(.glmmTMB_re_var(bundle$model), error = function(e) 0)
  list(mu = mu, sigma = sg, sd_tot = sqrt(sg^2 + re), df = nu, re_var = re)
}

# IQR of the reference z at the calibration cells' ages and depths, simulated for new-donor cells as
# z = (RE + sigma * t_df) / sd_tot (nsim draws per cell, fixed seed; the caller's RNG state is restored).
ref_iqr <- function(bundle, age, depth, nsim = 500L) {
  p   <- ref_params(bundle, age, depth)
  ok  <- is.finite(p$sigma) & is.finite(p$sd_tot)
  if (!any(ok)) return(1.349)
  sg  <- p$sigma[ok]; sdt <- p$sd_tot[ok]
  df  <- p$df[1]; rv <- p$re_var[1]; m <- length(sg)
  old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, .GlobalEnv), add = TRUE)
  set.seed(REF_IQR_SEED)
  z <- (stats::rnorm(m * nsim, 0, sqrt(rv)) +
        rep(sg, nsim) * stats::rt(m * nsim, df)) / rep(sdt, nsim)
  stats::IQR(z, na.rm = TRUE)
}

# Site calibration from control cells (or all cells of a dataset). Offset on the fit scale from the age- and depth-matched
# reference mu: the median deviation ("median") or the intercept of d ~ 1 + (1 | subject) ("mle"; a
# precision-weighted mean when donors are unusable). With use_scale, also the IQR of the offset-removed z
# relative to the reference's own IQR (ref_iqr()).
calibrate <- function(bundle, y, age, depth, use_scale = FALSE,
                      method = c("median", "mle"), subject = NULL) {
  method <- match.arg(method)
  p   <- ref_params(bundle, age, depth)
  d   <- .fit_scale(bundle, y) - p$mu           # fit-scale deviation from the age-matched reference
  ok  <- is.finite(d)
  off <- if (method == "median") {
    median(d, na.rm = TRUE)
  } else {
    est <- NA_real_
    if (!is.null(subject) && length(unique(subject[ok])) > 1)
      est <- tryCatch(as.numeric(glmmTMB::fixef(glmmTMB::glmmTMB(
               d ~ 1 + (1 | subject), data = data.frame(d = d, subject = subject)[ok, ],
               family = stats::gaussian()))$cond[1]), error = function(e) NA_real_)
    if (is.na(est)) stats::weighted.mean(d[ok], 1 / p$sd_tot[ok]^2) else est
  }
  zr  <- (d - off) / p$sd_tot                   # residual z once the offset is removed
  ## spread relative to the reference's own IQR (ref_iqr())
  iqr_ref <- if (use_scale) ref_iqr(bundle, age[ok], depth[ok]) else NA_real_
  list(offset = off,
       scale  = if (use_scale) IQR(zr, na.rm = TRUE) / iqr_ref else 1,
       iqr_ref = iqr_ref, n = sum(ok), method = method)
}

# Offset and spread of a scored set against the reference, donor-aware.
#   offset:   intercept of d ~ 1 + (1 | subject), d = fit-scale deviation from the age- and depth-matched
#             reference, with its Wald P.
#   sd_ratio: SD of z = (d - offset) / sd_tot (1 = the reference's spread), with a two-sided P vs 1 from
#             a donor bootstrap (B draws).
ref_stats <- function(bundle, y, age, depth, subject, B = 500, seed = 1) {
  pr <- ref_params(bundle, age, depth)
  d  <- .fit_scale(bundle, y) - pr$mu
  ok <- is.finite(d) & is.finite(pr$sd_tot)
  d  <- d[ok]; sdt <- pr$sd_tot[ok]; sj <- as.character(subject)[ok]
  m  <- glmmTMB::glmmTMB(d ~ 1 + (1 | sj), data = data.frame(d = d, sj = sj), family = stats::gaussian())
  co <- summary(m)$coefficients$cond
  off <- co[1, 1]; poff <- co[1, 4]
  z   <- (d - off) / sdt
  by_s <- split(z, sj); subs <- names(by_s)
  set.seed(seed); bs <- vapply(seq_len(B), function(i)
    stats::sd(unlist(by_s[sample(subs, length(subs), replace = TRUE)], use.names = FALSE)), numeric(1))
  psd <- min(1, 2 * min(mean(bs <= 1), mean(bs >= 1)))
  list(offset = off, p_offset = poff, sd_ratio = stats::sd(z), p_sd = psd, n = length(d),
       is_log = bundle$back_transform == "exp")
}

# Calibrated z and centiles of a set of external cells.
score <- function(bundle, y, age, depth, calib = list(offset = 0, scale = 1)) {
  p  <- ref_params(bundle, age, depth)
  zc <- ((.fit_scale(bundle, y) - p$mu - calib$offset) / p$sd_tot) / calib$scale
  list(z = zc, centile = pt(zc, df = p$df))
}

# Mean trajectory of a scored set on the native scale: population-level fit (re.form = NA) of
# fs ~ ns(age, df) + (1 | subject), Student-t glmmTMB, to the aligned fit-scale values; an OLS spline when
# the t fit fails. q25 and q75 are NA columns.
dev_curve <- function(bundle, fs, age, subject, df, age_grid) {
  D   <- data.frame(fs = fs, age = age, subject = as.character(subject))
  D   <- D[is.finite(D$fs), ]
  fit <- tryCatch({
    m <- glmmTMB::glmmTMB(fs ~ splines::ns(age, df) + (1 | subject),
                          data = D, family = glmmTMB::t_family(link = "identity"))
    if (isTRUE(m$sdr$pdHess)) m else stop("t fit did not converge")
  }, error = function(e) stats::lm(fs ~ splines::ns(age, df), data = D))
  nd <- data.frame(age = age_grid, subject = D$subject[1])
  mu <- if (inherits(fit, "glmmTMB"))
          as.numeric(predict(fit, newdata = nd, re.form = NA, allow.new.levels = TRUE))
        else as.numeric(predict(fit, newdata = nd))
  data.frame(age = age_grid, q25 = NA_real_, med = back_transform_mean(mu, bundle), q75 = NA_real_)
}
