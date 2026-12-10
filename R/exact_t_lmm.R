# Exact-likelihood fits for Student-t glmmTMB models with t df below 2, where glmmTMB's
# Laplace approximation fails. Input: a glmmTMB fit. Output: the exact fit (exact_t_lmm),
# its parameter rows (exact_t_param_rows, exact_t_guard), a glmmTMB object held at the
# exact optimum (exact_t_hold_model) and a model bundle (exact_t_bundle). Needs numDeriv.

# nlminb settings of the exact-likelihood optimisation (function evaluations, iterations,
# relative tolerance)
NLMINB_CONTROL <- list(eval.max = 5000, iter.max = 2000, rel.tol = 1e-12)

#' Exact-likelihood refit of a Student-t glmmTMB model with one (1 | group) random intercept.
#'
#' Same response, design matrices, t family and parameterisation as `model` (sigma =
#' exp(Xdisp %*% betadisp), subject SD = exp(theta), t df = exp(psi)), with the random
#' intercept integrated numerically on a grid; standard errors come from the numerical
#' Hessian. Stops on zero-inflation, offsets or weights.
#'
#' @param model   a glmmTMB fit (t_family, one random intercept)
#' @param n_nodes quadrature nodes on the standard-normal scale
#' @param zmax    grid half-width in random-effect SDs
#' @param nu_bounds bounds on the t df during optimisation
#' @param psi_starts extra starting values for log(df), besides glmmTMB's own estimate
#' @return list: par (named), se, V, nll (exact, at the optimum), nll_at_glmmTMB (exact
#'   likelihood at glmmTMB's estimates), nll_glmmTMB (glmmTMB's own Laplace value),
#'   nu, nu_at_bound, pd, max_grad, X colnames, and the nll function itself.
exact_t_lmm <- function(model, n_nodes = 801, zmax = 10, nu_bounds = c(0.2, 1e4),
                        psi_starts = log(c(1.2, 2, 5, 30))) {
  stopifnot(inherits(model, "glmmTMB"))
  if (model$modelInfo$family$family != "t") stop("exact_t_lmm: family is not t")
  d <- model$obj$env$data
  if (ncol(d$Xzi) > 0) stop("exact_t_lmm: zero-inflation not supported")
  if (any(d$offset != 0) || any(d$weights != 1)) stop("exact_t_lmm: offsets/weights not supported")
  re <- model$modelInfo$reStruc$condReStruc
  if (length(re) != 1 || re[[1]]$blockSize != 1) stop("exact_t_lmm: needs exactly one (1 | group) term")

  y  <- d$yobs
  X  <- as.matrix(d$X); Xd <- as.matrix(d$Xdisp)
  Z  <- as(d$Z, "TsparseMatrix")
  g  <- integer(nrow(Z)); g[Z@i + 1L] <- Z@j + 1L      # group of each observation
  if (any(g == 0)) stop("exact_t_lmm: observation without a group")
  G  <- max(g)
  xn <- colnames(getME(model, "X"))
  dn <- paste0("disp~", colnames(Xd))

  z  <- seq(-zmax, zmax, length.out = n_nodes)
  lw <- matrix(log(stats::dnorm(z) * diff(z[1:2])), nrow = G, ncol = n_nodes, byrow = TRUE)
  ib <- seq_len(ncol(X)); id <- ncol(X) + seq_len(ncol(Xd))
  it <- max(id) + 1L; ip <- it + 1L

  nll <- function(th) {
    s   <- exp(as.numeric(Xd %*% th[id]))
    tau <- exp(th[it]); nu <- exp(th[ip])
    R   <- y - as.numeric(X %*% th[ib])
    L   <- stats::dt(outer(R, tau * z, "-") / s, df = nu, log = TRUE) - log(s)
    S   <- rowsum(L, g, reorder = TRUE) + lw
    M   <- apply(S, 1, max)
    v   <- -sum(M + log(rowSums(exp(S - M))))
    if (is.finite(v)) v else 1e10
  }

  p   <- model$fit$par
  th0 <- c(p[names(p) == "beta"], p[names(p) == "betadisp"], p[names(p) == "theta"], p[names(p) == "psi"])
  stopifnot(length(th0) == ip)
  lo  <- c(rep(-Inf, it), log(nu_bounds[1])); hi <- c(rep(Inf, it), log(nu_bounds[2]))
  clip <- function(v) pmin(pmax(v, lo + 1e-8), hi - 1e-8)
  nll_at_glmm <- nll(th0)

  starts <- c(list(clip(th0)), lapply(psi_starts, function(ps) { v <- th0; v[ip] <- ps; clip(v) }))
  fits <- lapply(starts, function(s0) {
    o <- try(stats::nlminb(s0, nll, lower = lo, upper = hi, control = NLMINB_CONTROL), silent = TRUE)
    if (inherits(o, "try-error")) return(NULL)
    o2 <- try(stats::nlminb(o$par, nll, lower = lo, upper = hi, control = NLMINB_CONTROL), silent = TRUE)
    if (inherits(o2, "try-error")) o else o2
  })
  fits <- Filter(Negate(is.null), fits)
  objs <- vapply(fits, `[[`, numeric(1), "objective")
  best <- fits[[which.min(objs)]]
  th   <- best$par
  at_bound <- th[ip] >= hi[ip] - 1e-4 || th[ip] <= lo[ip] + 1e-4

  # Standard errors from the exact Hessian; at the df bound psi is left out, so the SEs
  # are conditional on the t df.
  free <- if (at_bound) seq_len(it) else seq_len(ip)
  f_free <- function(v) { w <- th; w[free] <- v; nll(w) }
  H  <- numDeriv::hessian(f_free, th[free])
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  pd <- all(ev > 0)
  V  <- matrix(NA_real_, ip, ip)
  if (pd) V[free, free] <- solve(H)
  se <- sqrt(diag(V))
  gr <- numDeriv::grad(f_free, th[free])

  nm <- c(xn, dn, "log_sd_subject", "log_t_df")
  names(th) <- names(se) <- nm; dimnames(V) <- list(nm, nm)
  list(par = th, se = se, V = V, nll = best$objective, nll_at_glmmTMB = nll_at_glmm,
       nll_glmmTMB = model$fit$objective, nu = exp(th[ip]), nu_at_bound = at_bound,
       pd = pd, min_eigen = min(ev), max_grad = max(abs(gr)), n_starts = length(fits),
       start_objectives = objs, beta_idx = ib, xnames = xn, nll_fun = nll,
       n = length(y), n_groups = G)
}

#' Joint Wald test of the age effect from a coefficient vector and its covariance, by the
#' rule of age_wald_rows() in R/functions.R (age terms without APnr, at the median soma
#' depth when the model has an age x soma_depth interaction).
age_wald_from <- function(beta, Vb, dat) {
  nm   <- names(beta)
  keep <- grepl("age_scaled", nm) & !grepl("APnr", nm)
  if (!any(keep)) return(list(df = 0L, chisq = NA_real_, p = NA_real_, depth_um = NA_real_))
  im <- which(keep & !grepl(":", nm)); ii <- which(keep & grepl("soma_depth", nm))
  if (length(ii)) {
    dmed <- stats::median(dat$soma_depth_scaled, na.rm = TRUE)
    idx <- c(im, ii); k <- length(im)
    L <- cbind(diag(k), dmed * diag(k))
    cv <- L %*% beta[idx]; S <- L %*% Vb[idx, idx, drop = FALSE] %*% t(L)
    depth <- round(dmed * 1000)
  } else {
    idx <- which(keep); k <- length(idx)
    cv <- matrix(beta[idx], ncol = 1); S <- Vb[idx, idx, drop = FALSE]; depth <- NA_real_
  }
  W <- as.numeric(t(cv) %*% solve(S) %*% cv)
  list(df = k, chisq = W, p = stats::pchisq(W, k, lower.tail = FALSE), depth_um = depth)
}

#' Student-t df of a glmmTMB fit, or Inf when the family is not t.
exact_t_df <- function(model) {
  if (!identical(model$modelInfo$family$family, "t")) return(Inf)
  exp(model$fit$par[["psi"]])
}

#' Parameter rows from an exact fit, in the schema of output/mouse_core_parameters/: fixed
#' effects with Wald z and 95% intervals, the subject SD, the dispersion rows (when
#' `with_disp`), the joint Wald age rows, a t-df row, and a `fit` column naming the method.
#'
#' @param ex           result of exact_t_lmm()
#' @param dat          the model's data (for the median soma depth of the age test)
#' @param feature_name,scale written into the feature and scale columns
#' @param with_disp    write the dispersion rows
exact_t_param_rows <- function(ex, dat, feature_name, scale = "original", with_disp = TRUE) {
  ib <- ex$beta_idx; id <- grep("^disp~", names(ex$par)); q <- stats::qnorm(0.975)
  est <- ex$par; se <- ex$se
  fixed <- data.frame(effect = "fixed", component = "fixed", term = names(est)[ib],
                      estimate = est[ib], std.error = se[ib], statistic = est[ib] / se[ib],
                      p.value = 2 * stats::pnorm(-abs(est[ib] / se[ib])),
                      conf.low = est[ib] - q * se[ib], conf.high = est[ib] + q * se[ib],
                      group = NA_character_, stringsAsFactors = FALSE)
  ranp <- data.frame(effect = "ran_pars", component = "random", term = "sd__(Intercept)",
                     estimate = exp(est[["log_sd_subject"]]), std.error = NA, statistic = NA,
                     p.value = NA, conf.low = NA, conf.high = NA, group = "SubjectSerial",
                     stringsAsFactors = FALSE)
  disp <- data.frame(effect = "fixed", component = "dispersion", term = sub("^disp~", "", names(est)[id]),
                     estimate = est[id], std.error = se[id], statistic = est[id] / se[id],
                     p.value = 2 * stats::pnorm(-abs(est[id] / se[id])), conf.low = NA, conf.high = NA,
                     group = NA_character_, stringsAsFactors = FALSE)
  w <- age_wald_from(est[ib], ex$V[ib, ib, drop = FALSE], dat)
  age <- data.frame(effect = c("age_effect", "model_selection", "model_selection", "model_selection"),
                    component = c("wald", "age_effect", "age_effect", "family"),
                    term = c("age_at_median_depth", "df_age", "eval_depth_um", "t_df"),
                    estimate = c(NA, w$df, w$depth_um, ex$nu), std.error = NA,
                    statistic = c(w$chisq, NA, NA, NA), p.value = c(w$p, NA, NA, NA),
                    conf.low = NA, conf.high = NA,
                    group = c(paste(names(est)[ib][grepl("age_scaled", names(est)[ib])], collapse = " + "), NA, NA, NA),
                    stringsAsFactors = FALSE)
  if (!with_disp) disp <- disp[0, ]
  out <- rbind(fixed, ranp, disp, age)
  out$feature <- feature_name; out$scale <- scale
  out$fit <- "exact likelihood (subject intercept integrated numerically, R/exact_t_lmm.R)"
  rownames(out) <- NULL
  out
}

#' The parameter rows a mouse notebook writes: the exact-likelihood rows when `model` is a
#' Student-t fit with t df below `df_cut`, otherwise `rows` unchanged. (The exact-fit
#' bundle is built separately, by scripts/exact_t_bundles.R.)
#'
#' @param model the notebook's chosen glmmTMB model (m_best)
#' @param dat   its data
#' @param rows  the glmmTMB parameter rows the notebook would write
#' @param feature_name,scale as in the rows
#' @return the rows to write
exact_t_guard <- function(model, dat, rows, feature_name, scale = "original", df_cut = 2) {
  nu <- tryCatch(exact_t_df(model), error = function(e) Inf)
  if (!(is.finite(nu) && nu < df_cut)) return(rows)
  message(sprintf(paste0("exact_t_guard: %s has Student-t df %.2f < %g; glmmTMB's Laplace ",
                         "approximation is unreliable here. Writing the exact-likelihood ",
                         "fit instead (a few minutes)."), feature_name, nu, df_cut))
  ex <- exact_t_lmm(model)
  if (!ex$pd || ex$nu_at_bound) stop("exact_t_guard: the exact-likelihood fit of ", feature_name,
                                     " did not reach a proper optimum; inspect it before writing")
  exact_t_param_rows(ex, dat, feature_name, scale,
                     with_disp = any(rows$component %in% "dispersion"))
}

#' A glmmTMB object held at an exact-likelihood optimum.
#'
#' Rebuilds `model` with every parameter started at the exact optimum and an optimiser
#' that returns its start, so nothing is refitted and predict(), sigma(), VarCorr() and
#' fit$par["psi"] return the exact values. The fixed-parameter covariance (sdr$cov.fixed,
#' read by vcov() and summary()) and the objective are replaced by the exact ones.
#'
#' @param model the original glmmTMB fit
#' @param dat   its data (the bundle's `dat`)
#' @param ex    exact_t_lmm(model), or the saved list (par, V, nll)
exact_t_hold_model <- function(model, dat, ex) {
  p  <- ex$par
  nb <- ncol(glmmTMB::getME(model, "X"))
  st <- list(beta = unname(p[seq_len(nb)]),
             betadisp = unname(p[grep("^disp~", names(p))]),
             theta = unname(p[["log_sd_subject"]]),
             psi = unname(p[["log_t_df"]]))
  hold <- function(start, objective, gradient, control, ...) {
    list(par = start, objective = ex$nll, convergence = 0L, iterations = 0L,
         evaluations = c("function" = 1L, gradient = 0L),
         message = "held at the exact-likelihood optimum (R/exact_t_lmm.R)")
  }
  ctl <- glmmTMB::glmmTMBControl(optimizer = hold, profile = FALSE)
  fm  <- stats::formula(model, component = "cond")
  dfm <- stats::formula(model, component = "disp")
  dat_m <- dat
  m2 <- suppressWarnings(eval(bquote(glmmTMB::glmmTMB(.(fm), data = dat_m, family = glmmTMB::t_family(),
                                                      ziformula = ~0, dispformula = .(dfm),
                                                      start = st, control = ctl))))
  # check that the same data reached TMB
  d0 <- model$obj$env$data; d1 <- m2$obj$env$data
  for (k in c("yobs", "X", "Xdisp")) {
    if (!isTRUE(all.equal(as.matrix(d0[[k]]), as.matrix(d1[[k]]), check.attributes = FALSE)))
      stop("exact_t_hold_model: ", k, " differs from the original model's")
  }
  if (!isTRUE(all.equal(as.matrix(d0$Z), as.matrix(d1$Z), check.attributes = FALSE)))
    stop("exact_t_hold_model: Z differs from the original model's")
  # exact covariance in TMB's parameter order (beta, betadisp, theta, psi)
  cf <- m2$sdr$cov.fixed
  stopifnot(nrow(cf) == nrow(ex$V), identical(names(m2$fit$par), rownames(cf)))
  V <- ex$V; dimnames(V) <- dimnames(cf)
  m2$sdr$cov.fixed <- V
  m2$sdr$pdHess    <- TRUE
  m2
}

#' The bundle with `model` replaced by exact_t_hold_model(), other fields unchanged, and
#' two fields added: `exact_fit` (par, se, V, nll, nu, n, n_groups) and `fit_method`.
exact_t_bundle <- function(bundle, ex) {
  b <- bundle
  b$model <- exact_t_hold_model(bundle$model, bundle$dat, ex)
  b$exact_fit <- ex[intersect(c("par", "se", "V", "nll", "nu", "n", "n_groups"), names(ex))]
  b$fit_method <- "exact likelihood, subject intercept integrated numerically (R/exact_t_lmm.R)"
  b
}
