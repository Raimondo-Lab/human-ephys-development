# Prediction extractors and per-engine draws and refits for the parametric bootstrap
# (glmmTMB and gamlss), on the fit scale: EMM mean curves (sjPlot) spline-interpolated onto
# the age grid, and variance curves. Needs splines, glmmTMB and sjPlot attached (library())
# in the calling session and on every parallel worker, so emmeans can resolve ns().

# ---- glmmTMB prediction extractors --------------------------------------------

# EMM focal-term string for age: "age_scaled [all]" when age_scaled is a column of the
# model frame; otherwise (e.g. a frame holding only ns(age_scaled, k)) the observed ages
# `age_obs`, listed explicitly so the EMM covers the observed age range.
age_emm_term <- function(model, age_obs = NULL) {
  fr <- if (inherits(model, "glmmTMB")) model$frame else stats::model.frame(model)
  if ("age_scaled" %in% names(fr)) return("age_scaled [all]")
  if (is.null(age_obs))
    stop("age_emm_term: age_scaled not in the model frame -- supply age_obs (unique observed ages)")
  paste0("age_scaled [", paste(format(age_obs, digits = 12, trim = TRUE), collapse = ","), "]")
}

# Population mean curve on the fit scale: estimated marginal means over the observed ages
# (averaged over the other covariates), cubic-spline interpolated onto age_grid.
get_pred_mean <- function(model, age_grid, age_obs = NULL) {
  # Age-invariant mean model (e.g. mouse sag ratio, cond ~ 1): a flat curve at the
  # population-level mean (random effects excluded).
  cond_f <- tryCatch(stats::formula(model, component = "cond"),
                     error = function(e) stats::formula(model))
  if (!"age_scaled" %in% all.vars(cond_f)) {
    mu <- mean(stats::predict(model, type = "link", re.form = NA), na.rm = TRUE)
    return(rep(mu, length(age_grid)))
  }
  pred <- sjPlot::get_model_data(model, type = "emm", terms = age_emm_term(model, age_obs))
  spline(pred$x, pred$predicted, xout = age_grid)$y
}

# Student-t degrees of freedom (nu); glmmTMB stores log(nu) in the "psi" par.
get_student_df <- function(model) {
  exp(model$fit$par[["psi"]])
}

# Variance curve on the fit scale of a glmmTMB model: sigma^2 * nu / (nu - 2) for a
# Student-t with nu > 2, otherwise sigma^2. The dispersion design is built from the model's
# own dispersion terms, whose predvars keep the bases of the fit (the knots of
# ns(age_scaled, k) at the recorded ages); built from the formula text, ns() would place
# its knots on age_grid instead.
get_dispersion <- function(model, age_grid, apnr = NULL) {
  disp_formula <- formula(model, component = "disp")
  disp_terms   <- stats::delete.response(model$modelInfo$terms$disp$fixed)
  if (is.null(attr(disp_terms, "predvars")))
    stop("get_dispersion: the model holds no fitted dispersion terms (modelInfo$terms$disp$fixed)")
  disp_coef    <- glmmTMB::fixef(model)$disp
  pred_data    <- data.frame(age_scaled = age_grid)
  # By-AP-number models whose dispersion depends on APnr: hold APnr at the requested
  # level (default: the first).
  if ("APnr" %in% all.vars(disp_formula)) {
    # factor() also covers APnr stored as character in the model frame
    apnr_lv <- levels(factor(model$frame$APnr))
    pred_data$APnr <- factor(if (is.null(apnr)) apnr_lv[1] else as.character(apnr), levels = apnr_lv)
  }
  X_disp     <- stats::model.matrix(disp_terms, stats::model.frame(disp_terms, pred_data))
  pred_sigma <- exp(X_disp %*% disp_coef)     # glmmTMB fits dispersion on the log scale
  nu         <- tryCatch(get_student_df(model), error = function(e) NA_real_)
  v          <- as.vector(pred_sigma^2)
  if (is.finite(nu) && nu > 2) v * nu / (nu - 2) else v   # Student-t var; else Gaussian sigma^2
}

# Soma depths of the cortical layers, scaled (um / 1000): L2 400, L3A 700, L3B 1000,
# L3C 1300 um.
LAYER_DEPTHS <- c(L2 = 0.4, L3A = 0.7, L3B = 1.0, L3C = 1.3)

# Fixed soma depth of the "fixdepth" variants, scaled as in the models: human 750 um (um / 1000),
# mouse 200 um (um / 100), near the middle of each species' recorded depths.
FIX_DEPTH_SCALED <- c(human = 0.75, mouse = 2.00)

# The fixed-effect formula of a model without its soma-depth terms (main effect and interactions).
drop_depth_terms <- function(model) {
  tl <- attr(stats::terms(formula(model, fixed.only = TRUE)), "term.labels")
  dt <- tl[grepl("soma_depth_scaled", tl, fixed = TRUE)]
  stats::as.formula(paste(". ~ .", paste("-", dt, collapse = " ")))
}

# Per-row shift, on the fit scale, that moves a draw simulated at each cell's recorded soma depth
# to the fixed depth: the fixed-effect predictor with depth set as in dat_fix minus that at the
# recorded depth (dat_obs, the rows the model was fitted on). Exact for an identity link with a
# dispersion model that does not involve soma depth; stops otherwise.
fixed_depth_shift <- function(model, dat_obs, dat_fix) {
  if (family(model)$link != "identity")
    stop("fixed_depth_shift: needs an identity link, not ", family(model)$link)
  disp_f <- tryCatch(formula(model, component = "disp"), error = function(e) NULL)
  if (!is.null(disp_f) && "soma_depth_scaled" %in% all.vars(disp_f))
    stop("fixed_depth_shift: the dispersion model involves soma depth")
  if (nrow(dat_obs) != nobs(model))
    stop("fixed_depth_shift: ", nrow(dat_obs), " rows but the model has ", nobs(model))
  eta_fix <- stats::predict(model, newdata = dat_fix, re.form = NA, type = "link")
  eta_obs <- stats::predict(model, newdata = dat_obs, re.form = NA, type = "link")
  as.numeric(eta_fix - eta_obs)
}

# Batch sizes of the bootstrap draws (run_boot.R): the first batch is ceil(N * FIRST_BATCH_FACTOR);
# further batches are drawn until N refits have converged, up to MAX_DRAW_FACTOR * N draws in all.
# They set the work done, not which replicates are kept.
FIRST_BATCH_FACTOR <- 1.15
MAX_DRAW_FACTOR    <- 10

# Maximum number of outer cycles of a gamlss refit (gamlss.control n.cyc).
GAMLSS_N_CYC <- 100

# Mean curve at a fixed soma depth (partial effect), fit scale.
get_layer_pred <- function(model, depth, age_grid, age_obs = NULL) {
  pred <- sjPlot::get_model_data(
    model, type = "emm",
    terms = c(age_emm_term(model, age_obs), paste0("soma_depth_scaled [", depth, "]")))
  spline(pred$x, pred$predicted, xout = age_grid)$y
}

# ---- glmmTMB engine: safe refit ----------------------------------------------

# Refit on one simulated dataset, keeping the fit and recording its warnings. Returns:
#   fit       - the refit (NULL only on a hard error)
#   converged - TRUE iff the Hessian is positive-definite (pdHess); the keep flag
#   warnings  - "|"-joined unique warning messages, or NA
refit_glmmtmb <- function(model, dat_sim) {
  warns <- character(0)
  # A plain update first; if it fails (e.g. the stored call names its family by a variable
  # not in scope), retry with the family object of the fitted model.
  upd <- function(fam) withCallingHandlers(
    tryCatch(if (is.null(fam)) update(model, data = dat_sim)
             else              update(model, data = dat_sim, family = fam),
             error = function(e) NULL),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  fit <- upd(NULL)
  if (is.null(fit)) {
    fam <- tryCatch(family(model), error = function(e) NULL)
    if (!is.null(fam)) fit <- upd(fam)
  }
  list(
    fit       = fit,
    converged = !is.null(fit) && isTRUE(fit$sdr$pdHess),
    warnings  = if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_
  )
}

# ---- glmmTMB partial-effect extractor (sex / infant ns2,ns3) -----

# Partial mean curve on the fit scale: EMM over the observed ages at one factor level
# (e.g. Sex [M]), the other covariates (soma depth, ...) averaged with equal weights.
# term/level NULL gives the overall mean (as get_pred_mean).
get_partial_pred <- function(model, term, level, age_grid, age_obs = NULL) {
  terms <- age_emm_term(model, age_obs)
  if (!is.null(term) && !is.null(level))
    terms <- c(terms, paste0(term, " [", level, "]"))
  pred <- sjPlot::get_model_data(model, type = "emm", terms = terms)
  # Average over any extra factor returned as a `group`, for one value per age.
  pm <- stats::aggregate(predicted ~ x, data = pred, FUN = mean)
  spline(pm$x, pm$predicted, xout = age_grid)$y
}

# ---- gamlss engine: draws, refit, mean curve -------------------------------------
# For gamlss fits (the infant extension, df 5): draws from the fitted distribution,
# refits, and the mean curve of the subject whose random intercept is nearest 0, as in the
# notebooks. Needs gamlss, splines and nlme attached.

# Parametric draws: an (n_obs x n_sims) matrix, each column a response vector drawn
# from the per-observation fitted parameters by the family's r-function (e.g. rTF, rNO),
# with whichever of mu/sigma/nu/tau the fit has.
draw_gamlss <- function(model, n_sims) {
  fam  <- model$family[1]                                   # "TF", "NO", ...
  rfun <- get(paste0("r", fam), envir = asNamespace("gamlss.dist"))
  n    <- length(model$mu.fv)
  pars <- list(mu = model$mu.fv)
  if (!is.null(model$sigma.fv)) pars$sigma <- model$sigma.fv
  if (!is.null(model$nu.fv))    pars$nu    <- model$nu.fv
  if (!is.null(model$tau.fv))   pars$tau   <- model$tau.fv
  args   <- lapply(pars, function(v) rep(v, n_sims))        # per-obs params, tiled across sims
  args$n <- n * n_sims
  matrix(do.call(rfun, args), nrow = n, ncol = n_sims)
}

# Refit on one simulated dataset: the model's stored call with the data embedded as an
# object. Records gamlss's `converged` flag and the warnings.
refit_gamlss <- function(model, dat_sim) {
  warns <- character(0)
  cl <- stats::getCall(model)
  cl$data    <- dat_sim                   # embed the data frame itself (no symbol lookup)
  cl$control <- gamlss::gamlss.control(n.cyc = GAMLSS_N_CYC, trace = FALSE)
  fit <- withCallingHandlers(
    tryCatch(suppressMessages(eval(cl)), error = function(e) NULL),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  list(
    fit       = fit,
    converged = !is.null(fit) && isTRUE(fit$converged),
    warnings  = if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_
  )
}

# Mean curve on the fit scale of a gamlss model: mu over age_grid for the subject whose
# random intercept is nearest 0, at soma depth `depth` (NA: the model has no depth term).
# `dat_fit` must be the data the model was fitted on (predict.gamlss rebuilds the pb()
# basis from it).
get_gamlss_mean <- function(model, dat_fit, age_grid, depth = NA) {
  # which = 2 is the re() random-intercept smoother (1 is pb()); without it (age-invariant
  # mu) any subject gives the same flat curve.
  typ <- tryCatch({
    lme <- gamlss::getSmo(model, which = 2)
    re  <- nlme::ranef(lme)
    rownames(re)[which.min(abs(re[[1]]))]
  }, error = function(e) as.character(dat_fit$SubjectSerial[1]))
  nd  <- data.frame(age_scaled = age_grid, SubjectSerial = typ)
  if (!is.na(depth)) nd$soma_depth_scaled <- depth
  as.numeric(stats::predict(model, newdata = nd, what = "mu", type = "response", data = dat_fit))
}

# ---- gamlss fixdepth: draw at a fixed soma depth, refit without the depth term ----
# draw_gamlss_fixdepth draws from each cell's distribution with mu re-predicted at the
# fixed depth (sigma and nu unchanged); gamlss_drop_depth fits the depth-free model the
# replicates are refitted with.
draw_gamlss_fixdepth <- function(model, dat, depth, n_sims,
                                 mu_fd = gamlss_fixdepth_mu(model, dat, depth)) {
  fam  <- model$family[1]
  rfun <- get(paste0("r", fam), envir = asNamespace("gamlss.dist"))
  n    <- length(mu_fd)
  pars <- list(mu = mu_fd)
  if (!is.null(model$sigma.fv)) pars$sigma <- model$sigma.fv
  if (!is.null(model$nu.fv))    pars$nu    <- model$nu.fv
  if (!is.null(model$tau.fv))   pars$tau   <- model$tau.fv
  args   <- lapply(pars, function(v) rep(v, n_sims))
  args$n <- n * n_sims
  matrix(do.call(rfun, args), nrow = n, ncol = n_sims)
}

# Per-cell mu at the fixed depth. predict() on a gamlss fit refits it, so run_boot.R computes
# this once and passes it to every batch of draws.
gamlss_fixdepth_mu <- function(model, dat, depth) {
  nd <- dat; nd$soma_depth_scaled <- depth
  as.numeric(stats::predict(model, newdata = nd, what = "mu", type = "response", data = dat))
}

# The model refitted without soma_depth_scaled in the mu formula (data embedded as an
# object, as in refit_gamlss).
gamlss_drop_depth <- function(model, dat) {
  cl <- stats::getCall(model)
  cl$formula <- stats::update(stats::formula(model), . ~ . - soma_depth_scaled)
  cl$data    <- dat
  cl$control <- gamlss::gamlss.control(n.cyc = GAMLSS_N_CYC, trace = FALSE)
  suppressMessages(eval(cl))
}

# ---- variant -> output-curve specs (partial / mean variants) -----------------
# A spec maps a result-curve field name (CSV column stem) to the EMM factor
# c(term, level) to predict at, or NULL for the overall mean. run_boot.R builds one curve
# per field and replicate; process_boot_res.R reads the field names from
# meta$curve_fields and writes <field>_{means,ci_lower,ci_upper,*_orig} columns.
PARTIAL_VARIANTS <- c("sex", "infant_ns2", "infant_ns3", "infant_gamlss_df5")

# Variants that write the DTW and allometry inputs (replicate trajectories and simulated
# datasets at soma depth 750 um), processed by process_fixdepth: the full model
# ("fixdepth"), the AP1 model and each infant-extension model.
FIXDEPTH_VARIANTS <- c("fixdepth", "ap1_fixdepth",
                       "infant_ns2_fixdepth", "infant_ns3_fixdepth", "infant_gamlss_df5_fixdepth")

# Spec for a partial/mean variant: M and F curves for "sex", one overall mean curve for the
# others.
build_partial_spec <- function(variant) {
  if (variant == "sex")
    return(list(M_mean = c("Sex", "M"), F_mean = c("Sex", "F")))
  list(mean = NULL)
}
