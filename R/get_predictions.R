# Prediction helpers for the feature notebooks: mean, confidence limits and variance of a
# glmmTMB fit on an age grid, back-transformed from the log or scaled fit to original units.

log_to_original_mean <- function(mu) {
  # Back-transforms a log-scale estimate by exp() (no Jensen correction).
  x = exp(mu)
  return(x)
}

log_to_original_variance <- function(mu, var_log) {
  # Original-scale variance from the log-scale mean and variance.
  var_orig = exp(2*mu + var_log) * (exp(var_log) - 1)
  return(var_orig)
}

scale_correct_mean <- function(mu, scale_factor) {
  # Original-scale estimate from a fit on data divided by scale_factor.
  x = (mu)*scale_factor
  return(x)
}

scale_correct_mean_disp <- function(sigma, scale_factor = 1) {
  # Original-scale variance from a fit on data divided by scale_factor.
  x = sigma * (scale_factor)^2
  return(x)
}

get_student_df <- function(model) {
  # Student-t degrees of freedom; glmmTMB stores log(nu) as psi.
  nu <- exp(model$fit$par[["psi"]])
  return(nu)
}

get_dispersion <- function(model, age_grid) {
  # Variance curve of a glmmTMB Student-t fit on age_grid: sigma^2 * nu / (nu - 2). The
  # dispersion design comes from the model's own dispersion terms, which keep the bases of
  # the fit (the knots of ns(age_scaled, k) at the recorded ages, not on age_grid).

  disp_terms   <- delete.response(model$modelInfo$terms$disp$fixed)
  if (is.null(attr(disp_terms, "predvars")))
    stop("get_dispersion: the model holds no fitted dispersion terms (modelInfo$terms$disp$fixed)")
  disp_coef    <- fixef(model)$disp
  pred_data    <- data.frame(age_scaled = age_grid)
  X_disp       <- model.matrix(disp_terms, model.frame(disp_terms, pred_data))

  sigma_raw    <- X_disp %*% disp_coef
  pred_sigma   <- exp(sigma_raw) # the dispersion model is on the log scale

  nu          <- get_student_df(model)
  pred_var     <- (pred_sigma^2) * nu / (nu - 2)

  return(pred_var)
}

# Interpolates EMM predictions (`pred_data`) and the variance onto age_grid and back-transforms
# them from the log scale. `model` and `age_grid` default to `best_model` and `age_grid` in
# the caller's frame.
interpolate_and_transform_antilog <- function(pred_data, age_scale_factor = 10,
                                              model = NULL, age_grid = NULL,
                                              depth = NA, layer = NA, sex = NA) {
  if (is.null(model))    model    <- get("best_model", envir = parent.frame())
  if (is.null(age_grid)) age_grid <- get("age_grid",   envir = parent.frame())

  interpolated_pred <- data.frame(
    age = age_grid*age_scale_factor,
    mean_pred  = spline(pred_data$x, pred_data$predicted, xout = age_grid)$y,
    lower_ci   = spline(pred_data$x, pred_data$conf.low,  xout = age_grid)$y,
    upper_ci   = spline(pred_data$x, pred_data$conf.high, xout = age_grid)$y,
    dispersion = get_dispersion(model, age_grid),
    soma_depth = depth,
    layer      = layer,
    sex        = sex
  )

  # back-transform mean, confidence limits and variance
  interpolated_pred$mean_pred_exp  <- log_to_original_mean(interpolated_pred$mean_pred)
  interpolated_pred$lower_ci_exp   <- log_to_original_mean(interpolated_pred$lower_ci)
  interpolated_pred$upper_ci_exp   <- log_to_original_mean(interpolated_pred$upper_ci)
  interpolated_pred$dispersion_exp <- log_to_original_variance(interpolated_pred$mean_pred, interpolated_pred$dispersion)

  return(interpolated_pred)
}

# As above for a fit on scaled data: unscales by scale_factor instead of exp().
interpolate_and_transform_scaled <- function(pred_data, age_scale_factor = 10,
                                             scale_factor = 1,
                                             model = NULL, age_grid = NULL,
                                             depth = NA, layer = NA, sex = NA) {
  if (is.null(model))    model    <- get("best_model", envir = parent.frame())
  if (is.null(age_grid)) age_grid <- get("age_grid",   envir = parent.frame())

  interpolated_pred <- data.frame(
    age = age_grid*age_scale_factor,
    mean_pred  = spline(pred_data$x, pred_data$predicted, xout = age_grid)$y,
    lower_ci   = spline(pred_data$x, pred_data$conf.low,  xout = age_grid)$y,
    upper_ci   = spline(pred_data$x, pred_data$conf.high, xout = age_grid)$y,
    dispersion = get_dispersion(model, age_grid),
    soma_depth = depth,
    layer      = layer,
    sex        = sex
  )

  interpolated_pred$mean_pred_unscaled  <- scale_correct_mean(interpolated_pred$mean_pred, scale_factor)
  interpolated_pred$lower_ci_unscaled   <- scale_correct_mean(interpolated_pred$lower_ci, scale_factor)
  interpolated_pred$upper_ci_unscaled   <- scale_correct_mean(interpolated_pred$upper_ci, scale_factor)
  interpolated_pred$dispersion_unscaled <- scale_correct_mean_disp(interpolated_pred$dispersion, scale_factor)

  return(interpolated_pred)
}
