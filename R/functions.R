# Shared helpers for the notebooks and scripts: data loading, preprocessing, the plot theme,
# model saving, the long-format parameter tables, model bundles, the leave-one-subject-out
# fold rule and the clustering inputs.

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(splines)

# ── Settings ─────────────────────────────────────────────────────────────────

MIX_WEIGHT_TOL   <- 1e-6   # largest difference allowed between rebuilt and fitted mixing weights
MIX_DEVIANCE_TOL <- 0.5    # deviance difference (rebuilt vs fitted) above which a warning is given
LOO_TDF_MAX      <- 100    # t df above which a fit's t df is on the flat boundary
LOO_LOGSD_MIN    <- -7     # log SD (random effect, or residual in a dispersion intercept) below which it is on the flat boundary
LOO_LL_TOL       <- 0.01   # log-likelihood gain by which a BFGS refit replaces a converged leave-one-out fold fit

# ── Data loading ─────────────────────────────────────────────────────────────

# Human extension dataset, by key -> CSV file in data/.
.human_additional_files <- c(
  infant  = "Human_additional_infant.csv"
)

#' Load core human dataset (Human_core_dataset.csv).
#'
#' Only rows missing the response variable are dropped.
#'
#' @param var_name The electrophysiological feature column name (e.g. "Ri").
#' @param data_dir Path to the data/ folder.
#' @return A tibble with base columns + the target variable.
load_human <- function(var_name, data_dir = here::here("data")) {
  file <- file.path(data_dir, "Human_core_dataset.csv")
  stopifnot(file.exists(file))

  base_cols <- c("SubjectSerial", "CellSerial", "Dataset", "Sex",
                 "Age", "AgeCat", "BrainArea", "SomaDepth",
                 "Etiology", "EtiologyGrp", "YearsEpilepsy", "OnsetAge")

  dat <- read_csv(file, show_col_types = FALSE) |>
    dplyr::select(all_of(c(base_cols, var_name))) |>
    rename_with(~"var_name", all_of(var_name)) |>
    drop_na(var_name)

  .factorise_human(dat)
}

#' Load a human AP feature from the core AP stats sheet, joined with metadata
#' from the core dataset.
#'
#' @param var_name Column in Human_core_ap_stats.csv (e.g. "Amplitude01").
#' @param data_dir Path to the data/ folder.
#' @return A tibble with base columns + the target variable.
load_human_ap <- function(var_name, data_dir = here::here("data")) {
  core_file <- file.path(data_dir, "Human_core_dataset.csv")
  ap_file   <- file.path(data_dir, "Human_core_ap_stats.csv")
  stopifnot(file.exists(core_file), file.exists(ap_file))

  base_cols <- c("SubjectSerial", "CellSerial", "Dataset", "Sex",
                 "Age", "AgeCat", "BrainArea", "SomaDepth",
                 "Etiology", "EtiologyGrp", "YearsEpilepsy", "OnsetAge")

  dat_meta <- read_csv(core_file, show_col_types = FALSE) |>
    dplyr::select(all_of(base_cols))

  dat_feat <- read_csv(ap_file, show_col_types = FALSE) |>
    dplyr::select(CellSerial, all_of(var_name))

  dat <- dplyr::inner_join(dat_meta, dat_feat, by = "CellSerial") |>
    rename_with(~"var_name", all_of(var_name)) |>
    drop_na(var_name)

  .factorise_human(dat)
}

#' Load an additional human dataset (the infant extension).
#'
#' @param dataset "infant".
#' @param var_name The electrophysiological feature column name (e.g. "Ri").
#' @param data_dir Path to the data/ folder.
#' @return A tibble with base columns + the target variable.
load_human_additional <- function(dataset, var_name, data_dir = here::here("data")) {
  if (!dataset %in% names(.human_additional_files)) {
    stop("Unknown dataset '", dataset, "'. Expected one of: ",
         paste(names(.human_additional_files), collapse = ", "), call. = FALSE)
  }
  file <- file.path(data_dir, .human_additional_files[[dataset]])
  stopifnot(file.exists(file))

  base_cols <- c("SubjectSerial", "CellSerial", "Dataset", "Sex",
                 "Age", "AgeCat", "BrainArea", "SomaDepth",
                 "Etiology", "EtiologyGrp", "YearsEpilepsy", "OnsetAge")

  # Keep the base columns present in this file (the infant set lacks some); the
  # required ones must be there.
  header    <- names(read_csv(file, n_max = 0, show_col_types = FALSE))
  required  <- c("SubjectSerial", "CellSerial", "Dataset", "Age", "AgeCat", "SomaDepth")
  missing   <- setdiff(c(required, var_name), header)
  if (length(missing)) {
    stop("load_human_additional('", dataset, "'): missing required column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  keep_cols <- intersect(c(base_cols, var_name), header)

  dat <- read_csv(file, show_col_types = FALSE) |>
    dplyr::select(all_of(keep_cols)) |>
    rename_with(~"var_name", all_of(var_name)) |>
    drop_na(var_name)

  .factorise_human(dat)
}

#' Internal: apply standard factor conversions to human data. `Dataset` (CORE for the
#' core temporal cohort, BAR for the infant extension) has CORE as its
#' reference level where present.
.factorise_human <- function(dat) {
  if ("Dataset" %in% names(dat)) {
    dat$Dataset <- as.factor(dat$Dataset)
    if ("CORE" %in% levels(dat$Dataset)) dat$Dataset <- relevel(dat$Dataset, ref = "CORE")
  }
  dat$Sex           <- as.factor(dat$Sex)
  dat$SubjectSerial <- as.factor(dat$SubjectSerial)
  dat$BrainArea     <- as.factor(dat$BrainArea)
  dat$AgeCat        <- factor(dat$AgeCat,
                              levels = c("Infancy", "Childhood", "Adolescence", "Adulthood"))
  if ("Etiology"    %in% names(dat)) dat$Etiology    <- as.factor(dat$Etiology)
  if ("EtiologyGrp" %in% names(dat)) dat$EtiologyGrp <- as.factor(dat$EtiologyGrp)
  dat
}

#' Internal: apply standard factor conversions to mouse data.
.factorise_mouse <- function(dat) {
  if ("Dataset" %in% names(dat)) {
    dat$Dataset <- as.factor(dat$Dataset)
    if ("CORE" %in% levels(dat$Dataset)) dat$Dataset <- relevel(dat$Dataset, ref = "CORE")
  }
  dat$SubjectSerial <- as.factor(dat$SubjectSerial)
  dat$AgeCat        <- factor(dat$AgeCat,
                              levels = c("Infancy", "Childhood",
                                         "Adolescence", "Adulthood"))
  dat$BrainArea     <- as.factor(dat$BrainArea)
  if ("Temporal cortex" %in% levels(dat$BrainArea)) dat$BrainArea <- relevel(dat$BrainArea, ref = "Temporal cortex")
  dat
}

#' Internal: warn when cells of one file have no CellSerial match in the other (the
#' core dataset and the core AP stats describe one cohort and share CellSerial).
.warn_cell_key_drift <- function(keys, ref_keys, caller, ref_file) {
  n <- sum(!keys %in% ref_keys)
  if (n > 0L)
    warning(sprintf(
      "%s: %d of %d cells have no CellSerial match in %s - the cell keys have drifted.",
      caller, n, length(keys), ref_file), call. = FALSE)
  invisible(n)
}

#' Internal: shared reader for mouse CSVs (selects base + response, drops NAs,
#' applies factor conversions).
.read_mouse_csv <- function(file, var_name) {
  stopifnot(file.exists(file))

  base_cols <- c("SubjectSerial", "CellSerial", "Dataset",
                 "Age", "AgeCat",
                 "BrainArea", "SomaDepth")

  dat <- read_csv(file, show_col_types = FALSE) |>
    dplyr::select(all_of(c(base_cols, var_name))) |>
    rename_with(~"var_name", all_of(var_name)) |>
    drop_na(var_name)

  .factorise_mouse(dat)
}

#' Load the mouse core dataset (Mouse_core_dataset.csv).
#'
#' The core sheet is already restricted to the core cohort (CORE, temporal
#' cortex); no additional filtering is required.
#'
#' @param var_name The electrophysiological feature column name (e.g. "Ri").
#' @param data_dir Path to the data/ folder.
#' @return A tibble with base columns + the target variable, NAs dropped.
load_mouse_core <- function(var_name, data_dir = here::here("data")) {
  .read_mouse_csv(file.path(data_dir, "Mouse_core_dataset.csv"), var_name)
}

#' Load a mouse AP feature from the core AP stats sheet, joined with metadata
#' from the core dataset.
#'
#' @param var_name Column in Mouse_core_ap_stats.csv (e.g. "Amplitude01").
#' @param data_dir Path to the data/ folder.
#' @return A tibble with base columns + the target variable, NAs dropped.
load_mouse_ap <- function(var_name, data_dir = here::here("data")) {
  core_file <- file.path(data_dir, "Mouse_core_dataset.csv")
  ap_file   <- file.path(data_dir, "Mouse_core_ap_stats.csv")
  stopifnot(file.exists(core_file), file.exists(ap_file))

  base_cols <- c("SubjectSerial", "CellSerial", "Dataset",
                 "Age", "AgeCat", "BrainArea", "SomaDepth")

  dat_meta <- read_csv(core_file, show_col_types = FALSE) |>
    dplyr::select(all_of(base_cols))

  dat_feat <- read_csv(ap_file, show_col_types = FALSE) |>
    dplyr::select(CellSerial, all_of(var_name))

  .warn_cell_key_drift(dat_meta$CellSerial, dat_feat$CellSerial,
                       sprintf("load_mouse_ap(\"%s\")", var_name), basename(ap_file))

  dat <- dplyr::inner_join(dat_meta, dat_feat, by = "CellSerial") |>
    rename_with(~"var_name", all_of(var_name)) |>
    drop_na(var_name)

  .factorise_mouse(dat)
}

# ── Preprocessing ────────────────────────────────────────────────────────────

#' Scale and transform variables for modelling.
#'
#' Adds age_scaled, soma_depth_scaled, var_scaled, log_var, log_var_scaled, log_age.
#'
#' @param dat Data frame from a load_human*() or load_mouse*() loader.
#' @param var_scale_factor Divisor for the response variable.
#' @param species "human" or "mouse".
#' @return A list with $dat and $sf (scale factors).
prep_for_modelling <- function(dat, var_scale_factor, species = "human") {

  if (!species %in% c("human", "mouse"))
    stop("species must be 'human' or 'mouse'")

  age_sf <- 10
  dat$age_scaled <- dat$Age / age_sf

  soma_sf <- if (species == "human") 1000 else 100
  dat$soma_depth_scaled <- dat$SomaDepth / soma_sf

  dat$var_scaled     <- dat$var_name / var_scale_factor
  dat$log_var        <- log(dat$var_name)
  dat$log_var_scaled <- log(dat$var_scaled)
  dat$log_age        <- log(dat$Age)

  sf <- list(
    var_scale_factor        = var_scale_factor,
    age_scale_factor        = age_sf,
    soma_depth_scale_factor = soma_sf
  )

  list(dat = dat, sf = sf)
}

# ── Plot theme ───────────────────────────────────────────────────────────────

#' ggplot theme used by every notebook figure.
theme_publication <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      aspect.ratio     = 1,
      axis.line        = element_line(colour = "black"),
      axis.ticks       = element_line(colour = "black"),
      panel.grid.major = element_line(colour = "grey90"),
      panel.grid.minor = element_line(colour = "grey95"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      legend.position  = "bottom",
      plot.title       = element_text(face = "bold", hjust = 0)
    )
}

# ── Save helpers ─────────────────────────────────────────────────────────────

#' Save a fitted model object as .rds into models/[feature_name]/[subfolder]/.
save_model <- function(model, feature_name, filename,
                       subfolder = NULL) {
  dir <- if (!is.null(subfolder)) {
    here::here("models", feature_name, subfolder)
  } else {
    here::here("models", feature_name)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  saveRDS(model, file.path(dir, filename))
}

#' Coefficient table for a gamlssMX mixture fit, as long-format rows.
#'
#' One row per coefficient with a standard error, Wald z and p-value, in the _mx
#' core-parameter schema. Standard errors come from the observed information of the
#' full mixture log-likelihood, sum_i log( sum_k pi_ik f(y_i | mu_ik, sigma_ik) ),
#' differentiated numerically in all coefficients at once, so the mixing coefficients
#' have standard errors too.
#'
#' Components are labelled comp{k}_{mu,sigma}; mixing_comp{k} rows are the log-odds of
#' component k against component 1. Component numbers can swap between fits, so read the
#' `component_label` column: "low" and "high" by the mean of each component's
#' hard-assigned cells ("mid1", ... in between), and "{label of k}_vs_{label of
#' reference}" for mixing rows.
#'
#' A trailing model_selection row, `mode_offset_max_se`, gives the largest
#' single-parameter Newton step from the reported estimates, in standard errors (how far
#' they sit from the likelihood mode).
#'
#' @param mx            the selected gamlssMX fit
#' @param data          the data frame it was fitted on (the mixing design matrix is
#'                      rebuilt from it and checked against the fitted mixing weights)
#' @param feature_name  feature label written to the `feature` column
#' @param scale         response scale label (default "log")
mixture_param_rows <- function(mx, data, feature_name, scale = "log") {
  stopifnot(inherits(mx, "gamlssMX"))
  if (!requireNamespace("numDeriv", quietly = TRUE)) {
    stop("mixture_param_rows() needs the numDeriv package.")
  }
  if (!is.null(mx$weights) &&
      !isTRUE(all.equal(unname(mx$weights), rep(1, length(mx$weights))))) {
    stop("mixture_param_rows() does not support prior weights.")
  }

  caller_env <- parent.frame()
  K    <- length(mx$models)
  pars <- mx$models[[1]]$parameters
  y    <- mx$models[[1]]$y
  dfun <- get(paste0("d", mx$models[[1]]$family[1]),
              envir = asNamespace("gamlss.dist"))
  linkinv <- function(link) {
    switch(link,
           identity = function(eta) eta,
           log      = exp,
           stats::make.link(link)$linkinv)
  }

  # Component labels, by the mean response of each component's hard-assigned cells.
  comp_label <- rep(NA_character_, K)
  if (K > 1) {
    hard <- max.col(mx$post.prob, ties.method = "first")
    ord  <- order(vapply(seq_len(K), function(k) mean(y[hard == k]), numeric(1)))
    comp_label[ord[1]] <- "low"
    comp_label[ord[K]] <- "high"
    if (K > 2) for (i in 2:(K - 1)) comp_label[ord[i]] <- paste0("mid", i - 1)
  }

  # One block per (component, distribution parameter), then one per non-reference
  # mixing equation. Each block owns a slice of the stacked coefficient vector.
  blocks <- list()
  for (k in seq_len(K)) {
    m <- mx$models[[k]]
    for (p in pars) {
      X <- m[[paste0(p, ".x")]]
      if (is.null(X)) {
        X <- stats::model.matrix(
          stats::delete.response(stats::terms(m[[paste0(p, ".terms")]])), data)
      }
      cf <- m[[paste0(p, ".coefficients")]]
      blocks[[length(blocks) + 1L]] <- list(
        component = paste0("comp", k, "_", p), label = comp_label[k],
        terms = names(cf), coef = cf,
        X = X, par = p, k = k, mixing = FALSE,
        inv = linkinv(m[[paste0(p, ".link")]]))
    }
  }
  if (K > 1) {
    pi_call    <- mx$call$pi.formula
    pi_formula <- if (is.null(pi_call)) {
      ~ 1
    } else {
      # literal in the call, or the name of a formula held in the caller
      tryCatch(stats::as.formula(pi_call),
               error = function(e) stats::as.formula(eval(pi_call, caller_env)))
    }
    X_pi <- stats::model.matrix(pi_formula, data = data)
    # coef() gives a vector for K = 2 and a (K-1) x p matrix beyond that
    cf_pi <- stats::coef(mx$model.pi)
    B     <- if (is.matrix(cf_pi)) cf_pi else matrix(cf_pi, nrow = 1)
    for (j in seq_len(K - 1)) {
      blocks[[length(blocks) + 1L]] <- list(
        component = paste0("mixing_comp", j + 1),
        label = paste0(comp_label[j + 1], "_vs_", comp_label[1]),
        terms = colnames(X_pi),
        coef = B[j, ], X = X_pi, par = "pi", k = j + 1, mixing = TRUE, inv = NULL)
    }
    # Check that `data` reproduces the fitted mixing weights (ns() knots are read off it).
    eta <- cbind(0, X_pi %*% t(B))
    pw  <- exp(eta - apply(eta, 1, max))
    pw  <- pw / rowSums(pw)
    if (max(abs(pw - mx$prob)) > MIX_WEIGHT_TOL) {
      stop("mixture_param_rows(): mixing weights rebuilt from `data` do not ",
           "match the fit -- `data` is not what the model was fitted on.")
    }
  }

  lens  <- vapply(blocks, function(b) length(b$coef), integer(1))
  idx   <- split(seq_len(sum(lens)), rep(seq_along(lens), lens))
  theta <- unlist(lapply(blocks, `[[`, "coef"), use.names = FALSE)

  loglik <- function(th) {
    dpar   <- replicate(K, list(), simplify = FALSE)
    eta_pi <- matrix(0, nrow = length(y), ncol = K)
    for (i in seq_along(blocks)) {
      b  <- blocks[[i]]
      lp <- as.numeric(b$X %*% th[idx[[i]]])
      if (b$mixing) eta_pi[, b$k] <- lp else dpar[[b$k]][[b$par]] <- b$inv(lp)
    }
    pw <- exp(eta_pi - apply(eta_pi, 1, max))
    pw <- pw / rowSums(pw)
    dens <- 0
    for (k in seq_len(K)) {
      dens <- dens + pw[, k] * do.call(dfun, c(list(y), dpar[[k]], list(log = FALSE)))
    }
    sum(log(dens))
  }

  dev_rebuilt <- -2 * loglik(theta)
  dev_gap <- abs(dev_rebuilt - mx$G.deviance)
  if (!is.finite(dev_gap)) {
    # Non-finite when a cell sits at ~0 mixture density; the SE step below then gives NA.
    warning("mixture_param_rows(): the deviance self-check is non-finite (rebuilt ",
            round(dev_rebuilt, 3), " vs fit's ", round(mx$G.deviance, 3),
            ") -- a cell sits at ~0 mixture density; standard errors may be unreliable.")
  } else if (dev_gap > MIX_DEVIANCE_TOL) {
    warning("mixture_param_rows(): rebuilt deviance ", round(dev_rebuilt, 3),
            " differs from the fit's own ", round(mx$G.deviance, 3),
            "; standard errors may not describe this fit.")
  }

  se        <- rep(NA_real_, length(theta))
  offset_se <- NA_real_
  V <- try(solve(-numDeriv::hessian(loglik, theta)), silent = TRUE)
  if (inherits(V, "try-error") || !all(is.finite(diag(V))) || any(diag(V) <= 0)) {
    warning("mixture_param_rows(): observed information is not positive ",
            "definite for ", feature_name, "; standard errors set to NA.")
  } else {
    se        <- sqrt(diag(V))
    offset_se <- max(abs(as.numeric(V %*% numDeriv::grad(loglik, theta)) / se))
  }
  z <- theta / se

  rbind(
    data.frame(
      effect          = "fixed",
      component       = rep(vapply(blocks, function(b) b$component, character(1)), lens),
      component_label = rep(vapply(blocks, function(b) b$label, character(1)), lens),
      term            = unlist(lapply(blocks, `[[`, "terms"), use.names = FALSE),
      estimate  = theta,
      std.error = se,
      statistic = z,
      p.value   = 2 * stats::pnorm(-abs(z)),
      feature   = feature_name, scale = scale, stringsAsFactors = FALSE),
    data.frame(
      effect    = "model_selection", component = "model",
      component_label = NA_character_,
      term      = "mode_offset_max_se", estimate = offset_se,
      std.error = NA_real_, statistic = NA_real_, p.value = NA_real_,
      feature   = feature_name, scale = scale, stringsAsFactors = FALSE)
  )
}

#' BIC evidence for the number of components of a gamlssMX mixture fit, as model-level
#' rows (effect = "model_selection", component = "model") in the schema of
#' mixture_param_rows(), with the inferential columns NA.
#'
#' Terms returned:
#'   n_components        components retained (1 or 2)
#'   bic_k1, bic_k2      BIC of the 1- and 2-component fits (penalty k = log n)
#'   delta_bic_k2_vs_k1  bic_k1 - bic_k2; > 0 favours two components
#'                       (> 10 is the selection threshold used in the notebooks)
#'   delta_bic_sigma     (K = 2 only) BIC gain of age-varying over constant sigma;
#'                       0 if sigma ~ 1 is retained
#'
#' @param mx_best       the selected gamlssMX fit (= mx_k1 when K = 1 retained)
#' @param mx_k1,mx_k2   the 1- and 2-component fits, for the K comparison
#' @param n_obs         number of observations (BIC penalty k = log(n_obs))
#' @param feature_name  feature label written to the `feature` column
#' @param scale         response scale label (default "log")
mixture_evidence_rows <- function(mx_best, mx_k1, mx_k2, n_obs, feature_name,
                                  scale = "log") {
  bic    <- function(m) GAIC(m, k = log(n_obs))
  bic_k1 <- bic(mx_k1)
  bic_k2 <- bic(mx_k2)
  n_comp <- length(mx_best$models)

  term     <- c("n_components", "bic_k1", "bic_k2", "delta_bic_k2_vs_k1")
  estimate <- c(n_comp,          bic_k1,   bic_k2,   bic_k1 - bic_k2)

  if (n_comp >= 2) {
    term     <- c(term,     "delta_bic_sigma")
    estimate <- c(estimate, bic_k2 - bic(mx_best))
  }

  data.frame(effect = "model_selection", component = "model",
             component_label = NA_character_,
             term = term, estimate = estimate,
             std.error = NA_real_, statistic = NA_real_, p.value = NA_real_,
             feature = feature_name, scale = scale,
             stringsAsFactors = FALSE)
}

#' Joint Wald test of the age effect of a glmmTMB fit, as long-format rows to bind onto
#' the core parameter table.
#'
#' W = c' (L V L')^-1 c with c = L b (b the fixed effects, V their covariance), referred to
#' chi-square with df = rank of L. The age terms are the coefficients whose names contain
#' `age_scaled` and not `APnr` (by-AP-number models are tested at AP1). With an age x
#' soma_depth interaction the test is of
#'
#'     age_effect(d) = beta_age + d * beta_{age:depth},   d = median(soma_depth_scaled)
#'
#' (L = [I | d*I]); without one, of the age main effects. On a modelling error it warns
#' and returns the same rows with NA statistics.
#'
#' @param model         the final glmmTMB fit (h_best / m_best)
#' @param dat           the data frame it was fitted on (for the median depth)
#' @param feature_name  feature label written to the `feature` column
#' @param scale         response scale label (default "log")
#' @param analysis      optional analysis tag, e.g. "by_apnr", added as a column
#' @return data.frame in the core-parameter column vocabulary
age_wald_rows <- function(model, dat, feature_name, scale = "log", analysis = NULL) {
  stopifnot(inherits(model, "glmmTMB"))
  # Loading the namespace registers glmmTMB's summary() and vcov() methods.
  if (!requireNamespace("glmmTMB", quietly = TRUE)) {
    stop("age_wald_rows() requires the glmmTMB package", call. = FALSE)
  }

  mk <- function(df_age, chisq, p, depth_um, terms) {
    rows <- rbind(
      data.frame(effect = "age_effect", component = "wald",
                 term = "age_at_median_depth", estimate = NA_real_,
                 std.error = NA_real_, statistic = chisq, p.value = p,
                 group = terms, stringsAsFactors = FALSE),
      data.frame(effect = "model_selection", component = "age_effect",
                 term = c("df_age", "eval_depth_um"),
                 estimate = c(df_age, depth_um),
                 std.error = NA_real_, statistic = NA_real_, p.value = NA_real_,
                 group = NA_character_, stringsAsFactors = FALSE)
    )
    rows$feature <- feature_name
    rows$scale   <- scale
    if (!is.null(analysis)) rows$analysis <- analysis
    rows
  }

  res <- tryCatch({
    co <- summary(model)$coefficients$cond
    V  <- vcov(model)$cond
    nm <- rownames(co)

    keep <- grepl("age_scaled", nm) & !grepl("APnr", nm)
    if (!any(keep)) {
      warning("age_wald_rows: no age term in the mean model for '", feature_name,
              "'; returning NA rows", call. = FALSE)
      return(mk(0L, NA_real_, NA_real_, NA_real_, NA_character_))
    }

    im <- which(keep & !grepl(":", nm))                 # age main effects
    ii <- which(keep & grepl("soma_depth", nm))         # age x depth

    if (length(ii)) {
      dmed <- stats::median(dat$soma_depth_scaled, na.rm = TRUE)
      idx  <- c(im, ii)
      k    <- length(im)
      L    <- cbind(diag(k), dmed * diag(k))
      cv   <- L %*% co[idx, 1]
      S    <- L %*% V[idx, idx, drop = FALSE] %*% t(L)
      depth_um <- round(dmed * 1000)
    } else {
      idx <- which(keep)
      k   <- length(idx)
      cv  <- matrix(co[idx, 1], ncol = 1)
      S   <- V[idx, idx, drop = FALSE]
      depth_um <- NA_real_
    }

    W <- as.numeric(t(cv) %*% solve(S) %*% cv)
    mk(k, W, stats::pchisq(W, k, lower.tail = FALSE), depth_um,
       paste(nm[which(keep)], collapse = " + "))
  }, error = function(e) {
    warning("age_wald_rows failed for '", feature_name, "': ", conditionMessage(e),
            call. = FALSE)
    NULL
  })

  if (is.null(res)) mk(NA_integer_, NA_real_, NA_real_, NA_real_, NA_character_) else res
}

#' Refit a glmmTMB model, retrying when the default fit does not converge.
#'
#' Evaluates `expr` (typically an `update()` call) in the caller's frame. If that fit
#' errors, has no positive-definite Hessian, or has a non-finite log-likelihood:
#'   1. the same call is retried with optim(BFGS);
#'   2. otherwise parameters on a flat boundary are fixed at their estimates and the others
#'      re-optimised from the fit's own estimates (fix_boundary_fit(), as step 1 of
#'      loo_fold_rule()), first on the nlminb fit, then on the BFGS fit.
#' `attr(fit, "optimizer")` records the step that succeeded: "nlminb", "BFGS",
#' "nlminb, boundary fixed (<parameters>)", or "n.c." when none did (the nlminb fit is
#' returned).
refit_glmmTMB <- function(expr, envir = parent.frame()) {
  expr <- substitute(expr)
  converged <- function(m) inherits(m, "glmmTMB") && isTRUE(m$sdr$pdHess) &&
    is.finite(as.numeric(logLik(m)))
  fit <- tryCatch(eval(expr, envir), error = function(e) NULL)
  if (converged(fit)) {
    attr(fit, "optimizer") <- "nlminb"
    return(fit)
  }
  expr_bfgs <- expr
  expr_bfgs$control <- quote(glmmTMB::glmmTMBControl(optimizer = optim,
                                                     optArgs = list(method = "BFGS")))
  fit_bfgs <- tryCatch(eval(expr_bfgs, envir), error = function(e) NULL)
  if (converged(fit_bfgs)) {
    attr(fit_bfgs, "optimizer") <- "BFGS"
    return(fit_bfgs)
  }
  for (f in list(fit, fit_bfgs)) {
    fb <- fix_boundary_fit(f, envir)
    if (converged(fb)) {
      attr(fb, "optimizer") <- paste0("nlminb, boundary fixed (", attr(fb, "fixed"), ")")
      return(fb)
    }
  }
  if (is.null(fit)) fit <- fit_bfgs
  if (!is.null(fit)) attr(fit, "optimizer") <- "n.c."
  fit
}

#' Refit a glmmTMB fit with its flat-boundary parameters fixed at their estimates.
#'
#' The parameters fixed are those of loo_fold_rule() (t df above LOO_TDF_MAX, random-effect
#' log-SDs below LOO_LOGSD_MIN) and a dispersion intercept below LOO_LOGSD_MIN (a residual
#' SD at zero in the reference level, as for AP1 amplitude). The others are re-optimised from
#' the fit's own estimates. The stored call keeps only the fixed values (start and map), so a
#' model made from the refit by update() of the mean formula keeps them, and the two are
#' compared on the same fixed values. Returns the refit with attribute "fixed" (the parameter
#' groups fixed), or NULL when no parameter is on a boundary or the refit fails.
fix_boundary_fit <- function(f, envir = parent.frame()) {
  if (!inherits(f, "glmmTMB")) return(NULL)
  pl  <- f$obj$env$parList(f$fit$par, f$fit$parfull)
  map <- list()
  if (length(pl$psi) && all(is.finite(pl$psi)) && any(pl$psi > log(LOO_TDF_MAX)))
    map$psi <- factor(ifelse(pl$psi > log(LOO_TDF_MAX), NA, seq_along(pl$psi)))
  if (length(pl$theta) && any(pl$theta < LOO_LOGSD_MIN))
    map$theta <- factor(ifelse(pl$theta < LOO_LOGSD_MIN, NA, seq_along(pl$theta)))
  bd <- intersect(c("betadisp", "betad"), names(pl))[1]
  if (!is.na(bd) && length(pl[[bd]]) && pl[[bd]][1] < LOO_LOGSD_MIN)
    map[[bd]] <- factor(c(NA, seq_along(pl[[bd]])[-1]))
  if (!length(map)) return(NULL)
  st <- pl[intersect(names(pl), c("beta", "betadisp", "betad", "theta", "psi"))]
  cl <- f$call
  cl$start <- st[vapply(st, length, 1L) > 0]
  cl$map   <- map
  out <- tryCatch(eval(cl, envir), error = function(e) NULL)
  if (is.null(out)) return(NULL)
  out$call$start <- pl[names(map)]
  attr(out, "fixed") <- paste(names(map), collapse = "+")
  out
}

#' Save a self-contained model bundle to models/<feature_name>/[subfolder]/.
#'
#' The bundle holds what is needed to predict from or refit the model: the fitted model,
#' the data used, the response name, the mean and dispersion formulas, the family, the
#' scale factors, the age grid (default: the species grid of R/age_grids.R) and the
#' back-transform. The engine is taken from the model class. Returns the path invisibly.
save_model_bundle <- function(model, dat, response_name,
                              feature_name, filename,
                              sf, species,
                              back_transform = c("identity", "exp"),
                              shift = 0,
                              subfolder = NULL,
                              age_grid = NULL) {
  back_transform <- match.arg(back_transform)

  # `shift` is the additive constant in a shifted back-transform: response fit as
  # log(y - shift), so original = exp(fitted) + shift (e.g. sag ratio on
  # log(sag - 0.9) records shift = 0.9). Default 0 = plain log/identity.

  engine <- if (inherits(model, "glmmTMB")) {
    "glmmTMB"
  } else if (inherits(model, "gamlssMX")) {
    "gamlssMX"
  } else if (inherits(model, "gamlss")) {
    "gamlss"
  } else {
    stop("Unsupported model class: ", paste(class(model), collapse = "/"))
  }

  mean_formula <- if (engine == "glmmTMB") {
    formula(model, component = "cond")
  } else if (engine == "gamlssMX") {
    stats::formula(model$models[[1]])
  } else {
    stats::formula(model)
  }
  disp_formula <- if (engine == "glmmTMB") {
    formula(model, component = "disp")
  } else if (engine == "gamlssMX") {
    model$models[[1]]$sigma.formula
  } else {
    NULL
  }
  family_obj <- if (engine == "glmmTMB") {
    family(model)
  } else if (engine == "gamlssMX") {
    model$family
  } else {
    model$family
  }

  # Age grid for trajectory predictions. Default = canonical species grid from
  # R/age_grids.R; the spec used is recorded as age_grid_spec so a consumer can
  # re-resolve it. A caller-supplied grid is tagged "custom".
  if (is.null(age_grid)) {
    ag_env <- new.env()
    sys.source(here::here("R", "age_grids.R"), envir = ag_env)
    # Infant bundles (filename contains "infant") use the lower-extended human
    # grid; all others use the species grid.
    age_grid_spec <- if (species == "human" &&
                         grepl("infant", filename, ignore.case = TRUE)) {
      "human_infant"
    } else {
      species
    }
    age_grid <- tryCatch(
      ag_env$resolve_age_grid(age_grid_spec),
      error = function(e)
        stop("save_model_bundle: no default age grid for species '", species,
             "'; pass age_grid explicitly."))
  } else {
    age_grid_spec <- "custom"
  }
  age_grid <- as.numeric(age_grid)

  # Drop the clinical columns the model does not use.
  used <- unique(c(all.vars(mean_formula),
                   if (!is.null(disp_formula)) all.vars(disp_formula),
                   all.vars(model$call),
                   if (engine == "gamlssMX") unlist(lapply(model$models, function(m) all.vars(m$call)))))
  clinical <- c("Sex", "Etiology", "EtiologyGrp", "OnsetAge", "YearsEpilepsy")
  drop_cols <- setdiff(intersect(clinical, names(dat)), used)
  if (length(drop_cols)) dat <- dat[, setdiff(names(dat), drop_cols), drop = FALSE]

  bundle <- list(
    engine           = engine,
    model            = model,
    dat              = dat,
    response_name    = response_name,
    mean_formula     = mean_formula,
    disp_formula     = disp_formula,
    family           = family_obj,
    species          = species,
    feature          = feature_name,
    var_scale_factor = sf$var_scale_factor,
    age_sf           = sf$age_scale_factor,
    soma_sf          = sf$soma_depth_scale_factor,
    age_grid = list(
      min = min(age_grid), max = max(age_grid),
      n = length(age_grid), grid = age_grid
    ),
    age_grid_spec = age_grid_spec,   # "human" | "mouse" | "human_infant" | "custom"
    back_transform = back_transform,
    shift          = shift,
    repo_commit = tryCatch(
      system("git rev-parse HEAD", intern = TRUE, ignore.stderr = TRUE),
      error = function(e) NA_character_
    ),
    r_version      = R.version.string,
    created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )

  dir <- if (!is.null(subfolder)) {
    here::here("models", feature_name, subfolder)
  } else {
    here::here("models", feature_name)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  saveRDS(bundle, file.path(dir, filename))
  invisible(file.path(dir, filename))
}

# ── Leave-one-subject-out cross-validation ─────────────────────────────────

#' Keep a leave-one-subject-out fold only if its fit is at a proper optimum.
#'
#' Every fold is also refitted with optim(BFGS). A fold fit with a positive-definite Hessian
#' is kept, unless the BFGS refit also has one and a log-likelihood higher by more than
#' LOO_LL_TOL: a positive-definite Hessian does not rule out a wrong local optimum. Otherwise,
#' of the following refits with a positive-definite Hessian, the one with the highest
#' log-likelihood is kept:
#'   1. parameters on a flat boundary (t df above 100, i.e. psi > log(100); random-effect
#'      SDs below exp(-7)) fixed at their estimate and the others re-optimised from the
#'      fit's own estimates;
#'   2. the BFGS refit, or, if its Hessian is not positive-definite, step 1 applied to it.
#' If none has a positive-definite Hessian, the fold is excluded.
#'
#' @param fit the fold's glmmTMB fit, or NULL if fitting failed (then excluded).
#' @param env environment in which the fit's call is re-evaluated: the fold's own frame,
#'            where the training data are.
#' @return the fit to predict from, with attribute "loo_status", or NULL (excluded).
loo_fold_rule <- function(fit, env = parent.frame()) {
  ok    <- function(f) inherits(f, "glmmTMB") && isTRUE(f$sdr$pdHess)
  label <- function(f, s) {
    if (s != "converged") message("loo_fold_rule: ", s)
    attr(f, "loo_status") <- s
    f
  }
  refit <- function(cl) tryCatch(eval(cl, env), error = function(e) NULL)
  fix_boundary <- function(f) {
    pl  <- f$obj$env$parList(f$fit$par, f$fit$parfull)
    map <- list()
    if (length(pl$psi) && all(is.finite(pl$psi)) && any(pl$psi > log(LOO_TDF_MAX)))
      map$psi <- factor(ifelse(pl$psi > log(LOO_TDF_MAX), NA, seq_along(pl$psi)))
    if (length(pl$theta) && any(pl$theta < LOO_LOGSD_MIN))
      map$theta <- factor(ifelse(pl$theta < LOO_LOGSD_MIN, NA, seq_along(pl$theta)))
    if (!length(map)) return(NULL)
    start <- pl[intersect(names(pl), c("beta", "betadisp", "betad", "theta", "psi"))]
    cl <- f$call
    cl$start <- start[vapply(start, length, 1L) > 0]
    cl$map   <- map
    refit(cl)
  }
  if (is.null(fit)) return(NULL)
  ll <- function(f) -f$fit$objective
  cl <- fit$call
  cl$control <- quote(glmmTMB::glmmTMBControl(optimizer = optim,
                                              optArgs = list(method = "BFGS")))
  f2 <- refit(cl)
  if (ok(fit)) {
    if (ok(f2) && ll(f2) > ll(fit) + LOO_LL_TOL)
      return(label(f2, "kept, BFGS refit at a higher optimum"))
    return(label(fit, "converged"))
  }
  kept <- list()
  f1 <- fix_boundary(fit)
  if (ok(f1)) kept[["kept, boundary parameter fixed"]] <- f1
  if (ok(f2)) {
    kept[["kept, refitted with BFGS"]] <- f2
  } else if (!is.null(f2)) {
    f3 <- fix_boundary(f2)
    if (ok(f3)) kept[["kept, refitted with BFGS and boundary parameter fixed"]] <- f3
  }
  if (!length(kept)) {
    message("loo_fold_rule: excluded, no proper optimum")
    return(NULL)
  }
  best <- which.max(vapply(kept, ll, numeric(1)))
  label(kept[[best]], names(kept)[best])
}

# ── Clustering helpers ─────────────────────────────────────────────────────

#' Load full human dataset for clustering (all columns, depth-filtered).
#'
#' @param depth_cutoff Maximum soma depth (default 1200 µm).
#' @param data_dir Path to the data/ folder.
#' @return A tibble with all columns, filtered and factorised.
load_human_clustering <- function(depth_cutoff = 1200,
                                  data_dir = here::here("data")) {
  core_file <- file.path(data_dir, "Human_core_dataset.csv")
  ap_file   <- file.path(data_dir, "Human_core_ap_stats.csv")
  stopifnot(file.exists(core_file), file.exists(ap_file))

  dat_core <- read_csv(core_file, show_col_types = FALSE) |>
    dplyr::filter(SomaDepth <= depth_cutoff)

  # AP features from the AP stats file (its column names match Vars2cluster.csv).
  ap_cols <- c("Thresh01",    "threshTrainAp",  "threshRatio",
               "Amplitude01", "ampTrainAp",     "ampRatio",
               "Halfwidth01", "halfwidthTrainAp", "halfwidthRatio",
               "MaxDvdt01",   "maxdvdtTrainAp",   "maxdvdtRatio",
               "MinDvdt01",   "mindvdtTrainAp",   "mindvdtRatio")

  dat_ap <- read_csv(ap_file, show_col_types = FALSE) |>
    dplyr::select(CellSerial, all_of(ap_cols))

  dat <- dplyr::left_join(dat_core, dat_ap, by = "CellSerial")

  dat <- .factorise_human(dat)
  dat$logAge <- log(dat$Age)
  dat
}

#' Read the clustering configuration (data/Vars2cluster.csv).
#'
#' Holds the per-variable flags (e.g. LogTransform) and the feature sets, one TRUE/FALSE
#' column each (e.g. FeatureSet), so a run selects its clustering variables by column name.
#'
#' @param data_dir Path to the data/ folder.
#' @return A tibble with VariableNames, the descriptor columns, and one logical column per
#'   flag or feature set (blank cells FALSE).
load_clustering_config <- function(data_dir = here::here("data")) {
  file <- file.path(data_dir, "Vars2cluster.csv")
  stopifnot(file.exists(file))
  config <- readr::read_csv(file, show_col_types = FALSE)

  # Flag and feature-set columns to logical (blank = FALSE); descriptor columns unchanged.
  descriptor_cols <- c("VariableNames", "EphysDomain", "Polarity")  # Polarity is numeric (-1/+1), not a flag
  bool_cols       <- setdiff(names(config), descriptor_cols)
  for (fc in bool_cols) {
    v <- as.logical(config[[fc]])
    config[[fc]] <- !is.na(v) & v
  }
  config
}

#' Extract the physiological domain map from the clustering config.
#'
#' Variables with NA in EphysDomain (e.g. metadata columns) are left out.
#'
#' @param config Tibble from load_clustering_config() (loaded fresh if omitted).
#' @return Named character vector: names = VariableNames, values = EphysDomain.
load_domain_map <- function(config = load_clustering_config()) {
  if (!"EphysDomain" %in% names(config))
    stop("EphysDomain column not found in Vars2cluster.csv. ",
         "Add a column named 'EphysDomain' with one physiological domain per variable.")
  map <- setNames(config$EphysDomain, config$VariableNames)
  map[!is.na(map)]
}

#' Prepare the z-scored clustering matrix from filtered data + config.
#'
#' Selects the variables in the chosen feature set (\code{set_col}, a logical
#' column of \code{config}), log-transforms where indicated, drops incomplete
#' rows, and z-score standardises.
#'
#' @param dat Tibble from load_human_clustering().
#' @param config Tibble from load_clustering_config().
#' @param set_col Name of the logical config column defining the clustering
#'   variable set (default "FeatureSet").
#' @return A list with \code{data_scaled} (matrix) and \code{complete_rows}
#'   (logical vector the same length as nrow(dat)).
prep_clustering_matrix <- function(dat, config, set_col = "FeatureSet") {
  if (!set_col %in% names(config))
    stop("Feature set '", set_col, "' is not a column in config. Available: ",
         paste(names(config), collapse = ", "))
  clust_vars  <- config$VariableNames[config[[set_col]] == TRUE]
  log_vars    <- config$VariableNames[config$LogTransform == TRUE]
  missing_in_dat <- setdiff(clust_vars, names(dat))
  if (length(missing_in_dat))
    stop("Feature set '", set_col, "' needs columns not present in the data: ",
         paste(missing_in_dat, collapse = ", "))

  dat_selected <- dat |>
    dplyr::select(all_of(clust_vars)) |>
    dplyr::mutate(dplyr::across(
      all_of(log_vars), ~log(.), .names = "log_{.col}"
    ))

  dat_selected <- dat_selected |>
    dplyr::select(-any_of(log_vars)) |>
    dplyr::rename_with(~sub("log_", "", .), starts_with("log_"))

  data_for_clustering <- dat_selected |>
    dplyr::select(all_of(clust_vars))

  complete <- complete.cases(data_for_clustering)
  data_for_clustering <- data_for_clustering[complete, ]
  data_scaled <- scale(data_for_clustering)

  list(data_scaled = data_scaled, complete_rows = complete)
}
