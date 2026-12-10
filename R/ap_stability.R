# The action-potential stability metric APstabilityPCA: PC1 of five use-dependent adaptation
# ratios (late / early spike; half-width as its reciprocal), rescaled so 0 = every property
# collapsed and 1 = every property retained. It is stored as a column of
# data/*_core_ap_stats.csv (see derive_ap_stability_in_file()).

# Ratio columns of the metric; `reciprocal = TRUE` enters the ratio as 1 / ratio.
ap_stability_features <- function() {
  list(
    list(col = "ampRatio",       reciprocal = FALSE),
    list(col = "maxdvdtRatio",   reciprocal = FALSE),
    list(col = "mindvdtRatio",   reciprocal = FALSE),
    list(col = "threshRatio",    reciprocal = FALSE),
    list(col = "halfwidthRatio", reciprocal = TRUE)
  )
}

# Matrix of fractions retained (1 = property unchanged across the train), one column per
# ratio; NA where a ratio is missing.
.ap_stability_fractions <- function(df, features = ap_stability_features()) {
  cols <- vapply(features, `[[`, "", "col")
  miss <- setdiff(cols, names(df))
  if (length(miss))
    stop("ap_stability: missing ratio column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  M <- sapply(features, function(f) {
    x <- suppressWarnings(as.numeric(df[[f$col]]))
    if (isTRUE(f$reciprocal)) 1 / x else x
  })
  if (is.null(dim(M))) M <- matrix(M, nrow = nrow(df))
  colnames(M) <- sub("Ratio$", "", cols)
  M
}

#' Anchored AP-stability index: PC1 of the fractions, mapped linearly so the all-zeros cell
#' is 0 and the all-ones cell is 1 (not clamped).
#'
#' @param coef  coefficients from a previous call (its $coef); when given, the index is
#'              applied with those loadings, centres and anchors instead of refitted.
#' @return list(index = one value per row of df, NA where a ratio is NA; coef = variable,
#'         reciprocal, center, scale, loading, P0, P1, var_explained).
compute_ap_stability_pca <- function(df, coef = NULL, features = ap_stability_features()) {
  M  <- .ap_stability_fractions(df, features)
  ok <- stats::complete.cases(M)
  if (sum(ok) < 3L) stop("ap_stability: fewer than 3 complete rows to fit/apply.", call. = FALSE)

  if (is.null(coef)) {
    pca   <- stats::prcomp(M[ok, , drop = FALSE], center = TRUE, scale. = TRUE)
    rot   <- pca$rotation[, 1]
    center <- pca$center; scale <- pca$scale
    P0 <- sum(((rep(0, ncol(M)) - center) / scale) * rot)   # collapse: all fractions = 0
    P1 <- sum(((rep(1, ncol(M)) - center) / scale) * rot)   # perfect:  all fractions = 1
    ve <- pca$sdev^2 / sum(pca$sdev^2)
    coef <- list(
      variable      = colnames(M),
      reciprocal    = vapply(features, `[[`, logical(1), "reciprocal"),
      center        = as.numeric(center),
      scale         = as.numeric(scale),
      loading       = as.numeric(rot),       # PC1 sign as returned; the anchors set the orientation
      P0            = P0,
      P1            = P1,
      var_explained = as.numeric(ve[1])
    )
  }

  # Apply the coefficients (fitted above or supplied).
  z   <- sweep(sweep(M, 2, coef$center, "-"), 2, coef$scale, "/")
  pc1 <- as.numeric(z %*% coef$loading)
  index <- (pc1 - coef$P0) / (coef$P1 - coef$P0)   # sign-invariant; NA where ratios NA
  list(index = index, coef = coef)
}

#' Recomputes the APstabilityPCA column of a *_core_ap_stats.csv in place and
#' writes the coefficients to `coef_csv` (skipped when NULL).
#'
#' @param label    species label for the log line
#' @return invisibly list(coef, n, ncol)
derive_ap_stability_in_file <- function(ap_csv, coef_csv = NULL, label = "") {
  df  <- utils::read.csv(ap_csv, check.names = FALSE)
  res <- compute_ap_stability_pca(df)
  df[["APstabilityPCA"]] <- res$index          # replaces the column, or appends it
  old <- options(scipen = 999); on.exit(options(old), add = TRUE)
  utils::write.csv(df, ap_csv, row.names = FALSE, na = "")
  if (!is.null(coef_csv))
    utils::write.csv(ap_stability_coef_df(res$coef), coef_csv, row.names = FALSE, na = "")
  message(sprintf("✔ APstabilityPCA recomputed for %s (%d cells, PC1 %.0f%%, anchors %.2f/%.2f)",
                  label, sum(is.finite(res$index)), 100 * res$coef$var_explained,
                  res$coef$P0, res$coef$P1))
  invisible(list(coef = res$coef, n = sum(is.finite(res$index)), ncol = ncol(df)))
}

#' Coefficients as a data frame (the *_ap_stability_coef.csv companion of each AP
#' statistics table).
ap_stability_coef_df <- function(coef) {
  per_var <- data.frame(
    variable   = coef$variable,
    reciprocal = coef$reciprocal,
    center     = coef$center,
    scale      = coef$scale,
    pc1_loading = coef$loading,
    stringsAsFactors = FALSE
  )
  anchors <- data.frame(
    variable = c("__P0_collapse__", "__P1_perfect__", "__pc1_var_explained__"),
    reciprocal = NA, center = NA, scale = NA,
    pc1_loading = c(coef$P0, coef$P1, coef$var_explained),
    stringsAsFactors = FALSE
  )
  rbind(per_var, anchors)
}
