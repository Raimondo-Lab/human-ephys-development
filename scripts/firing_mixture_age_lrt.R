#!/usr/bin/env Rscript
# Overall age tests for the human firing-property models: likelihood-ratio tests of each
# two-component mixture against the same mixture with age removed from all its parameters,
# and a Wald test for the early spike proportion GLMM. Reads models/<feature>/human_core_bundle.rds and
# human_core_glm_bundle.rds; writes output/firing_properties/human_mixture_age_lrt{,_starts}.csv.
#
#   Rscript scripts/firing_mixture_age_lrt.R [--cores 4]

suppressPackageStartupMessages({
  library(glmmTMB); library(splines); library(gamlss); library(gamlss.mx); library(parallel)
})
source(here::here("R", "functions.R"))

N_STARTS    <- 50L     # random EM starts for the full and for the reduced mixture
EM_CC       <- 1e-6    # EM convergence criterion
EM_CYCLES   <- 2000L   # maximum EM cycles
MIN_CELLS   <- 5L      # a component with fewer hard-assigned cells is degenerate
MIN_SHARE   <- 0.02    # ... or with a smaller mean posterior share
MIN_SIGMA   <- 0.05    # ... or with sigma below this fraction of sd(y)
FEATURES    <- c("isi_ratio", "local_variation", "max_freq", "max_ratio")
FEATURE_LABEL <- c(isi_ratio = "Burst index", local_variation = "Local variation",
                   max_freq = "Max firing frequency", max_ratio = "Max ratio",
                   early_spike_proportion = "Early spike proportion")
OUT_DIR <- here::here("output", "firing_properties")

a <- commandArgs(trailingOnly = TRUE)
i <- match("--cores", a)
cores <- if (is.na(i)) 4L else as.integer(a[i + 1])
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Table text of a test, e.g. "χ²(2) = 83.5, p = 5.6×10⁻¹⁹"
fmt_chisq <- function(stat, df, p) {
  sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴",
           "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹",
           "-" = "⁻")
  supify <- function(s) paste(sup[strsplit(s, "")[[1]]], collapse = "")
  fp <- function(p) {
    if (is.na(p)) return("NA")
    if (p >= 0.001) return(sprintf("%.3f", p))
    e <- floor(log10(p)); m <- signif(p / 10^e, 2)
    if (m >= 10) { m <- m / 10; e <- e + 1 }
    sprintf("%.1f×10%s", m, supify(as.character(e)))
  }
  mapply(function(s, d, pp) {
    if (is.na(s)) return(NA_character_)
    sprintf("χ²(%s) = %s, p = %s", format(d), format(signif(s, 3)), fp(pp))
  }, stat, df, p, USE.NAMES = FALSE)
}

drop_age <- function(f) {
  tl <- attr(stats::terms(f), "term.labels")
  keep <- tl[!grepl("age_scaled", tl)]
  lhs <- if (length(f) == 3) f[[2]] else NULL
  if (is.null(lhs)) stats::reformulate(if (length(keep)) keep else "1")
  else stats::reformulate(if (length(keep)) keep else "1", response = lhs)
}
has_age <- function(f) any(grepl("age_scaled", attr(stats::terms(f), "term.labels")))

# One EM start; returns a one-row summary. The low component is the one whose
# hard-assigned cells have the lower mean.
fit_one <- function(spec, seed, thr) {
  ctrl <- gamlss.mx::MX.control(cc = thr$cc, n.cyc = thr$cycles, trace = FALSE, plot = FALSE, seed = seed)
  m <- tryCatch(
    gamlss.mx::gamlssMX(formula = spec$mu, sigma.formula = spec$sigma, pi.formula = spec$pi,
                        family = gamlss.dist::NO, K = 2, data = dat_mx, control = ctrl),
    error = function(e) NULL)
  if (is.null(m) || length(m$models) != 2 || !is.finite(m$G.deviance))
    return(data.frame(spec = spec$name, seed = seed, ok = FALSE, deviance = NA, df = NA,
                      degenerate = NA, n_low = NA, n_high = NA))
  y    <- m$models[[1]]$y
  hard <- max.col(m$post.prob, ties.method = "first")
  cnt  <- tabulate(hard, 2)
  sig  <- vapply(m$models, function(x) min(x$sigma.fv), numeric(1))
  degen <- min(cnt) < thr$cells || min(colMeans(m$post.prob)) < thr$share || min(sig) < thr$sigma * stats::sd(y)
  means <- vapply(1:2, function(k) if (cnt[k]) mean(y[hard == k]) else NA_real_, numeric(1))
  low   <- which.min(means)
  data.frame(spec = spec$name, seed = seed, ok = TRUE, deviance = m$G.deviance, df = m$df.fit,
             degenerate = degen, n_low = cnt[low], n_high = cnt[3 - low])
}
thr <- list(cc = EM_CC, cycles = EM_CYCLES, cells = MIN_CELLS, share = MIN_SHARE, sigma = MIN_SIGMA)

cl <- makeCluster(cores, rscript_args = "--no-init-file")
on.exit(stopCluster(cl), add = TRUE)
clusterEvalQ(cl, { suppressPackageStartupMessages({ library(gamlss); library(gamlss.mx); library(splines) }); NULL })
clusterExport(cl, c("fit_one", "thr"))

results <- list(); starts_log <- list()
for (f in FEATURES) {
  b <- readRDS(here::here("models", f, "human_core_bundle.rds"))
  full <- b$model; stopifnot(inherits(full, "gamlssMX"), length(full$models) == 2)
  dat_mx <- b$dat; n <- nrow(dat_mx)
  mu_f  <- b$mean_formula
  sig_f <- if (is.null(b$disp_formula)) ~ 1 else stats::as.formula(b$disp_formula)
  pi_f  <- stats::as.formula(eval(full$call$pi.formula))
  mu_0 <- drop_age(mu_f); pi_0 <- ~ 1; sig_0 <- drop_age(sig_f)
  sig_has_age <- has_age(sig_f)

  # Full model, and the reduced model with age removed from both component means, the
  # mixing probability and sigma (if sigma depends on age).
  specs <- list(
    list(name = "full", mu = mu_f, sigma = sig_f, pi = pi_f),
    list(name = "all",  mu = mu_0, sigma = if (sig_has_age) sig_0 else sig_f, pi = pi_0)
  )

  tasks <- do.call(c, lapply(specs, function(s)
    lapply(seq_len(N_STARTS), function(sd) list(spec = s, seed = sd))))
  clusterExport(cl, "dat_mx", envir = environment())
  st <- do.call(rbind, parLapplyLB(cl, tasks, function(t) fit_one(t$spec, t$seed, thr)))
  st$feature <- f
  starts_log[[f]] <- st

  # The full model is the saved fit; the reduced model is its lowest-deviance
  # non-degenerate start. *_best_full compares against the better of the saved fit
  # and the full-model starts.
  good <- st[st$ok & !st$degenerate, ]
  best <- function(sel) { g <- good[sel, ]; if (!nrow(g)) NULL else g[which.min(g$deviance), ] }
  bf <- best(good$spec == "full")
  dev_saved <- full$G.deviance; df_full <- full$df.fit
  dev_full  <- dev_saved
  dev_best  <- min(dev_saved, if (!is.null(bf)) bf$deviance else Inf)
  r <- best(good$spec == "all")
  age_removed_from <- if (sig_has_age) "both component means, mixing probability, sigma" else
                                       "both component means and the mixing probability"
  used <- st[st$spec == "all", ]
  if (is.null(r)) {
    results[[length(results) + 1]] <- data.frame(feature = f, comparison = "all",
      age_removed_from = age_removed_from, n_cells = n, df = NA, loglik_full = -dev_full / 2,
      loglik_reduced = NA, delta_loglik = NA, lr_chisq = NA, lr_p = NA, delta_bic = NA,
      full_higher_loglik = NA, lr_chisq_best_full = NA, lr_p_best_full = NA, delta_bic_best_full = NA,
      full_dev_saved = dev_saved, full_dev_multistart = if (!is.null(bf)) bf$deviance else NA,
      reduced_starts = nrow(used), reduced_degenerate = sum(used$degenerate, na.rm = TRUE),
      reduced_failed = sum(!used$ok), stringsAsFactors = FALSE)
  } else {
    ddf <- df_full - r$df
    lr  <- r$deviance - dev_full
    lrb <- r$deviance - dev_best
    results[[length(results) + 1]] <- data.frame(feature = f, comparison = "all",
      age_removed_from = age_removed_from, n_cells = n, df = ddf, loglik_full = -dev_full / 2,
      loglik_reduced = -r$deviance / 2, delta_loglik = lr / 2, lr_chisq = lr,
      lr_p = stats::pchisq(max(lr, 0), ddf, lower.tail = FALSE), delta_bic = lr - ddf * log(n),
      full_higher_loglik = lr > -1e-6,
      lr_chisq_best_full = lrb, lr_p_best_full = stats::pchisq(max(lrb, 0), ddf, lower.tail = FALSE),
      delta_bic_best_full = lrb - ddf * log(n),
      full_dev_saved = dev_saved, full_dev_multistart = if (!is.null(bf)) bf$deviance else NA,
      reduced_starts = nrow(used), reduced_degenerate = sum(used$degenerate, na.rm = TRUE),
      reduced_failed = sum(!used$ok), stringsAsFactors = FALSE)
  }
  cat(sprintf("  %-16s n = %d | full deviance %.3f, best of starts %.3f\n", f, n,
              dev_saved, if (!is.null(bf)) bf$deviance else NA))
}

out <- do.call(rbind, results)
out$label <- unname(FEATURE_LABEL[out$feature])
out$table_text <- ifelse(is.na(out$lr_chisq), NA_character_,
  paste0(fmt_chisq(out$lr_chisq, out$df, out$lr_p), ", ΔBIC = ", sprintf("%+.1f", out$delta_bic)))

# Early spike proportion: Wald test of the age terms of its GLMM; lr_chisq holds the Wald chi-square.
esp_b <- readRDS(here::here("models", "early_spike_proportion", "human_core_glm_bundle.rds"))
esp_w <- suppressWarnings(age_wald_rows(esp_b$model, esp_b$dat, "early_spike_proportion", scale = "original"))
esp <- data.frame(feature = "early_spike_proportion", comparison = "wald",
  age_removed_from = "GLMM mean (age_wald_rows)", n_cells = nrow(esp_b$dat),
  df = esp_w$estimate[esp_w$term == "df_age"], loglik_full = NA, loglik_reduced = NA, delta_loglik = NA,
  lr_chisq = esp_w$statistic[esp_w$effect == "age_effect"], lr_p = esp_w$p.value[esp_w$effect == "age_effect"],
  delta_bic = NA, full_higher_loglik = NA, lr_chisq_best_full = NA, lr_p_best_full = NA,
  delta_bic_best_full = NA, full_dev_saved = NA, full_dev_multistart = NA,
  reduced_starts = NA, reduced_degenerate = NA, reduced_failed = NA,
  label = FEATURE_LABEL[["early_spike_proportion"]], stringsAsFactors = FALSE)
esp$table_text <- fmt_chisq(esp$lr_chisq, esp$df, esp$lr_p)
out <- rbind(out, esp[, names(out)])

write.csv(out, file.path(OUT_DIR, "human_mixture_age_lrt.csv"), row.names = FALSE, na = "")
write.csv(do.call(rbind, starts_log), file.path(OUT_DIR, "human_mixture_age_lrt_starts.csv"),
          row.names = FALSE, na = "")
