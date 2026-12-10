# Epilepsy etiology and duration comparisons (Supplementary Table 11) for the 12 core human
# features: each bundle's final model refitted on the epilepsy subset, with etiology group,
# epilepsy duration, or duration and its age interaction added. Output: output/human_epilepsy_comparison/<feature>.csv,
# output/human_epilepsy_posthoc/<feature>.csv (Tukey contrasts) and _fits.csv (one row per fit).
#   Rscript --no-init-file scripts/epilepsy_comparison.R [feature ...]   (from the repo root)

suppressPackageStartupMessages({
  library(here)
  library(glmmTMB)
  library(emmeans)
})
source(here::here("R", "functions.R"))  # refit_glmmTMB(), dplyr, readr, splines

ALPHA       <- 0.05   # significance level of the likelihood-ratio tests
YEARS_SCALE <- 10     # epilepsy duration and onset age are entered in units of 10 years

features <- data.frame(
  dir    = c("basevm", "input_resistance", "tau", "sag_ratio", "rheobase", "chronaxie",
             "ap_stability", "threshold", "amplitude", "halfwidth", "maxdvdt", "mindvdt"),
  by_ap  = c(rep(FALSE, 7), rep(TRUE, 5)),
  stringsAsFactors = FALSE
)
features$out    <- ifelse(features$by_ap, paste0(features$dir, "_by_apnr"), features$dir)
features$bundle <- ifelse(features$by_ap, "human_core_by_apnr_bundle.rds", "human_core_bundle.rds")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  bad <- setdiff(args, features$dir)
  if (length(bad)) stop("Unknown feature folder(s): ", paste(bad, collapse = ", "))
  features <- features[features$dir %in% args, ]
}

out_cmp  <- here::here("output", "human_epilepsy_comparison")
out_post <- here::here("output", "human_epilepsy_posthoc")
dir.create(out_cmp,  showWarnings = FALSE, recursive = TRUE)
dir.create(out_post, showWarnings = FALSE, recursive = TRUE)

# Subject-level epilepsy metadata of the core dataset.
core_meta <- readr::read_csv(here::here("data", "Human_core_dataset.csv"),
                             show_col_types = FALSE) |>
  dplyr::select(SubjectSerial, Etiology, EtiologyGrp, YearsEpilepsy, OnsetAge) |>
  dplyr::distinct(SubjectSerial, .keep_all = TRUE)

# Likelihood-ratio test, AIC and BIC of a base model against an extended one.
ep_compare <- function(base, extended, label) {
  a <- anova(base, extended)
  data.frame(
    Comparison    = label,
    df            = a$`Chi Df`[2],
    Chisq         = a$Chisq[2],
    p_value       = a$`Pr(>Chisq)`[2],
    AIC_base      = AIC(base),
    AIC_extended  = AIC(extended),
    dAIC          = AIC(extended) - AIC(base),
    BIC_base      = BIC(base),
    BIC_extended  = BIC(extended),
    dBIC          = BIC(extended) - BIC(base),
    Significant   = (a$`Pr(>Chisq)`[2] < ALPHA),
    stringsAsFactors = FALSE
  )
}

fit_row <- function(feature, model_name, m) {
  data.frame(
    feature   = feature,
    model     = model_name,
    optimizer = if (is.null(m)) "error" else attr(m, "optimizer"),
    pdHess    = if (is.null(m)) NA else isTRUE(m$sdr$pdHess),
    logLik    = if (is.null(m)) NA_real_ else as.numeric(logLik(m)),
    stringsAsFactors = FALSE
  )
}

fits_log <- list()
for (i in seq_len(nrow(features))) {
  f <- features[i, ]
  t0 <- Sys.time()
  b  <- readRDS(here::here("models", f$dir, f$bundle))
  h_best <- b$model

  # ── epilepsy subset ────────────────────────────────────────────────────────
  if (!f$by_ap) {
    # Core features: replace the bundle's subject metadata by that of the core dataset.
    dat_h <- b$dat
    dat_h <- dat_h[, setdiff(names(dat_h), c("Etiology", "EtiologyGrp", "YearsEpilepsy", "OnsetAge"))]
    dat_h <- dplyr::left_join(dat_h, core_meta, by = "SubjectSerial")
    dat_h$Etiology    <- as.factor(dat_h$Etiology)
    dat_h$EtiologyGrp <- as.factor(dat_h$EtiologyGrp)
    dat_ep <- dat_h |>
      dplyr::filter(!is.na(EtiologyGrp), !is.na(YearsEpilepsy), !is.na(OnsetAge)) |>
      droplevels()
  } else {
    # By-AP features: join the subject metadata onto the long AP data.
    dat_long <- b$dat
    dat_long <- dat_long[, setdiff(names(dat_long), c("Etiology", "EtiologyGrp", "YearsEpilepsy", "OnsetAge"))]
    dat_ep <- dat_long |>
      dplyr::left_join(core_meta, by = "SubjectSerial") |>
      dplyr::filter(!is.na(EtiologyGrp), !is.na(YearsEpilepsy), !is.na(OnsetAge)) |>
      droplevels()
    dat_ep$EtiologyGrp <- as.factor(dat_ep$EtiologyGrp)
  }
  dat_ep$YearsEpilepsy_scaled <- dat_ep$YearsEpilepsy / YEARS_SCALE
  age_epilepsy_model        <- lm(YearsEpilepsy_scaled ~ ns(age_scaled, 2), data = dat_ep)
  dat_ep$epilepsy_residuals <- residuals(age_epilepsy_model)

  # ── models ─────────────────────────────────────────────────────────────────
  h_best_ep         <- suppressWarnings(refit_glmmTMB(update(h_best, data = dat_ep)))
  mod_epgrp         <- suppressWarnings(refit_glmmTMB(update(h_best_ep, . ~ . + EtiologyGrp)))
  mod_epdur_res     <- suppressWarnings(refit_glmmTMB(update(h_best_ep, . ~ . + epilepsy_residuals)))
  mod_epdur_res_int <- suppressWarnings(refit_glmmTMB(update(h_best_ep, . ~ . + epilepsy_residuals +
                                                               age_scaled:epilepsy_residuals)))

  # ── comparisons with the base model ────────────────────────────────────────
  int_label <- if (f$by_ap) "add epilepsy_residuals + age:residuals" else
                            "add epilepsy_residuals and age:residuals"
  epilepsy_summary <- rbind(
    ep_compare(h_best_ep, mod_epgrp,         "add EtiologyGrp"),
    ep_compare(h_best_ep, mod_epdur_res,     "add epilepsy_residuals"),
    ep_compare(h_best_ep, mod_epdur_res_int, int_label)
  )
  epilepsy_summary$n_subjects <- length(unique(dat_ep$SubjectSerial))
  epilepsy_summary$n_cells    <- if (f$by_ap) length(unique(dat_ep$CellSerial)) else nrow(dat_ep)
  write.csv(epilepsy_summary, file.path(out_cmp, paste0(f$out, ".csv")), row.names = FALSE)

  # Tukey contrasts between etiology groups (link scale), with the number of donors per group.
  n_grp <- tapply(dat_ep$SubjectSerial, dat_ep$EtiologyGrp, function(x) length(unique(x)))
  post <- tryCatch({
    pr <- as.data.frame(pairs(emmeans::emmeans(mod_epgrp, ~ EtiologyGrp), adjust = "tukey"))
    grp <- do.call(rbind, strsplit(as.character(pr$contrast), " - ", fixed = TRUE))
    data.frame(feature = f$out, contrast = pr$contrast, estimate = pr$estimate, SE = pr$SE,
               df = pr$df, z_ratio = pr[[grep("ratio$", names(pr))[1]]], p_value = pr$p.value,
               n_subjects_1 = as.integer(n_grp[grp[, 1]]), n_subjects_2 = as.integer(n_grp[grp[, 2]]),
               optimizer = attr(mod_epgrp, "optimizer"), stringsAsFactors = FALSE)
  }, error = function(e) {
    message("  post hoc failed: ", conditionMessage(e))
    data.frame(feature = f$out, contrast = NA, estimate = NA, SE = NA, df = NA, z_ratio = NA,
               p_value = NA, n_subjects_1 = NA, n_subjects_2 = NA,
               optimizer = attr(mod_epgrp, "optimizer"))
  })
  write.csv(post, file.path(out_post, paste0(f$out, ".csv")), row.names = FALSE)

  fits_log[[i]] <- rbind(fit_row(f$out, "h_best_ep", h_best_ep),
                         fit_row(f$out, "mod_epgrp", mod_epgrp),
                         fit_row(f$out, "mod_epdur_res", mod_epdur_res),
                         fit_row(f$out, "mod_epdur_res_int", mod_epdur_res_int))
  e <- epilepsy_summary[1, ]
  message(sprintf("%-18s n=%d/%d  etiology: chisq=%s p=%s dBIC=%s  [%s]  %.0fs",
                  f$out, e$n_subjects, e$n_cells, format(round(e$Chisq, 3)), format(signif(e$p_value, 3)),
                  format(round(e$dBIC, 2)), paste(fits_log[[i]]$optimizer, collapse = "/"),
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

fits <- do.call(rbind, fits_log)
fits$R       <- paste(R.version$major, R.version$minor, sep = ".")
fits$glmmTMB <- as.character(utils::packageVersion("glmmTMB"))
fits$TMB     <- as.character(utils::packageVersion("TMB"))
fits_file <- file.path(out_post, "_fits.csv")
if (length(args) > 0 && file.exists(fits_file)) {
  old  <- read.csv(fits_file, stringsAsFactors = FALSE)
  fits <- rbind(old[!old$feature %in% fits$feature, names(fits)], fits)
}
write.csv(fits, fits_file, row.names = FALSE)
