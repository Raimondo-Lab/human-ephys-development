#!/usr/bin/env Rscript
# Joint Wald test of the age effect (age_wald_rows() in R/functions.R) for every feature and
# species, from the model bundles in models/. Output: output/age_effect_wald_tests.csv, the
# table the MATLAB figure scripts use to show a feature only if both species have an age effect.
#   Rscript hpc_boot/rcode/age_effect_wald.R [out_csv]

suppressPackageStartupMessages({
    library(glmmTMB)
    library(splines)
})
source(here::here("R", "functions.R"))

options(scipen = 999)   # fixed-decimal numbers in the CSV

args    <- commandArgs(trailingOnly = TRUE)
out_csv <- if (length(args) >= 1) args[1] else file.path("output", "age_effect_wald_tests.csv")

# feature -> (reporting category, bundle stem). AP-waveform features are tested on
# the by-AP-number model at AP1; everything else on the core model.
FEATURES <- list(
    list(f = "input_resistance", type = "intrinsic",           stem = "core"),
    list(f = "tau",              type = "intrinsic",           stem = "core"),
    list(f = "basevm",           type = "intrinsic",           stem = "core"),
    list(f = "rheobase",         type = "intrinsic",           stem = "core"),
    list(f = "chronaxie",        type = "intrinsic",           stem = "core"),
    list(f = "ap_stability",     type = "intrinsic",           stem = "core"),
    list(f = "sag_ratio",        type = "subthreshold_ratio",   stem = "core"),
    list(f = "amp_ratio",        type = "AP_waveform_ratio",    stem = "core"),
    list(f = "halfwidth_ratio",  type = "AP_waveform_ratio",    stem = "core"),
    list(f = "thresh_ratio",     type = "AP_waveform_ratio",    stem = "core"),
    list(f = "maxdvdt_ratio",    type = "AP_waveform_ratio",    stem = "core"),
    list(f = "mindvdt_ratio",    type = "AP_waveform_ratio",    stem = "core"),
    list(f = "amplitude",        type = "AP_waveform_AP1",      stem = "core_by_apnr"),
    list(f = "halfwidth",        type = "AP_waveform_AP1",      stem = "core_by_apnr"),
    list(f = "threshold",        type = "AP_waveform_AP1",      stem = "core_by_apnr"),
    list(f = "maxdvdt",          type = "AP_waveform_AP1",      stem = "core_by_apnr"),
    list(f = "mindvdt",          type = "AP_waveform_AP1",      stem = "core_by_apnr")
)

# pull one value out of the helper's long rows
pick <- function(rows, term, col) {
    v <- rows[[col]][rows$term == term]
    if (!length(v)) NA_real_ else v[1]
}

rows <- list()
for (sp in c("human", "mouse")) {
    for (spec in FEATURES) {
        path <- file.path("models", spec$f, sprintf("%s_%s_bundle.rds", sp, spec$stem))
        # Use the exact-likelihood bundle (<stem>_exact_bundle.rds, from
        # scripts/exact_t_bundles.R) where one exists: its model gives the exact Wald test.
        exact <- sub("_bundle\\.rds$", "_exact_bundle.rds", path)
        if (file.exists(exact)) path <- exact
        if (!file.exists(path)) {
            message(sprintf("  skip %-6s %-18s (no %s)", sp, spec$f, basename(path)))
            next
        }
        b <- tryCatch(readRDS(path), error = function(e) NULL)
        if (is.null(b)) {
            message(sprintf("  FAIL %-6s %-18s unreadable bundle", sp, spec$f)); next
        }
        lr <- suppressWarnings(age_wald_rows(b$model, b$dat, spec$f))

        rows[[length(rows) + 1]] <- data.frame(
            species       = if (sp == "human") "Human" else "Mouse",
            feature       = spec$f,
            type          = spec$type,
            ap_fixed_at   = if (spec$stem == "core_by_apnr") "AP1" else "",
            eval_depth_um = pick(lr, "eval_depth_um", "estimate"),
            df_age        = pick(lr, "df_age", "estimate"),
            wald_chisq    = lr$statistic[lr$effect == "age_effect"][1],
            wald_p        = lr$p.value[lr$effect  == "age_effect"][1],
            stringsAsFactors = FALSE
        )
        message(sprintf("  %-6s %-18s df %s  chisq %s%s", sp, spec$f,
                        format(pick(lr, "df_age", "estimate")),
                        format(lr$statistic[lr$effect == "age_effect"][1], digits = 6),
                        if (grepl("_exact_bundle", path)) "  (exact likelihood)" else ""))
    }
}

stopifnot(length(rows) > 0)
out <- do.call(rbind, rows)
# Deterministic order: species, then strongest age effect first, absent-age last.
out <- out[order(out$species, -replace(out$wald_chisq, is.na(out$wald_chisq), -Inf)), ]

dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(out, out_csv, row.names = FALSE, na = "")
cat(sprintf("\n[age_effect_wald] wrote %s  (%d rows)\n", out_csv, nrow(out)))
