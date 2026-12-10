# Exports every observed cell behind the allometry analyses from the model bundles, including
# cells the fitted model drops for a missing variable (e.g. soma depth). Output:
# output/allometry_cells/<species>_<feature>_allomcells.csv, the bootstrap cellmeta columns plus
# in_model (1 = complete on the model's variables), read by hpc_boot/matlab/read_allom_cells.m.
#   Rscript hpc_boot/rcode/export_allom_cells.R [feature ...]      (default: all listed below)

suppressPackageStartupMessages(library(glmmTMB))   # formula()/fixef() on the bundled models

argf <- commandArgs(FALSE)
script_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "", argf[grep("^--file=", argf)]))),
                       error = function(e) getwd())
repo <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
if (!dir.exists(file.path(repo, "models"))) repo <- getwd()       # sourced interactively from the repo root
out_dir <- file.path(repo, "output", "allometry_cells")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# The allometry features. AP-waveform features come from the by-AP-number bundle at AP 1
# (the ap1_fixdepth variant), the rest from the core bundle.
FEATS <- c(basevm = "core", input_resistance = "core", tau = "core", rheobase = "core",
           chronaxie = "core", ap_stability = "core",
           threshold = "ap", amplitude = "ap", halfwidth = "ap", maxdvdt = "ap", mindvdt = "ap")

cli <- commandArgs(trailingOnly = TRUE)
feats <- if (length(cli)) cli else names(FEATS)
bad <- setdiff(feats, names(FEATS))
if (length(bad)) stop("unknown feature(s): ", paste(bad, collapse = ", "))

# Right-open age bins, as in the cellmeta written by process_boot_res.R.
age_category_spec <- function(species) {
  if (identical(species, "mouse"))
    list(breaks = c(-Inf, 7, 21, 60, Inf), labels = c("Neonate", "Juvenile", "Adolescent", "Adult"))
  else
    list(breaks = c(-Inf, 2, 12, 20, Inf), labels = c("Infant", "Childhood", "Adolescence", "Adulthood"))
}

model_vars <- function(b) {
  v <- tryCatch(all.vars(formula(b$model)), error = function(e) character(0))
  if (identical(b$engine, "glmmTMB")) {
    d <- tryCatch(formula(b$model, component = "disp"), error = function(e) NULL)
    if (!is.null(d)) v <- union(v, all.vars(d))
  }
  v
}

depth_coef_of <- function(b) {
  if (!"soma_depth_scaled" %in% tryCatch(all.vars(formula(b$model)), error = function(e) character(0)))
    return(NA_real_)
  tryCatch({
    co <- if (identical(b$engine, "glmmTMB")) glmmTMB::fixef(b$model)$cond else stats::coef(b$model)
    if ("soma_depth_scaled" %in% names(co)) unname(co[["soma_depth_scaled"]]) else NA_real_
  }, error = function(e) NA_real_)
}

col_or_na <- function(d, nm) if (nm %in% names(d)) d[[nm]] else rep(NA, nrow(d))

for (feat in feats) {
  kind <- FEATS[[feat]]
  for (sp in c("human", "mouse")) {
    bf <- file.path(repo, "models", feat,
                    if (kind == "ap") sprintf("%s_core_by_apnr_bundle.rds", sp) else sprintf("%s_core_bundle.rds", sp))
    if (!file.exists(bf)) { message(sprintf("[allom-cells] %-16s %-5s: no bundle -- skip", feat, sp)); next }
    b <- readRDS(bf); d <- b$dat
    if (kind == "ap") {
      if (!"APnr" %in% names(d)) stop(bf, ": by_apnr bundle has no APnr column")
      d <- d[as.character(d$APnr) == "1", , drop = FALSE]        # the ap1_fixdepth cell set
    }
    if (!"age_scaled" %in% names(d) || is.null(b$age_sf) || is.null(b$response_name))
      stop(bf, ": bundle lacks age_scaled / age_sf / response_name")

    mv <- intersect(model_vars(b), names(b$dat))
    in_model <- if (length(mv)) stats::complete.cases(d[, mv, drop = FALSE]) else rep(TRUE, nrow(d))

    age  <- d$age_scaled * b$age_sf
    acat <- age_category_spec(sp)
    out <- data.frame(
      SubjectSerial = as.character(d$SubjectSerial),
      CellSerial    = as.character(col_or_na(d, "CellSerial")),
      age           = age,
      age_cat       = as.character(cut(age, breaks = acat$breaks, labels = acat$labels, right = FALSE)),
      obs           = as.numeric(d[[b$response_name]]),           # observed response, fit scale
      soma_depth    = as.numeric(col_or_na(d, "soma_depth_scaled")),
      depth_coef    = depth_coef_of(b),                            # constant; NA when no depth term
      in_model      = as.integer(in_model),                        # 0/1
      stringsAsFactors = FALSE)

    of <- file.path(out_dir, sprintf("%s_%s_allomcells.csv", sp, feat))
    write.csv(out, of, row.names = FALSE)

    # Compare with the bootstrap cellmeta when one is present.
    variant <- if (kind == "ap") "ap1_fixdepth" else "fixdepth"
    cmf <- file.path(repo, "hpc_boot", "processed_boot_res", sprintf("%s_%s_%s_cellmeta.csv", sp, feat, variant))
    note <- ""
    if (file.exists(cmf)) {
      cm <- read.csv(cmf, stringsAsFactors = FALSE)
      extra <- sum(!out$CellSerial %in% as.character(cm$CellSerial))
      note <- sprintf(" | cellmeta %d rows, %d cells not in it", nrow(cm), extra)
    }
    message(sprintf("[allom-cells] %-16s %-5s: %3d cells (%3d in model, %2d dropped by the model)%s -> %s",
                    feat, sp, nrow(out), sum(in_model), sum(!in_model), note, basename(of)))
  }
}
