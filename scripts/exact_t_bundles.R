# Exact-likelihood bundles (R/exact_t_lmm.R) for the five mouse models with Student-t df below 2.
# Input: models/<feature>/mouse_<stem>_bundle.rds.
# Output: <out_dir>/<feature>/mouse_<stem>_exact_bundle.rds; out_dir is models/ unless given.
# Run from the repository root: Rscript scripts/exact_t_bundles.R [--out_dir=<folder>]

suppressPackageStartupMessages({ library(glmmTMB); library(splines) })
source(here::here("R", "exact_t_lmm.R"))

DF_CUT <- 2   # Student-t df below which a model gets an exact-likelihood bundle

args    <- commandArgs(trailingOnly = TRUE)
OUT_DIR <- sub("^--out_dir=", "", grep("^--out_dir=", args, value = TRUE))
if (!length(OUT_DIR)) OUT_DIR <- here::here("models")

FITS <- data.frame(
  feature = c("amp_ratio", "thresh_ratio", "isi_ratio", "local_variation", "max_ratio"),
  stem    = c("core", "core", "core_glm", "core_glm", "core_glm"),
  stringsAsFactors = FALSE)

repo_commit <- function() {
  out <- suppressWarnings(tryCatch(
    system2("git", c("-C", shQuote(here::here()), "rev-parse", "HEAD"),
            stdout = TRUE, stderr = FALSE),
    error = function(e) character(0)))
  if (length(out) == 1 && is.null(attr(out, "status"))) out else NA_character_
}

for (i in seq_len(nrow(FITS))) {
  f <- FITS$feature[i]; stem <- FITS$stem[i]
  src <- file.path("models", f, sprintf("mouse_%s_bundle.rds", stem))
  b   <- readRDS(here::here(src))
  nu0 <- exact_t_df(b$model)
  if (!(nu0 < DF_CUT))
    stop(f, ": Student-t df is ", signif(nu0, 3), ", not below ", DF_CUT, "; its glmmTMB bundle serves it")

  ex <- exact_t_lmm(b$model)
  if (!ex$pd || ex$nu_at_bound)
    stop(f, ": the exact-likelihood fit did not reach a proper optimum; inspect it before writing")

  be <- exact_t_bundle(b, ex)
  be$exact_source <- c(bundle = src, method = "R/exact_t_lmm.R")
  be$exact_built  <- list(
    by = "scripts/exact_t_bundles.R",
    repo_commit = repo_commit(),
    r_version = R.version.string,
    glmmTMB = as.character(utils::packageVersion("glmmTMB")),
    created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))

  dst <- file.path(OUT_DIR, f, sprintf("mouse_%s_exact_bundle.rds", stem))
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  saveRDS(be, dst)
  cat(sprintf("  %-16s t df %.3f  subject SD %.4f -> %s\n", f, ex$nu,
              exp(ex$par[["log_sd_subject"]]), dst))
}
