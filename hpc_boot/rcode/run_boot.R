# Parametric bootstrap of one model bundle: draws replicate datasets from the fitted model,
# refits each, and saves the replicate curves of the chosen variant to hpc_boot/boot_res/.
#   Rscript hpc_boot/rcode/run_boot.R <bundle_path> [variant=core] [N=50] [seed]
#   N: the number of converged refits to keep. Environment: SLURM_NTASKS (cores).

suppressPackageStartupMessages({
  library(splines); library(glmmTMB); library(sjPlot)
  library(foreach); library(doParallel); library(parallel)
})

# ---- settings ---------------------------------------------------------------
N_SIMS_DEFAULT <- 50L   # replicates when the N argument is not given
CORES_DEFAULT  <- "4"   # cores when SLURM_NTASKS is not set (a string, as Sys.getenv returns)

# ---- locate + source helpers (same directory as this script) ----------------
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
script_dir <- get_script_dir()
source(file.path(script_dir, "boot_helpers.R"))

# ---- arguments --------------------------------------------------------------
cli <- commandArgs(trailingOnly = TRUE)
if (length(cli) < 1L) stop("Usage: run_boot.R <bundle_path> [variant] [N] [seed]")
bundle_path <- cli[1]
variant     <- if (length(cli) >= 2L) cli[2] else "core"

N <- if (length(cli) >= 3L) as.integer(cli[3]) else N_SIMS_DEFAULT   # refits to keep (converged)
seed    <- if (length(cli) >= 4L) suppressWarnings(as.integer(cli[4])) else NA_integer_
n_cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_NTASKS", unset = CORES_DEFAULT)))
if (is.na(n_cores) || n_cores < 1L) n_cores <- 1L

# ---- load bundle ------------------------------------------------------------
if (!file.exists(bundle_path)) stop("Bundle not found: ", bundle_path)
bundle   <- readRDS(bundle_path)
engine   <- bundle$engine
model    <- bundle$model
dat      <- bundle$dat
rn       <- bundle$response_name
feature  <- bundle$feature

# gamlss bundles: attach gamlss in this process too (the fixdepth setup fits and predicts here).
if (identical(engine, "gamlss")) suppressPackageStartupMessages(library(gamlss))

# Keep the rows complete on the model's variables, i.e. the rows the model was fitted on.
mvars <- all.vars(formula(model))
if (engine == "glmmTMB") {
  disp_f <- tryCatch(formula(model, component = "disp"), error = function(e) NULL)
  if (!is.null(disp_f)) mvars <- union(mvars, all.vars(disp_f))
}
mvars <- intersect(mvars, names(dat))
cc    <- stats::complete.cases(dat[, mvars, drop = FALSE])
if (any(!cc)) {
  message(sprintf("[run_boot] %d/%d rows have NA in model vars (%s) -> using %d complete cases",
                  sum(!cc), nrow(dat), paste(mvars, collapse = ", "), sum(cc)))
  dat <- dat[cc, , drop = FALSE]
}

# Variants: core (mean and variance curves, plus layer curves when the model has
# soma depth); ap1, ap10 (the same at AP 1 or 10, no layers); fixdepth, ap1_fixdepth and
# infant_*_fixdepth (replicate curves and simulated data at a fixed soma depth, for DTW and
# allometry); sex (Sex M and F curves); infant_ns2, infant_ns3 and infant_gamlss_df5 (one mean
# curve).
# variant -> output-curve spec (NULL for the dedicated core/fixdepth paths). The
# partial/mean spec is built by build_partial_spec (boot_helpers.R).
spec       <- if (variant %in% PARTIAL_VARIANTS) build_partial_spec(variant) else NULL
is_fixdepth <- variant %in% FIXDEPTH_VARIANTS   # depth-controlled curves + sims (DTW / allometry)
# AP-number variants: curves at one AP level of a by_apnr model (age x APnr interaction);
# ap1/ap10 give the display curves, ap1_fixdepth the depth-controlled curves for the 1st AP.
# The AP level is parsed from the variant name.
ap_display  <- c("ap1", "ap10")
is_ap       <- variant %in% ap_display || grepl("^ap[0-9]+_fixdepth$", variant)
apnr_level  <- if (is_ap) sub("^ap([0-9]+).*$", "\\1", variant) else NA_character_
known_vars  <- c("core", ap_display, FIXDEPTH_VARIANTS, PARTIAL_VARIANTS)
if (!variant %in% known_vars)
  stop("run_boot: unknown variant '", variant, "'. Known: ", paste(known_vars, collapse = ", "))
if (variant %in% c("core", ap_display) && engine != "glmmTMB")
  stop("variant '", variant, "' expects engine glmmTMB; bundle engine = ", engine)

# Does the (mean) model control for soma_depth? Gates cortical-layer partials in
# `core` and depth-fixing in `fixdepth`; absent for mouse, present for human.
has_soma_depth <- "soma_depth_scaled" %in% all.vars(formula(model))

# Fitted soma_depth coefficient (fit scale), written to the fixdepth cellmeta for the depth
# correction of the observed values in the MATLAB allometry. NA without a depth term (mouse).
depth_coef <- NA_real_
if (has_soma_depth) {
  depth_coef <- tryCatch({
    co <- if (engine == "glmmTMB") glmmTMB::fixef(model)$cond else stats::coef(model)
    if ("soma_depth_scaled" %in% names(co)) unname(co[["soma_depth_scaled"]]) else NA_real_
  }, error = function(e) NA_real_)
}

# Median soma depth (scaled), used only by the gamlss mean curve.
depth_med <- median(dat$soma_depth_scaled, na.rm = TRUE)

# Observed ages (scaled). Fed to the EMM when age_scaled is not a model-frame column
# (constant-dispersion models, e.g. mouse); see boot_helpers.R::age_emm_term().
age_obs <- sort(unique(dat$age_scaled))

# ---- back-transform shift -----------------------------------------------------
# Additive back-transform shift: original = exp(fitted) + shift (sag ratio: 0.9, otherwise 0),
# stored in meta$shift and applied by process_boot_res.R.
boot_shift <- bundle$shift

# ---- age grid ---------------------------------------------------------------
# The R/age_grids.R grid the bundle names in age_grid_spec (human, mouse or human_infant).
ag_env <- new.env()
sys.source(file.path(script_dir, "..", "..", "R", "age_grids.R"), envir = ag_env)
age_grid <- as.numeric(ag_env$resolve_age_grid(bundle$age_grid_spec))

message(sprintf("[run_boot] feature=%s variant=%s engine=%s N=%d cores=%d grid_n=%d range=%.3f-%.3f",
                feature, variant, bundle$engine, N, n_cores,
                length(age_grid), min(age_grid), max(age_grid)))

# ---- variant setup: bootstrap data, refit template, simulated draws ---------
# A fixed seed makes the run reproducible, whatever the number of cores.
if (!is.na(seed)) set.seed(seed)

dat_boot         <- dat
fixed_depth_meta <- NA_real_

if (is_fixdepth && has_soma_depth) {
  # Depth-controlled variants: simulate at the fixed soma depth (human 750 um, mouse 200 um) and
  # refit without the depth terms.
  fix_depth        <- FIX_DEPTH_SCALED[[bundle$species]]
  fixed_depth_meta <- fix_depth
  if (engine == "gamlss") {
    mu_fd      <- gamlss_fixdepth_mu(model, dat_boot, fix_depth)                # mu at the fixed depth
    template   <- gamlss_drop_depth(model, dat_boot)                            # depth-free refit target
    draw_batch <- function(k) draw_gamlss_fixdepth(model, dat_boot, fix_depth, k, mu_fd = mu_fd)
  } else {
    dat_boot$soma_depth_scaled <- fix_depth
    # simulate() draws at the rows the model was fitted on (it takes no new data), so each
    # draw is moved to the fixed depth on the fit scale (fixed_depth_shift, boot_helpers.R).
    shift      <- fixed_depth_shift(model, dat, dat_boot)
    draw_batch <- function(k) as.matrix(simulate(model, nsim = k)) + shift
    no_depth   <- drop_depth_terms(model)
    template   <- tryCatch(                                # retry with the model's family object
      update(model, no_depth, data = dat_boot),            # if the call names it by
      error = function(e) update(model, no_depth,          # a variable not in scope
                                 data = dat_boot, family = family(model)))
  }
} else {
  # No depth to fix (mouse fixdepth, the display variants): draw from the model as-is.
  template   <- model
  draw_batch <- if (engine == "gamlss") function(k) draw_gamlss(model, k)
                else                    function(k) as.matrix(simulate(model, nsim = k))
}

# ---- parallel cluster -------------------------------------------------------
cl <- makeCluster(n_cores)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, c("script_dir", "engine"), envir = environment())
clusterEvalQ(cl, {
  suppressPackageStartupMessages(
    if (engine == "gamlss") { library(gamlss); library(splines); library(nlme) }
    else                    { library(splines); library(glmmTMB); library(sjPlot) }
  )
  source(file.path(script_dir, "boot_helpers.R"))
  TRUE
})
clusterExport(cl, c("template", "dat_boot", "rn", "age_grid",
                    "variant", "spec", "depth_med", "age_obs", "has_soma_depth", "is_fixdepth",
                    "is_ap", "apnr_level"),
              envir = environment())
registerDoParallel(cl)

# ---- bootstrap --------------------------------------------------------------
# Replicate datasets are drawn in batches from one random stream until N refits have converged;
# the first N converged are kept (process_boot_res.R). Draw k does not depend on how many are
# drawn or on the batch sizes, so the kept replicates are fixed by the seed alone; the batch
# sizes only set the work done.
t0 <- Sys.time()
pkgs <- if (engine == "gamlss") c("gamlss", "splines", "nlme") else c("glmmTMB", "splines", "sjPlot")
results <- list(); n_drawn <- 0L
k <- as.integer(ceiling(N * FIRST_BATCH_FACTOR))
repeat {
  sim_mat <- draw_batch(k)
  off     <- n_drawn
  clusterExport(cl, c("sim_mat", "off"), envir = environment())
  batch <- foreach(i = seq_len(k),
                   .packages = pkgs,
                   .errorhandling = "pass") %dopar% {
  dat_sim       <- dat_boot
  dat_sim[[rn]] <- sim_mat[, i]
  rf <- if (engine == "gamlss") refit_gamlss(template, dat_sim) else refit_glmmtmb(template, dat_sim)
  if (is.null(rf$fit))
    return(list(iteration = off + i, success = FALSE, converged = FALSE, warnings = rf$warnings))
  tryCatch({
    res <- list(iteration = off + i, success = TRUE,
                converged = rf$converged,    # keep-flag (pdHess / gamlss$converged); filter later
                warnings  = rf$warnings)
    if (is_fixdepth) {                                    # depth-controlled curve + sim (DTW/allometry)
      if (is_ap) {                                        # ap1_fixdepth: the 1st-AP curve + 1st-AP cells
        res$full_model_mean <- get_partial_pred(rf$fit, "APnr", apnr_level, age_grid, age_obs)
        ap_idx  <- which(as.character(dat_boot$APnr) == apnr_level)
        res$sim <- dat_sim[[rn]][ap_idx]                  # only this AP level's cells, for the _sim matrix
      } else {
        res$full_model_mean <- if (engine == "gamlss")    # gamlss refit dropped depth -> no depth term
                                 get_gamlss_mean(rf$fit, dat_sim, age_grid, NA_real_)
                               else
                                 get_pred_mean(rf$fit, age_grid, age_obs)
        res$sim <- dat_sim[[rn]]                          # cells, for the _sim matrix
      }
    } else if (variant == "core") {                       # full-model display: mean + variance (+ layers)
      res$full_model_mean     <- get_pred_mean(rf$fit, age_grid, age_obs)
      res$full_model_variance <- get_dispersion(rf$fit, age_grid)
      if (has_soma_depth) {                               # cortical layers need a depth term
        res$L2_mean  <- get_layer_pred(rf$fit, LAYER_DEPTHS[["L2"]],  age_grid, age_obs)
        res$L3A_mean <- get_layer_pred(rf$fit, LAYER_DEPTHS[["L3A"]], age_grid, age_obs)
        res$L3B_mean <- get_layer_pred(rf$fit, LAYER_DEPTHS[["L3B"]], age_grid, age_obs)
        res$L3C_mean <- get_layer_pred(rf$fit, LAYER_DEPTHS[["L3C"]], age_grid, age_obs)
      }
    } else if (is_ap) {                                   # ap1/ap10 display: mean + variance at the AP level (no layers)
      res$full_model_mean     <- get_partial_pred(rf$fit, "APnr", apnr_level, age_grid, age_obs)
      res$full_model_variance <- get_dispersion(rf$fit, age_grid, apnr_level)
    } else {                                              # partial / mean variants (sex/infant)
      for (nm in names(spec)) {
        res[[nm]] <- if (engine == "gamlss")
                       get_gamlss_mean(rf$fit, dat_sim, age_grid, depth_med)
                     else
                       get_partial_pred(rf$fit, spec[[nm]][1], spec[[nm]][2], age_grid, age_obs)
      }
    }
    res
  }, error = function(e) list(iteration = off + i, success = FALSE, converged = rf$converged,
                              warnings = paste0("extract: ", conditionMessage(e))))
  }
  results <- c(results, batch); n_drawn <- n_drawn + k
  n_kept  <- sum(vapply(results, function(x) isTRUE(x$success) && isTRUE(x$converged), logical(1)))
  message(sprintf("[run_boot] batch of %d: %d drawn, %d converged (target %d)", k, n_drawn, n_kept, N))
  if (n_kept >= N || n_drawn >= MAX_DRAW_FACTOR * N) break
  rate <- max(n_kept / n_drawn, 0.05)                    # next batch: enough for the remainder
  k <- min(as.integer(ceiling((N - n_kept) / rate * 1.1)) + 10L, as.integer(MAX_DRAW_FACTOR * N) - n_drawn)
}
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
n_succ <- sum(vapply(results, function(x) isTRUE(x$success),   logical(1)))
n_conv <- sum(vapply(results, function(x) isTRUE(x$success) && isTRUE(x$converged), logical(1)))
message(sprintf("[run_boot] drew %d: %d fits, %d converged (target %d) in %.1fs",
                n_drawn, n_succ, n_conv, N, elapsed))
if (n_conv < N)
  message(sprintf("[run_boot] WARNING: only %d converged after %d draws (< target %d).",
                  n_conv, n_drawn, N))

# Cells for the cellmeta: the cells of the AP level for AP variants, otherwise all cells.
cell_idx <- if (is_ap) which(as.character(dat$APnr) == apnr_level) else seq_len(nrow(dat))

# ---- save --------------------------------------------------------------------
boot_results <- list(
  commentstr      = paste0(variant, " model run (", bundle$engine, ")"),
  bootmodel       = template,
  fit_res         = results,
  completion_time = Sys.time(),
  meta = list(                          # self-contained metadata for processing
    feature          = feature,
    species          = bundle$species,
    variant          = variant,
    engine           = bundle$engine,
    curve_fields     = if (!is.null(spec)) names(spec) else NULL,  # partial/mean output curves
    age_grid         = age_grid,        # native 100-pt bootstrap grid (scaled)
    age_sf           = bundle$age_sf,
    back_transform   = bundle$back_transform,
    shift            = boot_shift,
    fixed_depth      = fixed_depth_meta,
    n_target         = N,
    n_draw           = n_drawn,
    n_converged      = n_conv,
    seed             = seed,
    cells            = data.frame(SubjectSerial = dat$SubjectSerial[cell_idx],   # for fixdepth
                                  CellSerial    = if ("CellSerial" %in% names(dat)) dat$CellSerial[cell_idx] else NA_character_,  # cell id (none in gamlss bundles)
                                  age_scaled    = dat$age_scaled[cell_idx],
                                  obs           = dat[[rn]][cell_idx],           # observed response (fit scale)
                                  soma_depth    = dat$soma_depth_scaled[cell_idx],  # for the depth correction
                                  depth_coef    = depth_coef,          # model depth coef (constant)
                                  stringsAsFactors = FALSE)
  )
)

# Short name used in the file name (default: the feature name).
short <- unname(c(input_resistance = "ri")[feature])
if (is.na(short)) short <- feature
ts      <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_dir <- normalizePath(file.path(script_dir, "..", "boot_res"), mustWork = FALSE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
# File name boot_<short>[_<species>][_<variant>]_<ts>.RData; the species is omitted for
# human and the variant for core.
sp_tok  <- if (identical(bundle$species, "human")) NULL else bundle$species
var_tok <- if (identical(variant, "core")) NULL else variant
fn      <- paste0(paste(c("boot", short, sp_tok, var_tok, ts), collapse = "_"), ".RData")
save_file <- file.path(out_dir, fn)
save(boot_results, file = save_file)
message("[run_boot] wrote: ", save_file)
