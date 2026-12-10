# Within- and between-subject variance and ICC by age category (human), from the fixed-depth
# bootstrap datasets in hpc_boot/processed_boot_res/ (sim, cellmeta, repmeta, backtransform),
# on the original scale, with Bonferroni pairwise contrasts between categories.
# Output: tables in output/<species>_agecat_variance/.
#   Rscript hpc_boot/rcode/variance_by_agecat.R [feature [species proc_dir out_dir]]

# ---- paths ------------------------------------------------------------------
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
SCRIPT_DIR <- get_script_dir()
REPO_ROOT  <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), mustWork = FALSE)

# Human developmental age categories (the cellmeta `age_cat` levels written by
# process_boot_res.R: right-open bins at 2 / 12 / 20 years).
AGE_LEVELS <- c("Infant", "Childhood", "Adolescence", "Adulthood")

# The human feature set for the no-argument (batch) run.
HUMAN_FEATURES <- c("input_resistance", "tau", "sag_ratio", "rheobase",
                    "basevm", "chronaxie")

ALPHA          <- 0.05   # CI level (95%)
N_COMPARISONS  <- 6      # Bonferroni family size (the 4-category pairwise set)

PAIR_IDX <- list(c(2, 1), c(3, 1), c(4, 1), c(3, 2), c(4, 2), c(4, 3))
PAIR_NAMES <- c("Child-Inf", "Adol-Inf", "Adult-Inf",
                "Adol-Child", "Adult-Child", "Adult-Adol")

MEASURES <- c("between_var_unbiased", "within_var", "icc_unbiased")

# ---- back-transform (fit scale -> original units) ---------------------------
# From the sidecar written by process_boot_res.R.
read_backtransform <- function(feature, proc_dir) {
  s <- utils::read.csv(file.path(proc_dir, paste0(feature, "_backtransform.csv")),
                       stringsAsFactors = FALSE)
  list(transform = as.character(s$transform[1]), shift = as.numeric(s$shift[1]))
}

bt_apply <- function(x, bt) {
  if (identical(bt$transform, "exp")) exp(x) + bt$shift else x + bt$shift   # identity: + shift (0)
}

# ---- variance components, vectorised across all replicates for one category --
# Mcat: reps x m matrix (this category's cells); subj: subject per cell.
# Returns one row per replicate (NA rows if the category has < 2 subjects or N <= k):
#   within_var            MS_within, the pooled within-subject SS / (N - k)
#   between_var_unbiased  (MS_between - MS_within) / n0 (one-way random effects), floored at 0
#   icc_unbiased          between_var_unbiased / (between_var_unbiased + within_var)
# Group sums come from a cell-by-subject indicator matrix.
cat_components_vec <- function(Mcat, subj) {
  reps <- nrow(Mcat); m <- ncol(Mcat)
  subj <- factor(subj)
  k <- nlevels(subj); N <- m
  na_df <- data.frame(between_var_unbiased = rep(NA_real_, reps),
                      within_var = NA_real_, icc_unbiased = NA_real_)
  if (k < 2L || N <= k) return(na_df)

  ng <- as.numeric(table(subj))                     # cells per subject (length k)
  A  <- model.matrix(~ subj - 1)                    # m x k, 0/1 membership
  G  <- Mcat %*% A                                  # reps x k : per-subject sums
  smean <- sweep(G, 2, ng, "/")                     # reps x k : per-subject means

  # within: pooled SS / (N - k)  ==  sum(x^2) - sum_g (groupsum^2 / n_g), then /(N-k)
  total_sq  <- rowSums(Mcat^2)
  within_ss <- total_sq - rowSums(sweep(G^2, 2, ng, "/"))
  MS_within <- within_ss / (N - k)

  # between (unbiased) = (MS_between - MS_within) / n0, one-way random-effects MoM
  grand      <- rowSums(Mcat) / N
  between_ss <- rowSums(sweep((smean - grand)^2, 2, ng, "*"))   # sum_g n_g (mean_g - grand)^2
  MS_between <- between_ss / (k - 1)
  n0         <- (N - sum(ng^2) / N) / (k - 1)
  between_unb <- pmax((MS_between - MS_within) / n0, 0)         # floor at 0 (variance >= 0)

  data.frame(
    between_var_unbiased = between_unb,
    within_var           = MS_within,
    icc_unbiased         = ifelse(between_unb + MS_within > 0,
                                  between_unb / (between_unb + MS_within), NA_real_)
  )
}

# ---- pairwise age-category contrasts for one measure ------------------------
# wide: reps x 4 matrix (columns = age categories, in AGE_LEVELS order). Returns a
# 6-row data.frame: comparison, ci_lower, ci_upper (Bonferroni percentile interval),
# median_diff, significant (0 outside the interval).
pairwise_contrasts <- function(wide, alpha = ALPHA, n_comp = N_COMPARISONS) {
  a_adj <- alpha / n_comp                                   # Bonferroni
  diffs <- sapply(PAIR_IDX, function(p) wide[, p[1]] - wide[, p[2]])   # reps x 6
  ci <- apply(diffs, 2, quantile, probs = c(a_adj / 2, 1 - a_adj / 2), na.rm = TRUE)
  data.frame(
    comparison  = PAIR_NAMES,
    ci_lower    = ci[1, ],
    ci_upper    = ci[2, ],
    median_diff = apply(diffs, 2, median, na.rm = TRUE),
    significant = (ci[1, ] > 0) | (ci[2, ] < 0),            # 0 outside the CI
    row.names = NULL, stringsAsFactors = FALSE
  )
}

# ---- summary + pairwise results from a per-category component list -----------
# comp_by_cat: named-by-AgeCat list of reps-row component data.frames.
build_summary <- function(comp_by_cat) {
  qf <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
  do.call(rbind, lapply(MEASURES, function(mz)               # measure-outer, age-inner
    do.call(rbind, lapply(AGE_LEVELS, function(L) {
      v <- comp_by_cat[[L]][[mz]]
      data.frame(AgeCat = L, measure = mz, mean = mean(v, na.rm = TRUE),
                 lower = qf(v, ALPHA / 2), upper = qf(v, 1 - ALPHA / 2),
                 stringsAsFactors = FALSE)
    }))))
}
build_pairwise <- function(comp_by_cat) {
  out <- do.call(rbind, lapply(MEASURES, function(mz) {
    wide <- sapply(AGE_LEVELS, function(L) comp_by_cat[[L]][[mz]])     # reps x 4
    cbind(measure = mz, pairwise_contrasts(wide))
  }))
  rownames(out) <- NULL
  out
}

# ---- table writer ---------------------------------------------------------
# Subfolders of out_dir by table type.
AGECAT_SUBDIRS <- c(summary = "agecat_variance", pairwise = "pairwise")

write_bundle <- function(summary_long, pairwise_long, out_dir, feature) {
  base  <- file.path(out_dir, AGECAT_SUBDIRS[["summary"]],  paste0("variance_summary_", feature))
  pbase <- file.path(out_dir, AGECAT_SUBDIRS[["pairwise"]], paste0("pairwise_differences_", feature))
  utils::write.csv(summary_long, paste0(base, ".csv"), row.names = FALSE)
  utils::write.csv(pairwise_long, paste0(pbase, ".csv"), row.names = FALSE)
}

# ---- one feature ------------------------------------------------------------
run_agecat_variance <- function(feature, species = "human",
                                proc_dir   = file.path(REPO_ROOT, "hpc_boot", "processed_boot_res"),
                                out_dir    = file.path(REPO_ROOT, "output", paste0(species, "_agecat_variance"))) {
  stub <- paste(species, feature, "fixdepth", sep = "_")
  sim_path  <- file.path(proc_dir, paste0(stub, "_sim.csv"))
  cell_path <- file.path(proc_dir, paste0(stub, "_cellmeta.csv"))
  rep_path  <- file.path(proc_dir, paste0(stub, "_repmeta.csv"))

  if (!file.exists(sim_path) || !file.exists(cell_path)) {
    message(sprintf("[agecat] skip %s/%s -- missing fixdepth sim/cellmeta (run the bootstrap first)",
                    species, feature))
    return(invisible(NULL))
  }
  for (sd in AGECAT_SUBDIRS) dir.create(file.path(out_dir, sd), showWarnings = FALSE, recursive = TRUE)

  sim_fit <- as.matrix(utils::read.csv(sim_path, check.names = FALSE))   # reps x cells (fit scale)
  cells   <- utils::read.csv(cell_path, stringsAsFactors = FALSE)        # cells rows
  if (ncol(sim_fit) != nrow(cells))
    stop(sprintf("%s: sim has %d cells but cellmeta has %d rows", feature, ncol(sim_fit), nrow(cells)))

  # drop the over-fit "ringing" replicates repmeta flags (all its replicates converged)
  rm_  <- utils::read.csv(rep_path, stringsAsFactors = FALSE)
  keep <- !rm_$ringing
  if (any(!keep))
    message(sprintf("[agecat] %s: dropped %d/%d ringing replicates", feature, sum(!keep), length(keep)))
  sim_fit <- sim_fit[keep, , drop = FALSE]
  n_sims  <- nrow(sim_fit)

  bt <- read_backtransform(feature, proc_dir)
  sim_orig <- bt_apply(sim_fit, bt)                                      # original (back-transformed) scale

  age_cat <- factor(cells$age_cat, levels = AGE_LEVELS)
  subj    <- cells$SubjectSerial

  # per-category components on the original scale
  comp_orig <- list()
  for (L in AGE_LEVELS) {
    idx <- which(age_cat == L)
    if (length(idx) < 2L) {
      message(sprintf("[agecat] %s: category '%s' has < 2 cells -- NA", feature, L))
      comp_orig[[L]] <- cat_components_vec(matrix(NA_real_, n_sims, 1), factor("x"))
      next
    }
    comp_orig[[L]] <- cat_components_vec(sim_orig[, idx, drop = FALSE], subj[idx])
  }

  sum_orig <- build_summary(comp_orig); pw_orig <- build_pairwise(comp_orig)

  # ---- write tables -------------------------------------------------------
  write_bundle(sum_orig, pw_orig, out_dir, feature)

  message(sprintf("[agecat] %s/%s done: %d replicates, transform=%s -> %s",
                  species, feature, n_sims, bt$transform, out_dir))
  invisible(TRUE)
}

# ---- driver -----------------------------------------------------------------
cli <- commandArgs(trailingOnly = TRUE)
if (length(cli) >= 1L) {
  feature <- cli[1]
  species <- if (length(cli) >= 2L) cli[2] else "human"
  args <- list(feature = feature, species = species)
  if (length(cli) >= 3L) args$proc_dir <- cli[3]
  if (length(cli) >= 4L) args$out_dir  <- cli[4]
  do.call(run_agecat_variance, args)
} else {
  message("[agecat] batch over human features: ", paste(HUMAN_FEATURES, collapse = ", "))
  for (f in HUMAN_FEATURES) run_agecat_variance(f, species = "human")
  message("[agecat] batch complete.")
}
