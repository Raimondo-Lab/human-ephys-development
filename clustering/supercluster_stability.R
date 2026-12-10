# Bootstrap stability of the two superclusters on the recorded cells: each draw resamples cells, refits the GMM and
# clustCombi merge of human_cluster_master.qmd and scores its bursting set against the reference partition by Jaccard.
# Inputs: the clustering data (R/functions.R) and clustering/results/human_cluster_data.csv.
# Outputs (clustering/results/): supercluster_* CSV and RDS files and supercluster_stability_report.md.
#   Rscript clustering/supercluster_stability.R   (from the repository root; settings below)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(mclust)
  library(parallel)
  library(here)
})

source(here::here("R", "functions.R"))

options(scipen = 999)

# ---- settings (environment variables) ---------------------------------------
env_or <- function(name, default) {
  v <- Sys.getenv(name, unset = NA_character_)
  if (is.na(v) || !nzchar(v)) default else v
}
B_DRAWS    <- as.integer(env_or("B", "1000"))   # bootstrap draws
CORES      <- as.integer(env_or("CORES", "1"))   # forked workers (not on Windows)
SEED0      <- as.integer(env_or("SEED0", "1000"))   # draw b uses set.seed(SEED0 + b)
REF_STRICT <- tolower(env_or("REF_STRICT", "true")) %in% c("true", "1", "yes")   # stop unless the reference refit reproduces human_cluster_data.csv
MATRIX_ONLY <- tolower(env_or("MATRIX_ONLY", "false")) %in% c("true", "1", "yes")   # only write the co-clustering matrix CSVs from supercluster_coclustering.rds
# outputs go to OUT_DIR; the reference CSV is read from clustering/results/
CANON_DIR  <- here::here("clustering", "results")
OUT_DIR    <- env_or("OUT_DIR", CANON_DIR)
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# Resampling: each draw is an n-of-n bootstrap of the cells, re-scaled and re-PCA'd; SCHEME labels it in
# the output tables.
SCHEME <- "boot_repca"

# ---- model settings of human_cluster_master.qmd -------------------------------
COMPONENT_GRID <- 1:5
MODEL_NAMES    <- "VVI"
N_PCS          <- 3        # PCs of the clustering space

# BIC-curve elbow: the G farthest below the chord between the first and last grid points, as in the notebook.
bic_elbow <- function(gg, bic) {
  ok  <- is.finite(bic)
  gg  <- gg[ok]; bic <- bic[ok]
  if (length(gg) < 2) return(gg[1])
  nb    <- (-bic) / min(-bic)                 # 1.0 at best, higher = worse
  chord <- nb[1] + (nb[length(nb)] - nb[1]) * (gg - gg[1]) / (gg[length(gg)] - gg[1])
  gg[which.max(chord - nb)]
}

# BIC from a separate fit per G (default control), then the fit at the elbow G with itmax = 100, as in the
# notebook. mclust's hierarchical initialisation is deterministic, so no random numbers are drawn.
fit_gmm_elbow <- function(X) {
  bics <- vapply(COMPONENT_GRID, function(k) {
    fit <- tryCatch(Mclust(X, G = k, modelNames = MODEL_NAMES, verbose = FALSE),
                    error = function(e) NULL)
    if (is.null(fit)) NA_real_ else fit$bic
  }, numeric(1))
  G <- bic_elbow(COMPONENT_GRID, bics)
  fit <- Mclust(X, G = G, control = emControl(itmax = 100),
                modelNames = MODEL_NAMES, verbose = FALSE)
  list(fit = fit, G = G, bics = bics)
}

# Relabels GMM components by a component map (raw label -> new label), reindexing z, proportions, means and
# covariances with the inverse map so the object stays consistent for predict().
reorder_components <- function(gmm_result, component_map) {
  inv <- order(component_map)
  gmm_result$classification <- component_map[gmm_result$classification]
  gmm_result$z              <- gmm_result$z[, inv, drop = FALSE]
  p <- gmm_result$parameters
  if (!is.null(p$pro))  p$pro  <- p$pro[inv]
  if (!is.null(p$mean)) p$mean <- p$mean[, inv, drop = FALSE]
  v <- p$variance
  if (!is.null(v$sigma))     v$sigma     <- v$sigma[, , inv, drop = FALSE]
  if (!is.null(v$cholsigma)) v$cholsigma <- v$cholsigma[, , inv, drop = FALSE]
  if (!is.null(v$scale)   && length(v$scale)   == length(inv)) v$scale   <- v$scale[inv]
  if (!is.null(v$sigmasq) && length(v$sigmasq) == length(inv)) v$sigmasq <- v$sigmasq[inv]
  if (!is.null(v$shape)   && is.matrix(v$shape))               v$shape   <- v$shape[, inv, drop = FALSE]
  p$variance <- v
  gmm_result$parameters <- p
  gmm_result
}

# GMM (age-ordered components) -> clustCombi -> age-ordered merged clusters. Returns the fit, per-row
# cluster labels (1 = youngest ... K = oldest = bursting) and K. `age` is per fitted row.
merge_and_order <- function(fit, age) {
  med_age_comp <- tapply(age, fit$classification, median)
  comp_map     <- as.integer(rank(med_age_comp, ties.method = "first"))
  fit          <- reorder_components(fit, comp_map)

  if (fit$G < 2) {
    return(list(fit = fit, K = 1L, cl = rep(1L, length(fit$classification))))
  }
  cc   <- clustCombi(object = fit)
  K    <- clustCombiOptim(cc)$numClusters.combi
  cl_K <- cc$classification[[K]]

  # indexed by name: clustCombi labels need not be contiguous (e.g. 1, 2, 4)
  cl_age     <- tapply(age, cl_K, median, na.rm = TRUE)
  cl_relabel <- rank(cl_age, ties.method = "first")
  cl         <- as.integer(cl_relabel[as.character(cl_K)])
  list(fit = fit, K = as.integer(K), cl = cl)
}

jaccard <- function(a, b) {   # a, b: logical membership over the same universe
  u <- sum(a | b)
  if (u == 0) NA_real_ else sum(a & b) / u
}

# ---- reference fit: the notebook's pipeline on all cells ---------------------
fit_reference <- function() {
  dat    <- load_human_clustering()
  config <- load_clustering_config()
  prep   <- prep_clustering_matrix(dat, config, set_col = "FeatureSet")

  data_scaled   <- prep$data_scaled
  data_filtered <- dat[prep$complete_rows, ]

  # Raw (post-log, pre-scale) feature matrix for the re-PCA schemes: undo the
  # full-sample z-scaling so each draw can re-standardise itself.
  raw <- sweep(sweep(data_scaled, 2, attr(data_scaled, "scaled:scale"), "*"),
               2, attr(data_scaled, "scaled:center"), "+")

  pca     <- prcomp(data_scaled)
  scores3 <- pca$x[, 1:N_PCS, drop = FALSE]

  gm  <- fit_gmm_elbow(scores3)
  mo  <- merge_and_order(gm$fit, data_filtered$Age)

  agecat       <- as.character(data_filtered$AgeCat)

  list(cellserial  = as.character(data_filtered$CellSerial),
       age         = data_filtered$Age,
       agecat      = agecat,
       n           = nrow(scores3),
       n_pcs       = N_PCS,
       raw         = raw,
       scaled      = data_scaled,
       scores3     = scores3,
       G           = gm$G,
       K           = mo$K,
       component   = mo$fit$classification,
       cluster     = mo$cl,
       burst_lab   = max(mo$cl),
       is_burst    = mo$cl == max(mo$cl))
}

# Checks that the reference refit reproduces GMM_Component, GMM_Cluster and dev_group of
# human_cluster_data.csv; stops (strict) or warns otherwise.
check_reference <- function(ref, strict = TRUE) {
  csv_path <- file.path(CANON_DIR, "human_cluster_data.csv")
  if (!file.exists(csv_path)) {
    msg <- paste0("canonical ", csv_path, " not found; cannot verify the reference partition.")
    if (strict) stop(msg) else { warning(msg); return(invisible(FALSE)) }
  }
  can <- read_csv(csv_path, show_col_types = FALSE,
                  col_select = c("CellSerial", "GMM_Component", "GMM_Cluster", "dev_group"))
  m <- match(ref$cellserial, as.character(can$CellSerial))
  problems <- c(
    if (anyNA(m)) sprintf("%d cells missing from the canonical CSV", sum(is.na(m))),
    if (!anyNA(m) && any(ref$component != can$GMM_Component[m]))
      sprintf("%d/%d GMM_Component mismatches", sum(ref$component != can$GMM_Component[m]), ref$n),
    if (!anyNA(m) && any(ref$cluster != can$GMM_Cluster[m]))
      sprintf("%d/%d GMM_Cluster mismatches", sum(ref$cluster != can$GMM_Cluster[m]), ref$n)
  )
  if (length(problems)) {
    msg <- paste0("reference refit does NOT reproduce the canonical partition (",
                  paste(problems, collapse = "; "),
                  "). Environment/package versions likely differ from the canonical render.")
    if (strict) stop(msg) else warning(msg)
    return(invisible(FALSE))
  }
  cat(sprintf("Reference OK: refit reproduces the canonical partition exactly (G=%d, K=%d, bursting n=%d/%d).\n",
              ref$G, ref$K, sum(ref$is_burst), ref$n))
  invisible(TRUE)
}

# ---- one draw ----------------------------------------------------------------
# Resamples the cells (n of n, with replacement), re-scales and re-PCAs them, refits the GMM and clustCombi
# merge, and scores each reference supercluster against its best-matching cluster of the draw by Jaccard
# over the unique cells in the draw (Hennig 2007): jac_burst_max for the bursting supercluster,
# jac_cont_max for the continuum.
run_draw <- function(b, ref) {
  out <- list(scheme = SCHEME, draw = b, seed = SEED0 + b,
              n_unique = NA_integer_, G = NA_integer_, K = NA_integer_,
              jac_burst_max = NA_real_, jac_cont_max = NA_real_, err = NA_character_,
              ucell = integer(0), ulab = integer(0))
  tryCatch({
    np <- if (is.null(ref$n_pcs)) N_PCS else ref$n_pcs
    set.seed(SEED0 + b)
    idx <- sample(ref$n, ref$n, replace = TRUE)

    Z   <- scale(ref$raw[idx, , drop = FALSE])
    pca <- prcomp(Z)
    X   <- pca$x[, 1:np, drop = FALSE]

    gm <- fit_gmm_elbow(X)
    mo <- merge_and_order(gm$fit, ref$age[idx])
    out$G <- gm$G; out$K <- mo$K

    # unique cells present in the draw (duplicates carry identical labels)
    first <- !duplicated(idx)
    ucell <- idx[first]
    ulab  <- mo$cl[first]
    out$n_unique <- length(ucell)
    out$ucell <- ucell; out$ulab <- ulab

    in_draw <- logical(ref$n); in_draw[ucell] <- TRUE
    # best-matching draw cluster per reference set
    jac_by_cl <- function(target) vapply(sort(unique(ulab)), function(cval) {
      s <- logical(ref$n); s[ucell[ulab == cval]] <- TRUE
      jaccard(s, target)
    }, numeric(1))
    out$jac_burst_max <- max(jac_by_cl(ref$is_burst & in_draw))
    out$jac_cont_max  <- max(jac_by_cl(!ref$is_burst & in_draw))
    out
  }, error = function(e) { out$err <- conditionMessage(e); out })
}

# ---- the bootstrap -----------------------------------------------------------
run_draws <- function(ref, B, cores) {
  cat(sprintf("\n=== %s: B=%d draws (seed0=%d, per-draw seed = seed0 + draw) ===\n",
              SCHEME, B, SEED0))
  t0 <- Sys.time()
  blocks <- split(seq_len(B), ceiling(seq_len(B) / 100))
  res <- list()
  for (bl in blocks) {
    res_bl <- if (cores > 1 && .Platform$OS.type != "windows")
      mclapply(bl, run_draw, ref = ref, mc.cores = cores)
    else lapply(bl, run_draw, ref = ref)
    res <- c(res, res_bl)
    ok  <- sum(vapply(res, function(r) is.na(r$err), logical(1)))
    cat(sprintf("  %d/%d draws (%d ok)  [%.1f min]\n", length(res), B, ok,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  res
}

# ---- accumulate: per-draw table, co-membership -------------------------------
draws_to_df <- function(res) {
  do.call(rbind, lapply(res, function(r)
    data.frame(scheme = r$scheme, draw = r$draw, seed = r$seed,
               n_unique = r$n_unique, G = r$G, K = r$K,
               jac_burst_max = r$jac_burst_max, jac_cont_max = r$jac_cont_max,
               err = r$err, stringsAsFactors = FALSE)))
}

comembership <- function(res, n, cellserial) {
  C <- matrix(0L, n, n); Np <- matrix(0L, n, n)
  for (r in res) {
    if (!is.na(r$err) || !length(r$ucell)) next
    burst <- r$ulab == max(r$ulab)
    same  <- outer(burst, burst, "==")          # 2 superclusters: same iff both/neither bursting
    C[r$ucell, r$ucell]  <- C[r$ucell, r$ucell] + same
    Np[r$ucell, r$ucell] <- Np[r$ucell, r$ucell] + 1L
  }
  freq <- ifelse(Np > 0, C / Np, NA_real_)
  dimnames(freq) <- dimnames(Np) <- list(cellserial, cellserial)
  list(freq = freq, npair = Np)
}

# The supercluster co-membership matrix as CSV, rows and columns ordered by supercluster (continuum, then
# bursting) and by pseudotime from human_cluster_data.csv; supercluster_coclustering_order.csv records the
# order.
write_supercluster_matrix <- function(cocl, cellserial, is_burst, out_dir, scheme = SCHEME) {
  freq <- cocl[[scheme]]$freq
  cellserial <- as.character(cellserial)
  stopifnot(!is.null(freq), identical(rownames(freq), cellserial),
            length(is_burst) == length(cellserial))
  pt <- rep(NA_real_, length(cellserial))
  can_pt <- file.path(CANON_DIR, "human_cluster_data.csv")
  if (file.exists(can_pt)) {
    can <- read_csv(can_pt, show_col_types = FALSE, col_select = c("CellSerial", "Pseudotime"))
    pt  <- can$Pseudotime[match(cellserial, as.character(can$CellSerial))]
  } else {
    warning("no canonical CSV: supercluster_coclustering_matrix.csv keeps source order within a supercluster.")
  }
  ord <- order(is_burst, pt, na.last = TRUE)
  write.table(round(freq[ord, ord], 3),
              file.path(out_dir, "supercluster_coclustering_matrix.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)
  write.csv(data.frame(CellSerial   = cellserial[ord],
                       Supercluster = ifelse(is_burst[ord], "e-state 4", "e-states 1-3"),
                       Pseudotime   = unname(pt[ord])),
            file.path(out_dir, "supercluster_coclustering_order.csv"), row.names = FALSE)
}

# ---- summarise ---------------------------------------------------------------
dist_str <- function(x) {
  tb <- table(x)
  paste(sprintf("%s:%d", names(tb), as.integer(tb)), collapse = "|")
}
summarise_draws <- function(df) {
  ok <- df[is.na(df$err), ]
  data.frame(scheme = df$scheme[1], B = nrow(df), n_done = nrow(ok), n_err = nrow(df) - nrow(ok),
             pct_K2               = 100 * mean(ok$K == 2),
             jac_burst_max_median = median(ok$jac_burst_max, na.rm = TRUE),
             jac_cont_max_median  = median(ok$jac_cont_max, na.rm = TRUE),
             stringsAsFactors = FALSE)
}

# ---- report ------------------------------------------------------------------
write_report <- function(ref, summary_df, out_dir) {
  fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
  s <- summary_df[1, ]
  L <- c(
    "# Supercluster bootstrap stability", "",
    "Generated by `clustering/supercluster_stability.R`.", "",
    "Each draw resamples the cells with replacement (n of n), re-scales the features and reruns the",
    "PCA, the GMM (VVI, G = BIC-curve elbow on 1:5), the clustCombi merge (K = entropy elbow) and the",
    "age ordering of the merged clusters. Each reference supercluster is scored against its",
    "best-matching cluster of the draw by Jaccard over the unique cells in the draw (Hennig 2007).", "",
    sprintf("- reference: G = %d components, K = %d superclusters, bursting n = %d / %d (%.1f%%)",
            ref$G, ref$K, sum(ref$is_burst), ref$n, 100 * mean(ref$is_burst)),
    sprintf("- draws: B = %d, per-draw seed = %d + draw; %d ok, %d failed",
            s$B, SEED0, s$n_done, s$n_err),
    sprintf("- two superclusters (K = 2) in %.1f%% of draws", s$pct_K2),
    sprintf("- median Jaccard: continuum %s, bursting %s",
            fmt(s$jac_cont_max_median), fmt(s$jac_burst_max_median)), "",
    "## Files", "",
    "- `supercluster_stability_per_draw.csv`  one row per draw",
    "- `supercluster_stability_summary.csv`   the summary",
    "- `supercluster_coclustering.rds`        supercluster co-membership frequency matrix",
    "- `supercluster_coclustering_matrix.csv` the same matrix, ordered by supercluster and pseudotime",
    "- `supercluster_coclustering_order.csv`  the cell order of that matrix", "")
  writeLines(L, file.path(out_dir, "supercluster_stability_report.md"))
  cat("wrote", sub(paste0(here::here(), "/"), "", file.path(out_dir, "supercluster_stability_report.md"), fixed = TRUE), "\n")
}

# ---- the full suite -> CSVs + rds + report ----------------------------------
# Called by main() and by human_cluster_master.qmd, which passes its own partition as ref.
run_suite <- function(ref, B = B_DRAWS, cores = CORES, out_dir = OUT_DIR) {
  res        <- run_draws(ref, B, cores)
  per_draw   <- draws_to_df(res)
  summary_df <- summarise_draws(per_draw)
  cocl       <- setNames(list(comembership(res, ref$n, ref$cellserial)), SCHEME)
  cat(sprintf("  -> K==2 %.1f%% | median Jaccard: continuum %.3f, bursting %.3f\n",
              summary_df$pct_K2, summary_df$jac_cont_max_median, summary_df$jac_burst_max_median))

  write.csv(per_draw,   file.path(out_dir, "supercluster_stability_per_draw.csv"), row.names = FALSE)
  write.csv(summary_df, file.path(out_dir, "supercluster_stability_summary.csv"),  row.names = FALSE)
  saveRDS(list(schemes = cocl, cellserial = ref$cellserial,
               ref_cluster = ref$cluster, seed0 = SEED0, B = B),
          file.path(out_dir, "supercluster_coclustering.rds"))
  write_supercluster_matrix(cocl, ref$cellserial, ref$is_burst, out_dir)
  write_report(ref, summary_df, out_dir)

  cat("\n=== summary ===\n")
  print(summary_df, row.names = FALSE)
  invisible(list(per_draw = per_draw, summary = summary_df, cocl = cocl))
}

# ---- main: runs under Rscript only; source() loads the functions ------------
main <- function() {
  if (MATRIX_ONLY) {
    cc <- readRDS(file.path(CANON_DIR, "supercluster_coclustering.rds"))
    # the bursting supercluster is the age-ordered last cluster (as in run_suite)
    write_supercluster_matrix(cc$schemes, cc$cellserial,
                              cc$ref_cluster == max(cc$ref_cluster), OUT_DIR)
    cat(sprintf("Wrote supercluster_coclustering_matrix.csv and _order.csv to %s\n",
                sub(paste0(here::here(), "/"), "", OUT_DIR, fixed = TRUE)))
    return(invisible(NULL))
  }
  cat(sprintf("Supercluster stability: B=%d, cores=%d, seed0=%d\n", B_DRAWS, CORES, SEED0))
  cat(sprintf("mclust %s | R %s\n", as.character(packageVersion("mclust")), getRversion()))

  ref <- fit_reference()
  cat(sprintf("Reference fit: n=%d, G=%d, K=%d, clusters: %s (bursting = cluster %d, n=%d)\n",
              ref$n, ref$G, ref$K, dist_str(ref$cluster), ref$burst_lab, sum(ref$is_burst)))
  check_reference(ref, strict = REF_STRICT)

  run_suite(ref)
}

if (sys.nframe() == 0L) main()
