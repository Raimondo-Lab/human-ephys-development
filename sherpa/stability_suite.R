# SHERPA fidelity suite: one matched-hierarchy bootstrap of the generator, scoring per draw the clustering
# (G, K), the bursting split against the recorded one, the staging and the Spearman-correlation fidelity
# overall and per age category; summary statistics and the report.
# Needs (sourced by stability_setup.R): gen_matched(), stage_population(), project_all_pcs(), DEV_LEVELS, mclust, FNN.

AGECAT_LEVELS <- c("Infancy", "Childhood", "Adolescence", "Adulthood")
K_NN <- 15   # neighbours on the recorded PC1-3 that give a synthetic cell its supercluster region

# ---- one bootstrap pass ------------------------------------------------------
# A draw's staging has collapsed when one stage holds more than collapse_thresh of the cells; its
# supercluster split reproduces the recorded one when K = 2 and the bursting-set Jaccard against the
# recorded bursting region is at least resemble_thresh.
run_stability_bootstrap <- function(B, bundles, gen_data, proj, real_ok, feat21,
                                    logflag, key2col, seed0 = 1000,
                                    collapse_thresh = 0.60, resemble_thresh = 0.50,
                                    verbose = 25) {
  stopifnot(all(c("AgeCat", "dev_group") %in% names(real_ok)))
  p        <- length(feat21)
  ncell    <- nrow(real_ok)
  off      <- upper.tri(matrix(0, p, p))
  ac_all   <- factor(real_ok$AgeCat, levels = AGECAT_LEVELS)
  real_stg <- factor(real_ok$dev_group, levels = DEV_LEVELS)

  # recorded references: overall and per-age-category correlation, and PC1-3
  real_scaled <- project_all_pcs(real_ok[, feat21], proj, logflag, feat21)$scaled
  real_cor    <- cor(real_scaled, method = "spearman")
  real_pc3    <- project_all_pcs(real_ok[, feat21], proj, logflag, feat21)$pc[, 1:3]
  real_cor_ac <- lapply(AGECAT_LEVELS, function(l)
    cor(real_scaled[ac_all == l, , drop = FALSE], method = "spearman"))
  names(real_cor_ac) <- AGECAT_LEVELS
  # the recorded bursting supercluster is the bursting stage
  real_isburst <- as.character(real_stg) == "e-state 4"

  # accumulators
  diag <- data.frame(draw = seq_len(B), G = NA_integer_, K = NA_integer_,
                     stage_collapse = NA, cor_overall = NA_real_,
                     burst_jaccard = NA_real_, burst_frac = NA_real_)
  cor_ac_draw <- matrix(NA_real_, B, length(AGECAT_LEVELS), dimnames = list(NULL, AGECAT_LEVELS))
  prop <- matrix(NA_real_, B, 4, dimnames = list(NULL, DEV_LEVELS))
  Ssum <- matrix(0, p, p, dimnames = dimnames(real_cor)); n_cor <- 0L
  Ssum_ac <- setNames(rep(list(matrix(0, p, p, dimnames = dimnames(real_cor))), length(AGECAT_LEVELS)), AGECAT_LEVELS)
  n_cor_ac <- setNames(integer(length(AGECAT_LEVELS)), AGECAT_LEVELS)
  cont <- vector("list", B)
  reps <- vector("list", B)   # per-draw replicate store: features + staging intermediates

  sc0 <- data.frame(subject_id = real_ok$SubjectSerial, cell_id = real_ok$CellSerial,
                    age = real_ok$Age, soma_depth_um = real_ok$SomaDepth,
                    agecat = real_ok$AgeCat, stringsAsFactors = FALSE)

  for (b in seq_len(B)) {
    set.seed(seed0 + b)
    ok <- tryCatch({
      syn    <- gen_matched(sc0, bundles, gen_data, key2col)
      pr     <- project_all_pcs(syn, proj, logflag, feat21)
      scaled <- pr$scaled; pc <- pr$pc
      keep   <- stats::complete.cases(scaled)           # drops cells with a non-positive value of a log-scaled feature

      # ---- correlation fidelity, every draw ----
      sc <- cor(scaled[keep, , drop = FALSE], method = "spearman")
      if (all(is.finite(sc))) {
        diag$cor_overall[b] <- cor(sc[off], real_cor[off])
        Ssum <- Ssum + sc; n_cor <- n_cor + 1L
      }
      for (l in AGECAT_LEVELS) {
        sel <- keep & ac_all == l
        if (sum(sel) > p) {
          sca <- cor(scaled[sel, , drop = FALSE], method = "spearman")
          if (all(is.finite(sca))) {
            cor_ac_draw[b, l] <- cor(sca[off], real_cor_ac[[l]][off])
            Ssum_ac[[l]] <- Ssum_ac[[l]] + sca; n_cor_ac[l] <- n_cor_ac[l] + 1L
          }
        }
      }

      # ---- clustering structure + staging ----
      st <- stage_population(syn, age = sc0$age, agecat = sc0$agecat,
                             proj = proj, logflag = logflag, feat21 = feat21)
      diag$G[b] <- st$G[1]; diag$K[b] <- st$K[1]
      p4 <- as.numeric(table(factor(st$dev_group, levels = DEV_LEVELS))) / ncell
      prop[b, ] <- p4
      diag$stage_collapse[b] <- max(p4) > collapse_thresh   # one stage holds more than collapse_thresh

      # ---- bursting split vs the recorded bursting region --------------------
      # kNN (k = K_NN) on the recorded PC1-3 gives the supercluster region of each synthetic cell;
      # Jaccard scores the draw's bursting set against it.
      sim_burst <- st$cluster == max(st$cluster)
      ref_burst <- as.logical(as.character(FNN::knn(
        train = real_pc3, test = pc[, 1:3, drop = FALSE],
        cl = factor(real_isburst), k = K_NN)))
      uni <- sum(sim_burst | ref_burst)
      diag$burst_jaccard[b] <- if (uni > 0) sum(sim_burst & ref_burst) / uni else 0
      diag$burst_frac[b]    <- mean(sim_burst)

      cont[[b]] <- data.frame(PC1 = pc[, 1], PC2 = pc[, 2], PC3 = pc[, 3],
                              burst = sim_burst,
                              stage = as.character(st$dev_group), draw = b,
                              stringsAsFactors = FALSE)
      # replicate store: seed, synthetic features and the staging intermediates (component,
      # supercluster, pseudotime), so a draw can be re-staged without refitting
      reps[[b]] <- data.frame(draw = b, seed = seed0 + b,
                              subject_id = sc0$subject_id, cell_id = sc0$cell_id,
                              age = sc0$age, agecat = sc0$agecat, syn,
                              component = st$component, cluster = st$cluster,
                              pt_shared = st$pt_shared, dev_group = as.character(st$dev_group),
                              G = st$G[1], K = st$K[1], stringsAsFactors = FALSE)
      TRUE
    }, error = function(e) { cat(sprintf("  draw %d FAILED: %s\n", b, conditionMessage(e))); FALSE })
    if (verbose && (b %% verbose == 0 || b == B))
      cat(sprintf("  draw %d/%d  (G=%s K=%s collapse=%s)\n", b, B,
                  diag$G[b], diag$K[b], diag$stage_collapse[b]))
  }

  sim_cor    <- Ssum / n_cor
  sim_cor_ac <- setNames(lapply(AGECAT_LEVELS, function(l)
    if (n_cor_ac[l] > 0) Ssum_ac[[l]] / n_cor_ac[l] else NA), AGECAT_LEVELS)

  list(B = B, ncell = ncell, seed0 = seed0, collapse_thresh = collapse_thresh,
       resemble_thresh = resemble_thresh,
       diag = diag, prop = prop, cor_ac_draw = cor_ac_draw,
       sim_cor = sim_cor, real_cor = real_cor, sim_cor_ac = sim_cor_ac, real_cor_ac = real_cor_ac,
       n_cor = n_cor, cont = do.call(rbind, cont),
       real_pc3 = real_pc3, real_stage = real_stg, real_ok = real_ok, feat21 = feat21,
       replicates = do.call(rbind, reps[!vapply(reps, is.null, logical(1))]))
}

# ---- summary statistics ----------------------------------------------------
stability_stats <- function(res) {
  d <- res$diag; off <- upper.tri(res$real_cor)
  done <- !is.na(d$G)
  realprop <- as.numeric(table(factor(res$real_stage, levels = DEV_LEVELS))) / res$ncell
  list(
    n_done = sum(done), n_failed = sum(!done),
    pct_K_eq_2 = 100 * mean(d$K[done] == 2),
    # draws reproducing the recorded split, and the bursting set's Jaccard and size
    resemble = local({
      thr  <- res$resemble_thresh
      good <- done & !is.na(d$burst_jaccard) & d$K == 2 & d$burst_jaccard >= thr
      c(thresh          = thr,
        pct_good        = 100 * mean(good[done]),
        jac_median      = median(d$burst_jaccard[done], na.rm = TRUE),
        burst_frac_med  = median(d$burst_frac[done],    na.rm = TRUE))
    }),
    burst_frac_real = realprop[4],   # share of the recorded cells in the bursting stage
    cor_summary = c(r_mean = mean(d$cor_overall, na.rm = TRUE),
                    r_bootavg = cor((res$sim_cor)[off], (res$real_cor)[off]),
                    mad_bootavg = mean(abs((res$sim_cor - res$real_cor)[off]))),
    cor_agecat = data.frame(
      AgeCat = AGECAT_LEVELS,
      r_mean = colMeans(res$cor_ac_draw, na.rm = TRUE),
      row.names = NULL))
}

# ---- report (markdown) and per-draw CSV ------------------------------------
write_stability_report <- function(res, stats, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
  L <- c(
    "# SHERPA stability report", "",
    sprintf("- bootstrap: **B = %d** matched-hierarchy draws (seed0 = %d), %d cells/draw; %d completed, %d failed",
            res$B, res$seed0, res$ncell, stats$n_done, stats$n_failed), "",
    "## Clustering structure", "",
    sprintf("- draws recovering the two superclusters (K = 2): **%.1f%%**", stats$pct_K_eq_2),
    sprintf("- draws reproducing the recorded split (K = 2 and Jaccard >= %s): **%.1f%%**",
            fmt(stats$resemble["thresh"], 2), stats$resemble["pct_good"]),
    sprintf("- Jaccard vs the recorded bursting region (kNN, k = %d, on the recorded PC1-3): median **%s**",
            K_NN, fmt(stats$resemble["jac_median"])),
    sprintf("- bursting supercluster fraction: median %s (recorded %s)",
            fmt(stats$resemble["burst_frac_med"]), fmt(stats$burst_frac_real)), "",
    "## Correlation preservation", "",
    sprintf("- overall: r(recorded, simulated), mean over draws **%s**", fmt(stats$cor_summary["r_mean"])), "",
    "| age category | r (mean over draws) |", "|---|---|")
  for (i in seq_len(nrow(stats$cor_agecat))) L <- c(L, sprintf("| %s | %s |",
    stats$cor_agecat$AgeCat[i], fmt(stats$cor_agecat$r_mean[i])))
  L <- c(L, "")
  writeLines(L, file.path(out_dir, "stability_report.md"))
  write.csv(res$diag, file.path(out_dir, "stability_per_draw.csv"), row.names = FALSE)
  cat("wrote stability_report.md + stability_per_draw.csv to", out_dir, "\n")
  invisible(file.path(out_dir, "stability_report.md"))
}
