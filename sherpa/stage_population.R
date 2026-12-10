# stage_population(): the clustering and staging of human_cluster_master.qmd applied to a synthetic population on
# the recorded PCA rotation: VVI GMM on PC1-3 (G by BIC elbow on 1:5), clustCombi merge (K by entropy elbow),
# age-ordered clusters, component-anchored slingshot on PC1-10; bursting stage = oldest cluster, the continuum cut
# into three stages by pseudotime rank at 0.25 / 0.65. Also defines project_all_pcs() and DEV_LEVELS.
suppressPackageStartupMessages({
  library(mclust); library(slingshot); library(SingleCellExperiment)
})

DEV_LEVELS <- c("e-state 1", "e-state 2", "e-state 3", "e-state 4")

# PC scores of a feature table (the 21 clustering columns) on the recorded rotation, and the z-scored features
project_all_pcs <- function(feat_df, proj, logflag, feat21) {
  X <- as.matrix(feat_df[, feat21, drop = FALSE])
  for (f in feat21) if (isTRUE(logflag[[f]])) X[, f] <- log(X[, f])
  Z  <- sweep(sweep(X, 2, proj$scale_center, "-"), 2, proj$scale_sd, "/")
  Zc <- sweep(Z, 2, proj$pca_center, "-")
  list(pc = Zc %*% proj$pca_rotation, scaled = Z)
}

stage_population <- function(feat_df, age, agecat, proj, logflag, feat21,
                             n_pcs_gmm = 3, n_pcs_sling = 10,
                             component_grid = 1:5, model_name = "VVI",
                             pt_breaks = c(0.25, 0.65), return_traj = FALSE) {
  pr  <- project_all_pcs(feat_df, proj, logflag, feat21)
  PC  <- pr$pc
  n   <- nrow(PC)
  pca_gmm   <- PC[, seq_len(n_pcs_gmm), drop = FALSE]
  pca_sling <- PC[, seq_len(min(n_pcs_sling, ncol(PC))), drop = FALSE]

  ## --- GMM (VVI) with BIC-elbow G selection ---
  g0  <- Mclust(pca_gmm, G = component_grid, modelNames = model_name,
                control = emControl(itmax = 100), verbose = FALSE)
  bic <- as.numeric(g0$BIC[as.character(component_grid), model_name])
  ok  <- is.finite(bic); gg <- component_grid[ok]; nb <- (-bic[ok]) / min(-bic[ok])
  chord <- nb[1] + (nb[length(nb)] - nb[1]) * (gg - gg[1]) / (gg[length(gg)] - gg[1])
  selG  <- gg[which.max(chord - nb)]
  gmm   <- if (selG != g0$G)
    Mclust(pca_gmm, G = selG, modelNames = model_name,
           control = emControl(itmax = 100), verbose = FALSE) else g0
  comp  <- gmm$classification; G <- gmm$G

  if (G == 1) {  # degenerate: no structure -> everything developmental, pt ~ PC1
    pt <- (PC[,1] - min(PC[,1])) / (max(PC[,1]) - min(PC[,1]))
    z  <- (rank(pt, ties.method = "first") - 0.5) / length(pt)
    grp <- cut(z, c(-Inf, pt_breaks, Inf), labels = DEV_LEVELS[1:3], include.lowest = TRUE)
    return(data.frame(component = 1L, cluster = 1L, pt_shared = pt,
                      dev_group = factor(as.character(grp), levels = DEV_LEVELS),
                      G = 1L, K = 1L))
  }

  ## --- clustCombi merge -> K clusters, age-ordered (1 = youngest) ---
  cc <- clustCombi(object = gmm)
  K  <- clustCombiOptim(cc)$numClusters.combi
  cl_K <- cc$classification[[K]]
  cl_age     <- tapply(age, cl_K, median, na.rm = TRUE)
  cl_relabel <- rank(cl_age, ties.method = "first")
  cluster_assignments <- as.integer(cl_relabel[as.character(cl_K)])

  ## --- component-anchored slingshot pseudotime on PCA (PC1-10) ---
  infant_frac <- tapply(agecat == "Infancy", comp, mean, na.rm = TRUE)
  order_inf   <- as.integer(names(sort(infant_frac, decreasing = TRUE)))
  start_comp  <- order_inf[1]
  end_comp    <- tail(setdiff(order_inf, start_comp), 2)
  sce <- SingleCellExperiment(
    assays      = list(counts = t(pr$scaled)),
    reducedDims = list(PCA = pca_sling),
    colData     = DataFrame(Components = factor(comp, levels = seq_len(G))))
  sce <- slingshot(sce, clusterLabels = "Components", reducedDim = "PCA",
                   start.clus = start_comp, end.clus = end_comp,
                   allow.breaks = TRUE, smoother = "smooth.spline", df = 3)
  pst <- slingPseudotime(sce)
  norm01 <- function(v) { r <- range(v, na.rm = TRUE)
    if (!is.finite(r[1]) || diff(r) == 0) return(v - r[1]); (v - r[1]) / diff(r) }
  pt_shared <- if (is.null(dim(pst))) norm01(pst) else rowMeans(apply(pst, 2, norm01), na.rm = TRUE)

  ## --- staging: bursting = oldest cluster; continuum cut by pseudotime rank at pt_breaks ---
  burst_cl <- max(cluster_assignments)
  is_burst <- cluster_assignments == burst_cl
  dev_idx  <- which(!is_burst)
  grp <- rep(NA_character_, n)
  if (length(dev_idx) > 0) {
    pt_dev <- pt_shared[dev_idx]
    z <- (rank(pt_dev, ties.method = "first") - 0.5) / length(pt_dev)
    grp[dev_idx] <- as.character(cut(z, c(-Inf, pt_breaks, Inf),
                                     labels = DEV_LEVELS[1:3], include.lowest = TRUE))
  }
  grp[is_burst] <- "e-state 4"

  out <- data.frame(component = comp, cluster = cluster_assignments, pt_shared = pt_shared,
                    dev_group = factor(grp, levels = DEV_LEVELS), G = G, K = K)

  if (isTRUE(return_traj)) {
    # per-lineage slingshot curves (PC1-2), and which lineage is the bursting fate
    lin     <- slingshot::slingLineages(sce)
    comp_cl <- tapply(cluster_assignments, comp,
                      function(z) as.integer(names(which.max(table(z)))))
    burst_comp_ids <- names(comp_cl)[comp_cl == burst_cl]
    term      <- vapply(lin, function(l) l[length(l)], character(1))
    bl        <- which(term %in% burst_comp_ids)
    burst_lin <- if (length(bl) >= 1) bl[1] else length(lin)
    adult_lin <- setdiff(seq_along(lin), burst_lin)
    crv <- slingshot::slingCurves(sce)
    curves_pc <- lapply(crv, function(cc) cc$s[cc$ord, 1:2, drop = FALSE])
    # per-lineage pseudotime as well (NA = the cell is off that lineage)
    pst_mat <- if (is.null(dim(pst))) matrix(pst, ncol = 1) else as.matrix(pst)
    attr(out, "traj") <- list(curves = curves_pc, burst_lin = burst_lin,
                              adult_lin = adult_lin, n_lin = length(lin),
                              pseudotime = pst_mat)
  }
  out
}
