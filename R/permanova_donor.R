# Donor-level permutation tests for the multivariate age-category analysis: PERMANOVA
# (pseudo-F of period after a covariate, as vegan::adonis2 reports it for Euclidean distance
# and sequential terms) and the dispersion test, with period labels shuffled among donors
# so each donor's cells stay together. Input: scores, covariate, period and donor per cell.

# donor index per cell and the single group code per donor (stops if a donor spans groups)
.donor_map <- function(group, donor) {
  donor <- factor(donor)
  lab   <- tapply(as.integer(group), donor, unique, simplify = FALSE)
  if (any(lengths(lab) != 1)) stop("each donor must belong to exactly one group")
  list(di = as.integer(donor), dlab = unlist(lab, use.names = FALSE), donors = levels(donor))
}

# nperm x n_cells matrix of group codes, labels shuffled among donors. A two-group design
# with at most nperm distinct relabelings is enumerated in full instead (attr "exact" = TRUE).
donor_perm_matrix <- function(group, donor, nperm = 9999, seed = 123) {
  group <- droplevels(factor(group))
  m     <- .donor_map(group, donor)
  nd    <- length(m$dlab)
  if (nlevels(group) == 2) {
    n1 <- sum(m$dlab == 1L)
    if (choose(nd, n1) <= nperm) {
      cmb <- utils::combn(nd, n1)
      P <- t(apply(cmb, 2, function(idx) {
        lab <- rep(2L, nd); lab[idx] <- 1L; lab[m$di]
      }))
      attr(P, "exact") <- TRUE
      return(P)
    }
  }
  set.seed(seed)
  P <- t(replicate(nperm, sample(m$dlab)[m$di]))
  attr(P, "exact") <- FALSE
  P
}

# Closure returning sequential pseudo-F and R2 of group (codes 1..k) after `covar`,
# Euclidean distance; identical to adonis2(Y ~ covar + group, method = "euclidean",
# by = "terms") for the group term.
make_seq_pseudoF <- function(Y, covar = NULL) {
  Y   <- scale(as.matrix(Y), scale = FALSE)
  n   <- nrow(Y)
  sst <- sum(Y^2)
  M1  <- if (is.null(covar)) matrix(1, n, 1) else cbind(1, as.matrix(covar))
  Q1  <- qr(M1)
  r1  <- qr.resid(Q1, Y)
  rss1 <- sum(r1^2)
  p1  <- Q1$rank
  function(gcodes, k) {
    G   <- outer(gcodes, 2:k, "==") * 1
    Gr  <- qr.resid(Q1, G)
    Qg  <- qr(Gr)
    ssg <- sum(qr.fitted(Qg, r1)^2)
    df1 <- Qg$rank
    df2 <- n - p1 - df1
    c(F = (ssg / df1) / ((rss1 - ssg) / df2), R2 = ssg / sst, df1 = df1, df2 = df2)
  }
}

# Permutation P with vegan's tolerance: (1 + #{F* >= F}) / (1 + nperm), or #{F* >= F} / n
# for an exact enumeration (which includes the observed labeling).
.perm_p <- function(null, obs, exact) {
  EPS <- sqrt(.Machine$double.eps)
  hits <- sum(null >= obs - EPS)
  if (exact) hits / length(null) else (hits + 1) / (length(null) + 1)
}

# PERMANOVA (group after covariate) with the null built by permuting group among donors.
permanova_perm <- function(Y, covar, group, donor, nperm = 9999, seed = 123) {
  group <- droplevels(factor(group))
  k     <- nlevels(group)
  stat  <- make_seq_pseudoF(Y, covar)
  obs   <- stat(as.integer(group), k)
  P     <- donor_perm_matrix(group, donor, nperm, seed)
  null  <- apply(P, 1, function(gc) stat(gc, k)[["F"]])
  exact <- isTRUE(attr(P, "exact"))
  list(F = obs[["F"]], R2 = obs[["R2"]], df1 = obs[["df1"]], df2 = obs[["df2"]],
       p = .perm_p(null, obs[["F"]], exact), n_perm = length(null), exact = exact,
       null_F95 = unname(stats::quantile(null, 0.95)), null = null,
       n_cells = nrow(as.matrix(Y)), n_donors = length(unique(donor)),
       example_perm = P[1, ])
}

# betadisper F statistic (spatial median, bias-adjusted) computed on Euclidean coordinates;
# equals anova(betadisper(vegdist(X, "euclidean"), g, bias.adjust = TRUE))$F.
dispersion_F <- function(X, g) {
  g   <- droplevels(factor(g))
  med <- vegan:::ordimedian(X, g)
  gi  <- as.integer(g)
  z   <- sqrt(rowSums((X - med[gi, , drop = FALSE])^2))
  n   <- tabulate(gi)
  z   <- z * sqrt(n / (n - 1))[gi]
  stats::anova(stats::lm(z ~ g))$F[1]
}

# Dispersion test with the null built by permuting group among donors (cells stay together).
dispersion_by_donor <- function(X, group, donor, nperm = 9999, seed = 123) {
  group <- droplevels(factor(group))
  X     <- as.matrix(X)
  obs   <- dispersion_F(X, group)
  P     <- donor_perm_matrix(group, donor, nperm, seed)
  null  <- apply(P, 1, function(gc) dispersion_F(X, factor(gc, levels = seq_len(nlevels(group)))))
  list(F = obs, p = .perm_p(null, obs, isTRUE(attr(P, "exact"))), n_perm = length(null),
       null_F95 = unname(stats::quantile(null, 0.95)))
}

# All pairwise tests between groups (same model), with Bonferroni-adjusted P.
pairwise_perm <- function(Y, covar, group, donor, nperm = 9999, seed = 123) {
  group <- droplevels(factor(group))
  lv    <- levels(group)
  out   <- list()
  for (i in 1:(length(lv) - 1)) for (j in (i + 1):length(lv)) {
    keep <- group %in% lv[c(i, j)]
    r <- permanova_perm(as.matrix(Y)[keep, , drop = FALSE],
                        if (is.null(covar)) NULL else covar[keep],
                        group[keep], donor[keep], nperm, seed)
    out[[length(out) + 1]] <- data.frame(
      comparison = paste(lv[i], "vs", lv[j]), n_cells = r$n_cells, n_donors = r$n_donors,
      df1 = r$df1, df2 = r$df2, F = r$F, R2 = r$R2, p = r$p, n_perm = r$n_perm,
      exact = r$exact, null_F95 = r$null_F95)
  }
  res <- do.call(rbind, out)
  res$p_bonferroni <- pmin(1, res$p * nrow(res))
  res
}
