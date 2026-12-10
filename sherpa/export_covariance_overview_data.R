# Spearman correlation matrices of the 21 clustering features per age category and their adulthood - infancy
# difference, the per-pair change across age with its block-pair shares, pareto and trajectories.
# Inputs: clustering/results/clustering_results.rds, data/Vars2cluster.csv, sherpa/data/CJ_cells.csv
# (from export_component_joint_data.R). Outputs: sherpa/data/CO_*.csv.
#   Rscript sherpa/export_covariance_overview_data.R
suppressPackageStartupMessages({ library(dplyr); library(tibble) })
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), ".."), winslash = "/") else getwd()
OUT  <- file.path(HPD, "sherpa/data")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FOCUS_F <- c("maxdvdtRatio", "IsiRatio")
LV <- c("Infancy", "Childhood", "Adolescence", "Adulthood")
CORR <- "spearman"   # correlation method of the clustering notebook
N_BLOCK_PAIRS <- 8   # domain-block pairs kept in CO_share.csv, by share of the change

res  <- readRDS(file.path(HPD, "clustering/results/clustering_results.rds"))
vars <- read.csv(file.path(HPD, "data/Vars2cluster.csv"), stringsAsFactors = FALSE)
ds <- res$data_scaled
ac <- factor(as.character(res$data_filtered$AgeCat), levels = LV)
valid <- LV[table(ac)[LV] > ncol(ds)]

pooled_cor <- cor(ds, method = CORR)
cor_by_cat <- lapply(valid, function(lv) cor(ds[ac == lv, , drop = FALSE], method = CORR))
names(cor_by_cat) <- valid

## feature order: complete-linkage clustering of the pooled correlation
hc_ord <- hclust(as.dist((1 - pooled_cor) / 2), method = "complete")$order
ord    <- colnames(pooled_cor)[hc_ord]
write.csv(data.frame(pos = seq_along(ord), feature = ord),
          file.path(OUT, "CO_featorder.csv"), row.names = FALSE)
for (lv in valid)
  write.csv(as.data.frame(cor_by_cat[[lv]][ord, ord]),
            file.path(OUT, sprintf("CO_cormat_%s.csv", lv)), row.names = FALSE)
write.csv(as.data.frame((cor_by_cat[["Adulthood"]] - cor_by_cat[["Infancy"]])[ord, ord]),
          file.path(OUT, "CO_cormat_Diff.csv"), row.names = FALSE)

## per-pair trajectories, span change, block decomposition
feat   <- colnames(ds)
ut     <- upper.tri(matrix(0, length(feat), length(feat)))
pij    <- which(ut, arr.ind = TRUE)
pnames <- paste(feat[pij[, 1]], feat[pij[, 2]], sep = " ~ ")
long <- bind_rows(lapply(valid, function(lv)
  tibble(pair = pnames, AgeCat = lv, cor = cor_by_cat[[lv]][ut])))
long$idx <- as.integer(factor(long$AgeCat, levels = LV))

lin_slope <- function(y, x) sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)
trend <- long |> group_by(pair) |>
  summarise(slope = lin_slope(cor, idx), span_change = slope * (max(idx) - min(idx)),
            .groups = "drop")
dom <- setNames(vars$EphysDomain, vars$VariableNames)
pb <- tibble(pair = pnames, f1 = feat[pij[, 1]], f2 = feat[pij[, 2]]) |>
  left_join(trend, by = "pair") |>
  mutate(abs_change = abs(span_change), b1 = dom[f1], b2 = dom[f2],
         is_cross  = (b1 == "AP stability" & b2 == "Firing properties") |
                     (b2 == "AP stability" & b1 == "Firing properties"),
         is_cross2 = (b1 == "AP waveform"  & b2 == "Firing properties") |
                     (b2 == "AP waveform"  & b1 == "Firing properties"),
         hl = ifelse(is_cross, "stab", ifelse(is_cross2, "wave", "other")),
         block_pair = paste(pmin(b1, b2), pmax(b1, b2), sep = " x "))
total_sq <- sum(pb$span_change^2)
share <- pb |> group_by(block_pair) |>
  summarise(sum_sq = sum(span_change^2), .groups = "drop") |>
  mutate(share = sum_sq / total_sq) |> arrange(desc(share)) |> slice(1:N_BLOCK_PAIRS) |>
  mutate(hl = case_when(block_pair == "AP stability x Firing properties" ~ "stab",
                        block_pair == "AP waveform x Firing properties"  ~ "wave",
                        TRUE ~ "other"))
write.csv(share, file.path(OUT, "CO_share.csv"), row.names = FALSE)

pareto <- pb |> arrange(desc(abs_change)) |>
  mutate(rank = row_number(), cum = cumsum(abs_change) / sum(abs_change)) |>
  select(rank, pair, abs_change, cum, hl)
write.csv(pareto, file.path(OUT, "CO_pareto.csv"), row.names = FALSE)

focus <- pnames[Reduce(`&`, lapply(FOCUS_F, function(f) grepl(f, pnames, fixed = TRUE)))]
stopifnot(length(focus) == 1)
traj <- long |> left_join(select(pb, pair, hl), by = "pair") |>
  mutate(focus = pair == focus) |> select(pair, idx, cor, hl, focus)
write.csv(traj, file.path(OUT, "CO_traj.csv"), row.names = FALSE)

## the focus pair across all ages, on the recorded cells of the CJ export
CJ <- read.csv(file.path(OUT, "CJ_cells.csv"), stringsAsFactors = FALSE)
CJ <- CJ[CJ$dataset == "real", ]
r_all <- cor(CJ$x, CJ$y, method = CORR)   # across all ages
# one row, one column per field
write.csv(data.frame(focus_pair = focus, r_all_ages = r_all, n_all = nrow(CJ),
                     stringsAsFactors = FALSE),
          file.path(OUT, "CO_meta.csv"), row.names = FALSE)

cat(sprintf("features %d | age cats %s\n", ncol(ds), paste(valid, collapse = ", ")))
cat(sprintf("focus pair: %s\n", focus))
cat(sprintf("focus trajectory: %s\n",
            paste(sprintf("%s %+.3f", LV, traj$cor[traj$focus][match(1:4, traj$idx[traj$focus])]),
                  collapse = " | ")))
cat(sprintf("all-ages r (x, y) = %+.3f over %d cells\n", r_all, nrow(CJ)))
cat("wrote CO_{featorder,cormat_*,share,pareto,traj,meta}.csv\n")
