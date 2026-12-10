# Agreement between the four human firing-property mixtures (burst index, max ratio, max
# frequency, local variation), and their overlap with the e-states of the clustering.
# Reads output/component_assignment/human_<feature>_component_assignment.csv and
# clustering/results/human_cluster_data.csv; writes
# output/firing_properties/human_firing_component_{concordance,by_estate}.csv.

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

feats <- c(max_ratio       = "Max ISI ratio",
           local_variation = "Local variation",
           max_freq        = "Max firing freq.",
           isi_ratio       = "ISI ratio")
fo <- unname(feats)
estates <- c(E1 = "e-state 1", E2 = "e-state 2",
             E3 = "e-state 3", E4 = "e-state 4")

out_dir <- here::here("output", "firing_properties")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ── per-cell labels and posteriors ───────────────────────────────────────────
assign_one <- function(f) {
  read.csv(here::here("output", "component_assignment",
                      paste0("human_", f, "_component_assignment.csv")),
           stringsAsFactors = FALSE) |>
    transmute(CellSerial, feature = f, label = component_label, p_high = prob_high)
}
long <- bind_rows(lapply(names(feats), assign_one)) |>
  mutate(feature = factor(feature, levels = names(feats), labels = feats),
         label   = factor(label, levels = c("high", "low")))

# keep only the cells scored by every feature
complete_cells <- long |> count(CellSerial) |> filter(n == length(feats)) |> pull(CellSerial)
long <- long |> filter(CellSerial %in% complete_cells)

# per-cell P(high), one column per feature
wide <- long |>
  select(CellSerial, feature, p_high) |>
  pivot_wider(names_from = feature, values_from = p_high)
P <- as.matrix(wide[, -1])

cell <- long |>
  group_by(CellSerial) |>
  summarise(n_high    = sum(label == "high"),
            # 0 = a coin flip in every feature, 1 = fully committed in every feature
            certainty = mean(abs(p_high - 0.5)) * 2,
            .groups = "drop")
long <- long |> left_join(cell, by = "CellSerial")

lab_wide <- long |> select(CellSerial, feature, label) |>
  pivot_wider(names_from = feature, values_from = label)

# ── pairwise concordance ─────────────────────────────────────────────────────
pairs_all <- t(combn(fo, 2))
pair_tab <- lapply(seq_len(nrow(pairs_all)), function(k) {
  a <- pairs_all[k, 1]; b <- pairs_all[k, 2]
  tb <- table(lab_wide[[a]], lab_wide[[b]])
  data.frame(feature_a = a, feature_b = b, n_cells = sum(tb),
             both_high = tb["high", "high"], both_low = tb["low", "low"],
             a_high_b_low = tb["high", "low"], a_low_b_high = tb["low", "high"],
             n_concordant = tb["high", "high"] + tb["low", "low"],
             pct_concordant = round(100 * (tb["high","high"] + tb["low","low"]) / sum(tb), 2))
}) |> bind_rows()

conc_pct <- 100 * sum(pair_tab$n_concordant) / sum(pair_tab$n_cells)

cat(sprintf("cells scored by all %d features: %d\n", length(feats), nrow(cell)))
cat(sprintf("pairwise concordance %.1f%% over %d pairs\n\n", conc_pct, nrow(pairs_all)))
print(pair_tab, row.names = FALSE)

# ── e-states of the cells scored by all four mixtures ────────────────────────
clus_csv <- here::here("clustering", "results", "human_cluster_data.csv")
sc <- NULL
if (file.exists(clus_csv)) {
  clus <- read.csv(clus_csv, stringsAsFactors = FALSE)
  stopifnot("dev_group" %in% names(clus), all(estates %in% clus$dev_group))
  sc <- cell |> inner_join(clus[, c("CellSerial", "dev_group")], by = "CellSerial")
  sc$all_high <- as.integer(sc$n_high == length(feats))
  cat(sprintf("\n\n%d of the %d cells scored by all four mixtures are also in the clustering\n",
              nrow(sc), nrow(cell)))
} else {
  cat("\n\nclustering/results/human_cluster_data.csv not found -- skipping the",
      "e-state overlap\n")
}

# ── tabular outputs ──────────────────────────────────────────────────────────
old_scipen <- getOption("scipen"); options(scipen = 999)

write.csv(pair_tab, file.path(out_dir, "human_firing_component_concordance.csv"),
          row.names = FALSE)

n_csv <- 1
if (!is.null(sc)) {
  # The e-state overlap as a table, read both ways round. Per e-state: what
  # fraction of its cells the four mixtures unanimously call high ("irregular"),
  # unanimously low ("regular") or split on ("mixed"). Per verdict: how the
  # cells with that verdict distribute over the e-states. Verdict shares are
  # over the clustered cells; the "not clustered" row holds the other cells.
  est_cells <- cell |>
    left_join(clus[, c("CellSerial", "dev_group")], by = "CellSerial") |>
    mutate(estate  = ifelse(is.na(dev_group), "not clustered",
                            names(estates)[match(dev_group, estates)]),
           verdict = case_when(n_high == length(feats) ~ "irregular",
                               n_high == 0             ~ "regular",
                               TRUE                    ~ "mixed"))
  tab <- table(factor(est_cells$estate, levels = c(names(estates), "not clustered")),
               factor(est_cells$verdict, levels = c("irregular", "mixed", "regular")))
  tab <- rbind(unclass(tab), "all clustered" = colSums(tab[names(estates), ]))
  n_row   <- rowSums(tab)
  col_tot <- tab["all clustered", ]
  by_est <- data.frame(
    estate      = rownames(tab),
    dev_group   = c(unname(estates), NA, NA),
    n_cells     = n_row,
    n_irregular = tab[, "irregular"], n_mixed = tab[, "mixed"], n_regular = tab[, "regular"],
    pct_irregular_of_estate = round(100 * tab[, "irregular"] / n_row, 1),
    pct_mixed_of_estate     = round(100 * tab[, "mixed"]     / n_row, 1),
    pct_regular_of_estate   = round(100 * tab[, "regular"]   / n_row, 1),
    pct_of_irregular = round(100 * tab[, "irregular"] / col_tot["irregular"], 1),
    pct_of_mixed     = round(100 * tab[, "mixed"]     / col_tot["mixed"], 1),
    pct_of_regular   = round(100 * tab[, "regular"]   / col_tot["regular"], 1),
    row.names = NULL)
  by_est[by_est$estate == "not clustered",
         c("pct_of_irregular", "pct_of_mixed", "pct_of_regular")] <- NA
  write.csv(by_est, file.path(out_dir, "human_firing_component_by_estate.csv"),
            row.names = FALSE)
  cat("\nfiring-component verdict by e-state (pct_*_of_estate: row %;",
      "pct_of_*: column %, clustered cells only)\n")
  print(by_est, row.names = FALSE)
  n_csv <- 2
}

options(scipen = old_scipen)
cat(sprintf("\n\nwrote %d CSVs to output/firing_properties/\n",
            n_csv))
