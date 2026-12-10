# Median leave-one-subject-out R² across the human features of Supplementary Table 7 (the
# mouse median, scored from the matched age, is in scripts/loo_mouse_matched_range.R).
# Input: output/loo/<feature>_human.csv, written by the feature notebooks (chunk loo-cv).
# Output: output/loo/loo_median_r2.csv.

suppressPackageStartupMessages(library(here))

loo_dir <- here("output", "loo")

# Features with one value per AP number are scored at the first AP.
AP_NR <- 1

files <- list.files(loo_dir, pattern = "_human\\.csv$", full.names = TRUE)
loo <- do.call(rbind, lapply(files, function(f) {
  d <- read.csv(f)
  if ("APnr" %in% names(d)) d <- d[d$APnr == AP_NR, ]
  stopifnot(nrow(d) == 1)
  data.frame(feature = d$feature, r2 = d$r2)
}))

out <- data.frame(species = "human", n_features = nrow(loo), median_r2 = median(loo$r2),
                  features = paste(sort(loo$feature), collapse = ";"))

write.csv(out, file.path(loo_dir, "loo_median_r2.csv"), row.names = FALSE)
print(out[, c("species", "n_features", "median_r2")], row.names = FALSE)
