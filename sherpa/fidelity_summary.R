# Summarises one fidelity-suite run (sherpa/run_stability.R) with the suite's stability_stats().
# Input: the run folder (argument 1: a name under sherpa/output/, or a path).
# Output: output/fidelity/fidelity_summary.csv (group, metric, value).
# Run with R 4.4.2: Rscript --vanilla sherpa/fidelity_summary.R [run]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), ".."), winslash = "/") else getwd()
# run folder: argument 1, else OUT_TAG or "stability", the folder run_stability.R writes by default
args <- commandArgs(trailingOnly = TRUE)
run <- if (length(args)) args[1] else Sys.getenv("OUT_TAG", "stability")
run_dir <- if (dir.exists(run)) run else file.path(HPD, "sherpa", "output", run)
need <- file.path(run_dir, c("stability_res.rds", "stability_per_draw.csv"))
if (!all(file.exists(need))) stop("missing input: ", paste(need[!file.exists(need)], collapse = ", "), call. = FALSE)

source(file.path(HPD, "sherpa", "stage_population.R"))  # DEV_LEVELS
source(file.path(HPD, "sherpa", "stability_suite.R"))   # stability_stats(), AGECAT_LEVELS

res <- readRDS(file.path(run_dir, "stability_res.rds"))
pd  <- read.csv(file.path(run_dir, "stability_per_draw.csv"))
st  <- stability_stats(res)
thr <- st$resemble[["thresh"]]

rows <- list()
add <- function(group, metric, v, fmt = "%.3f")
  rows[[length(rows) + 1]] <<- data.frame(group = group, metric = metric, value = sprintf(fmt, v))

add("run", "draws completed", st$n_done, fmt = "%.0f")
add("run", "draws failed", st$n_failed, fmt = "%.0f")
add("clustering", "% draws with K = 2 superclusters", 100 * mean(pd$K[!is.na(pd$K)] == 2), fmt = "%.1f")
add("bursting split", sprintf("%% draws reproducing the real split (K = 2 and Jaccard >= %.2f)", thr),
    st$resemble[["pct_good"]], fmt = "%.1f")
add("bursting split", "median Jaccard vs the real bursting region", st$resemble[["jac_median"]])
add("bursting split", "median bursting fraction (%)", 100 * st$resemble[["burst_frac_med"]], fmt = "%.1f")
add("bursting split", "real bursting fraction (%)", 100 * st$burst_frac_real, fmt = "%.1f")
add("correlation", "overall r(real, sim), mean over draws", st$cor_summary[["r_mean"]])
for (i in seq_along(AGECAT_LEVELS))
  add("correlation by age", sprintf("%s r, mean over draws", AGECAT_LEVELS[i]), st$cor_agecat$r_mean[i])

out_dir <- file.path(HPD, "output", "fidelity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, rows), file.path(out_dir, "fidelity_summary.csv"), row.names = FALSE)
