# SHERPA fidelity suite: B synthetic populations matched to the recorded cells, each clustered
# and staged as the recorded data, summarised against them. Writes stability_report.md,
# stability_per_draw.csv, replicates.rds and stability_res.rds to sherpa/output/<OUT_TAG>/.
#
#   SHERPA_REPO=<SHERPA checkout> Rscript --vanilla sherpa/run_stability.R   (R 4.4.2)

B       <- as.integer(Sys.getenv("BOOT_B", "1000"))   # synthetic populations
SEED0   <- 1000                                       # draw b uses set.seed(SEED0 + b)
OUT_TAG <- Sys.getenv("OUT_TAG", "stability")

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), ".."), winslash = "/") else normalizePath(".", winslash = "/")
source(file.path(HPD, "sherpa", "stability_setup.R"))
OUT_DIR <- file.path(ROOT, "output", OUT_TAG)
# An existing run is kept unless OVERWRITE is set.
if (dir.exists(OUT_DIR) && length(list.files(OUT_DIR)) &&
    !nzchar(Sys.getenv("OVERWRITE"))) {
  stop(sprintf(paste0("output/%s already holds %d file(s) from a previous run.\n",
                      "  Set OUT_TAG=<new-name> to keep it, or OVERWRITE=1 to replace it."),
               OUT_TAG, length(list.files(OUT_DIR))), call. = FALSE)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("SHERPA stability test | B=%d | %d cells\n", B, nrow(real_ok)))

# Provenance of the generator and environment of this run.
.git_state <- function(repo) tryCatch({
  h <- system2("git", c("-C", repo, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)
  d <- length(system2("git", c("-C", repo, "status", "--porcelain"),
                      stdout = TRUE, stderr = FALSE)) > 0
  paste0(h, if (isTRUE(d)) " (DIRTY - uncommitted changes)" else "")
}, error = function(e) "unknown (git unavailable)")
prov <- c(
  sprintf("run               : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("out_tag           : %s", OUT_TAG),
  sprintf("B                 : %d", B),
  sprintf("seed0             : %d   (draw b uses set.seed(seed0 + b); the per-draw", SEED0),
  "                    seed is stored in replicates$seed)",
  sprintf("example_seed      : %s", EXAMPLE_SEED),
  sprintf("SHERPA HEAD       : %s", .git_state(SIM)),
  sprintf("HumanPhysDev HEAD : %s", .git_state(HPD)),
  "simulator files   : SHERPA/shiny_app/{predict_bundle.R, generate_population.R,",
  "                    generator_data.rds, model_bundles/}",
  sprintf("n cells (real_ok) : %d", nrow(real_ok)),
  sprintf("R                 : %s", R.version.string),
  sprintf("RNGkind           : %s", paste(RNGkind(), collapse = " / ")))
writeLines(prov, file.path(OUT_DIR, "PROVENANCE.txt"))
cat("---- provenance ----\n", paste(prov, collapse = "\n"), "\n--------------------\n\n", sep = "")

t0 <- proc.time()[["elapsed"]]
res   <- run_stability_bootstrap(B, bundles, gen_data, proj, real_ok, feat21, logflag, key2col,
                                 seed0 = SEED0, verbose = max(1, B %/% 8))
stats <- stability_stats(res)
write_stability_report(res, stats, OUT_DIR)
saveRDS(res$replicates, file.path(OUT_DIR, "replicates.rds"))
saveRDS(res[setdiff(names(res), "replicates")], file.path(OUT_DIR, "stability_res.rds"))
cat(sprintf("saved replicate store: %s rows (%d draws) -> %s\n",
            format(nrow(res$replicates), big.mark = ","), res$B, file.path(OUT_DIR, "replicates.rds")))
cat(sprintf("bootstrap + report in %.1f min\n", (proc.time()[["elapsed"]] - t0) / 60))
