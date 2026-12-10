# EXAMPLE_SEED: the seed of the representative synthetic draw, and the one source for every single-draw panel.
# 1678 is draw 678 of the fidelity suite run with BOOT_B=1000 (sherpa/run_stability.R; draw b uses set.seed(1000 + b)).
# The environment variable EXAMPLE_SEED (or SEED) overrides it for one run; "NA" or empty gives NA.

EXAMPLE_SEED <- local({
  v <- Sys.getenv("EXAMPLE_SEED", Sys.getenv("SEED", "1678"))
  if (identical(toupper(v), "NA") || !nzchar(v)) NA_integer_ else as.integer(v)
})
