# Normative referencing statistics with SHERPA's referencing method (shiny_app/referencing.R).
# Inputs: data/Human_frontal_dataset.csv, data/test_control_example.csv, SHERPA's human model bundles.
# Outputs: output/referencing/frontal_alignment.csv (offset and spread of the frontal cells against the
# temporal reference) and output/referencing/test_control_example.csv (group test after alignment).
#   SHERPA_REPO=<SHERPA checkout> Rscript --vanilla sherpa/referencing_stats.R   (R 4.4.2, repository root)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HPD <- if (length(script)) normalizePath(file.path(dirname(script), ".."), winslash = "/") else getwd()
# SHERPA checkout: SHERPA_REPO, else the sibling folder SHERPA
SIM <- Sys.getenv("SHERPA_REPO", file.path(dirname(HPD), "SHERPA"))
APP <- file.path(SIM, "shiny_app")

suppressPackageStartupMessages({ library(glmmTMB); library(splines) })
for (f in c("predict_bundle.R", "mle_comparison.R", "normative_panel.R", "referencing.R", "casecontrol_panel.R"))
  source(file.path(APP, f))

bundle <- function(feature) load_bundle(feature, "human", bundle_root = file.path(APP, "model_bundles"))
out_dir <- file.path(HPD, "output", "referencing")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- frontal cells against the temporal reference: offset c and spread s, with their P values ----
FRONTAL <- c(BaseVm = "basevm", Ri = "input_resistance", Tau = "tau", Rheobase = "rheobase")
SPREAD_B <- 20000L   # donor-bootstrap resamples for the spread P (the app uses 500)
fr <- read.csv(file.path(HPD, "data", "Human_frontal_dataset.csv"))

frontal <- do.call(rbind, lapply(names(FRONTAL), function(col) {
  b <- bundle(FRONTAL[[col]])
  d <- fr[complete.cases(fr[, c("Age", col, "SomaDepth")]), ]
  d <- d[is.finite(to_model_scale(d[[col]], b)), ]
  al <- ref_align(b, d[[col]], d$Age, d$SomaDepth, as.character(d$SubjectSerial), B = SPREAD_B)
  data.frame(feature = col, n_cells = al$n, n_donors = al$n_donor,
             offset = al$offset, offset_pct = ref_offset_pct(b, al$offset, al$p$mu[al$ok]),
             p_offset = al$p_offset, spread = al$scale, p_spread = al$p_scale)
}))
write.csv(frontal, file.path(out_dir, "frontal_alignment.csv"), row.names = FALSE)

# ---- test-control example: offset from the controls, then the group difference in aligned z ----
tc <- read.csv(file.path(HPD, "data", "test_control_example.csv"))
a <- cc_analyze(bundle("input_resistance"), tc$Ri, tc$Age, tc$Depth, tc$Subject, tc$Group,
                control_level = "Control")
test_control <- data.frame(feature = "Ri", n_control = a$meta$n_con, n_test = a$meta$n_tst,
                           control_offset = a$meta$offset, p_naive = a$meta$p_naive,
                           p_adjusted = a$meta$p_adj, p_referenced = a$meta$p_ref)
write.csv(test_control, file.path(out_dir, "test_control_example.csv"), row.names = FALSE)

print(frontal, row.names = FALSE, digits = 3)
print(test_control, row.names = FALSE, digits = 3)
