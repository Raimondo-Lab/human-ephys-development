# Exports the observed cells (original units) for the infant-extension allometry analyses
# (hpc_boot/matlab/allometry_lmm_infant.m): human cells from the 3 df human infant bundle
# (`source` marks the infant cells), mouse cells from the mouse core bundle.
# The infant cells are the rows of the extended data that are not in the core table (the human
# core bundle): Barzo's cells ("BAR infant") and this study's own infant cells ("Own infant").
# The notebooks label the extended data by dataset for their plots, which gives the own infant
# cells "Core"; allometry_lmm_infant.m adds only the rows labelled infant to the core cells.
# Output: output/allometry_cells_infant/<species>_<feature>_allomcells.csv.
#   Rscript hpc_boot/rcode/export_infant_allom_cells.R        (from the repo root)

repo   <- getwd()
if (!dir.exists(file.path(repo, "models"))) stop("run from the repo root (no models/ here)")
feats  <- c("basevm", "input_resistance", "tau", "rheobase")
outdir <- file.path(repo, "output", "allometry_cells_infant")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Soma depth in mm (SomaDepth um / 1000), the scale of the bootstrap cellmeta.
depth_mm <- function(d) as.numeric(d$SomaDepth) / 1000

for (f in feats) {
  md <- file.path(repo, "models", f)

  # var_name holds the observed value in original units
  dh <- readRDS(file.path(md, "human_infant_ns3_bundle.rds"))$dat
  ph <- dh$var_name
  srch <- as.character(dh$source)
  # Rows not in the core table are infant-extension rows; those labelled "Core" are our own.
  core_cells <- as.character(readRDS(file.path(md, "human_core_bundle.rds"))$dat$CellSerial)
  ext <- !as.character(dh$CellSerial) %in% core_cells
  if (any(grepl("infant", srch[!ext], ignore.case = TRUE)))
    stop(f, ": rows labelled infant are in the core table")
  srch[ext & !grepl("infant", srch, ignore.case = TRUE)] <- "Own infant"
  write.csv(data.frame(age = dh$Age, value = ph, source = srch,
                       soma_depth = depth_mm(dh), subject = as.character(dh$SubjectSerial),
                       stringsAsFactors = FALSE),
            file.path(outdir, sprintf("human_%s_allomcells.csv", f)), row.names = FALSE)

  dm <- readRDS(file.path(md, "mouse_core_bundle.rds"))$dat
  pm <- dm$var_name
  write.csv(data.frame(age = dm$Age, value = pm, source = NA_character_,
                       soma_depth = depth_mm(dm), subject = as.character(dm$SubjectSerial),
                       stringsAsFactors = FALSE),
            file.path(outdir, sprintf("mouse_%s_allomcells.csv", f)), row.names = FALSE)

  cat(sprintf("%-16s | human n=%d (infant=%d: BAR %d, own %d) age[%.2f,%.1f] value[%.3g,%.3g] | mouse n=%d value[%.3g,%.3g]\n",
      f, nrow(dh), sum(grepl("infant", srch, ignore.case = TRUE), na.rm = TRUE),
      sum(srch == "BAR infant"), sum(srch == "Own infant"),
      min(dh$Age, na.rm = TRUE), max(dh$Age, na.rm = TRUE),
      min(ph, na.rm = TRUE), max(ph, na.rm = TRUE),
      nrow(dm), min(pm, na.rm = TRUE), max(pm, na.rm = TRUE)))
}
cat("wrote", length(feats) * 2, "CSVs to", outdir, "\n")
