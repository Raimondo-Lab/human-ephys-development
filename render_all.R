# Renders the feature notebooks under features/ and moves the reports to reports/<species>/.
# Input: the data files in data/MANIFEST.csv (see data/README.md) and a restored renv
# library. Each notebook writes its models to models/<feature>/ and its tables to output/.
#   Rscript render_all.R [human | mouse | <feature> | stages]   (default: the feature notebooks;
#   stages: the three stage comparisons, which read clustering/results/)

args <- commandArgs(trailingOnly = TRUE)
root <- here::here()

# --- data present? ------------------------------------------------------------
manifest <- read.csv(file.path(root, "data", "MANIFEST.csv"), stringsAsFactors = FALSE)
missing  <- manifest$file[!file.exists(file.path(root, "data", manifest$file))]
if (length(missing)) {
  stop("Data files missing from data/: ", paste(missing, collapse = ", "),
       "\nSee data/README.md for how to obtain them.", call. = FALSE)
}
# Checksums: SHA-256 of each table with CRLF normalised to LF, and of other files (the
# brain-volume workbook) byte for byte; skipped where tools::sha256sum is not available.
if (exists("sha256sum", envir = asNamespace("tools"))) {
  sha256_data <- function(f) {
    if (!tolower(tools::file_ext(f)) %in% c("csv", "tsv", "txt")) return(unname(tools::sha256sum(f)))
    raw <- readBin(f, "raw", n = file.info(f)$size)
    raw <- raw[raw != as.raw(0x0d)]
    tmp <- tempfile(); on.exit(unlink(tmp))
    writeBin(raw, tmp)
    unname(tools::sha256sum(tmp))
  }
  for (i in seq_len(nrow(manifest))) {
    actual <- sha256_data(file.path(root, "data", manifest$file[i]))
    if (!identical(actual, manifest$sha256[i]))
      warning("data/", manifest$file[i], " does not match the checksum in MANIFEST.csv", call. = FALSE)
  }
}

# --- folders the notebooks write into ------------------------------------------
for (d in c("human_core_parameters", "human_core_parameters_mx",
            "human_infant_comparison", "loo", "mouse_core_parameters")) {
  dir.create(file.path(root, "output", d), recursive = TRUE, showWarnings = FALSE)
}
for (sp in c("human", "mouse"))
  dir.create(file.path(root, "reports", sp), recursive = TRUE, showWarnings = FALSE)

# --- render --------------------------------------------------------------------
qmds   <- Sys.glob(file.path(root, "features", "*", "*_analysis_*.qmd"))
stages <- basename(dirname(qmds)) %in% c("depth_age", "io_curves", "resonance")
species_of <- sub("_analysis_.*$", "", basename(qmds))
qmds <- if (!length(args)) {
  qmds[!stages]
} else if (args[[1]] == "stages") {
  qmds[stages]
} else if (args[[1]] %in% c("human", "mouse")) {
  qmds[!stages & species_of == args[[1]]]
} else {
  qmds[basename(dirname(qmds)) == args[[1]]]          # one feature folder, e.g. input_resistance
}
if (!length(qmds)) stop("No notebook matches '", args[[1]], "'.", call. = FALSE)
cat(sprintf("Rendering %d notebook(s)\n", length(qmds)))

failed <- character(0)
for (q in qmds) {
  stem    <- tools::file_path_sans_ext(basename(q))
  species <- sub("_analysis_.*$", "", stem)
  cat(">>>", stem, "\n")
  rc <- system2("quarto", c("render", shQuote(q)))
  html <- file.path(dirname(q), paste0(stem, ".html"))
  if (rc == 0 && file.exists(html)) {
    file.rename(html, file.path(root, "reports", species, paste0(stem, ".html")))
    files_dir <- file.path(dirname(q), paste0(stem, "_files"))
    if (dir.exists(files_dir)) unlink(files_dir, recursive = TRUE)
  } else {
    failed <- c(failed, stem)
    cat("!!! failed:", stem, "\n")
  }
}

cat(sprintf("\nDone: %d rendered, %d failed.\n", length(qmds) - length(failed), length(failed)))
if (length(failed)) {
  cat("Failed:", paste(failed, collapse = ", "), "\n")
  quit(save = "no", status = 1)
}
