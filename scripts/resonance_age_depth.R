# Resonance frequency, 3 dB cutoff frequency and impedance against age and soma depth (Extended
# Data Fig. 8e-g): Spearman rho (P by t approximation) and a least-squares line per feature and
# covariate. Inputs: data/Human_core_dataset.csv (per-cell medians over recordings) and
# data/Human_resonance_impedance.csv. Output: output/human_resonance/resonance_age_depth_fits.csv.
#   Rscript scripts/resonance_age_depth.R      (from the repository root)

RES_FLOOR <- 0.54   # Hz, the protocol's lowest frequency bins (0.500 to 0.536 Hz; 0.50 to 0.54 at 2 decimals): values at or below it are left out
OUTFILE   <- "output/human_resonance/resonance_age_depth_fits.csv"

core <- read.csv("data/Human_core_dataset.csv", stringsAsFactors = FALSE)
imp  <- read.csv("data/Human_resonance_impedance.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(core$CellSerial), !anyDuplicated(imp$CellSerial),
          all(imp$CellSerial %in% core$CellSerial))
d <- merge(core[, c("CellSerial", "Age", "SomaDepth", "Resonance", "Cutoff")],
           imp[, c("CellSerial", "Impedance")], by = "CellSerial", all.x = TRUE)
d$Resonance[!is.na(d$Resonance) & d$Resonance <= RES_FLOOR] <- NA

fit_one <- function(feature, covariate) {
  x <- d[[covariate]]; y <- d[[feature]]
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  sp <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  lf <- lm(y ~ x)
  data.frame(feature = feature, covariate = covariate, n = length(x),
             spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
             slope = unname(coef(lf)[2]), intercept = unname(coef(lf)[1]),
             r_squared = summary(lf)$r.squared)
}

res <- do.call(rbind, lapply(c("Resonance", "Cutoff", "Impedance"), function(f)
  do.call(rbind, lapply(c("Age", "SomaDepth"), function(cv) fit_one(f, cv)))))
res$note <- ifelse(res$feature == "Resonance",
                   sprintf("cells with resonance at or below %.2f Hz excluded", RES_FLOOR), "")

num <- c("spearman_rho", "spearman_p", "slope", "intercept", "r_squared")
res[num] <- lapply(res[num], signif, 6)
dir.create(dirname(OUTFILE), recursive = TRUE, showWarnings = FALSE)
write.csv(res, OUTFILE, row.names = FALSE)
print(res, row.names = FALSE)
