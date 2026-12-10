# Supplementary Table 2 (dataset composition): cells and subjects per dataset and source, with age ranges
# (human years, mouse postnatal days) and totals that count each cell and subject once.
# Inputs: the human and mouse datasets in data/ and the Patch-seq reference cells of
# clustering/patchseq/results/patchseq_projection_uncapped.csv. Output: output/tables/table_s2_datasets.csv.
#   Rscript scripts/table_s2_datasets.R      (from the repository root)

OUT <- "output/tables/table_s2_datasets.csv"
rd  <- function(f) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")

core <- rd("data/Human_core_dataset.csv")
inf  <- rd("data/Human_additional_infant.csv")
fr   <- rd("data/Human_frontal_dataset.csv")
ps   <- rd("data/Human_patchseq_dataset.csv")
proj <- rd("clustering/patchseq/results/patchseq_projection_uncapped.csv")
ps   <- ps[ps$CellSerial %in% proj$CellSerial, ]
stopifnot(nrow(ps) == nrow(proj))

mcore <- rd("data/Mouse_core_dataset.csv")
mfr   <- rd("data/mouse_frontal_cortex_dataset.csv")
vis   <- rd("data/mouse_visual_cortex_dataset.csv")

# The auditory cells: from their file where it is present, which must agree with
# data/mouse_auditory_cortex_counts.csv; otherwise one placeholder row per cell that
# gives the counted cells, animals and age range.
aud_n <- rd("data/mouse_auditory_cortex_counts.csv")
if (file.exists("data/mouse_auditory_cortex_dataset.csv")) {
  aud <- rd("data/mouse_auditory_cortex_dataset.csv")
  stopifnot(length(unique(aud$CellSerial)) == aud_n$cells,
            length(unique(aud$Subject)) == aud_n$subjects,
            min(aud$Age, na.rm = TRUE) == aud_n$age_min,
            max(aud$Age, na.rm = TRUE) == aud_n$age_max)
} else {
  aud <- data.frame(CellSerial = sprintf("aud_cell_%03d", seq_len(aud_n$cells)),
                    Subject = rep_len(seq_len(aud_n$subjects), aud_n$cells),
                    Age = rep_len(c(aud_n$age_min, aud_n$age_max), aud_n$cells))
}

row <- function(species, group, dataset, source, cell, subj, age, source_data, presented) {
  data.frame(species = species, group = group, dataset = dataset, source = source,
             cells = length(unique(cell)), subjects = length(unique(subj)),
             age_min = min(age, na.rm = TRUE), age_max = max(age, na.rm = TRUE),
             source_data = source_data, presented = presented, stringsAsFactors = FALSE)
}
# Dataset codes: CORE this study, BAR Barzo et al., AIB Allen Cell Types Database, KRN Kroon et al.
by_ds <- function(d, code) d[d$Dataset == code, , drop = FALSE]

tab <- rbind(
  row("Human", "Core", "Temporal cortex", "This study", core$CellSerial, core$SubjectSerial, core$Age,
      "Raw recordings", "Throughout"),
  row("Human", "Additional", "Infant extension", "All", inf$CellSerial, inf$SubjectSerial, inf$Age,
      "Raw recordings", "Extended Data Fig. 4d–h"),
  row("Human", "Additional", "Infant extension", "Barzo et al.", by_ds(inf, "BAR")$CellSerial,
      by_ds(inf, "BAR")$SubjectSerial, by_ds(inf, "BAR")$Age, "Raw recordings", "Extended Data Fig. 4d–h"),
  row("Human", "Additional", "Infant extension", "This study", by_ds(inf, "CORE")$CellSerial,
      by_ds(inf, "CORE")$SubjectSerial, by_ds(inf, "CORE")$Age, "Raw recordings", "Extended Data Fig. 4d–h"),
  row("Human", "Additional", "Frontal cortex", "All", fr$CellSerial, fr$SubjectSerial, fr$Age,
      "Raw recordings", "Extended Data Fig. 10d, SHERPA"),
  row("Human", "Additional", "Frontal cortex", "Barzo et al.", by_ds(fr, "BAR")$CellSerial,
      by_ds(fr, "BAR")$SubjectSerial, by_ds(fr, "BAR")$Age, "Raw recordings", "Extended Data Fig. 10d, SHERPA"),
  row("Human", "Additional", "Frontal cortex", "This study", by_ds(fr, "CORE")$CellSerial,
      by_ds(fr, "CORE")$SubjectSerial, by_ds(fr, "CORE")$Age, "Raw recordings", "Extended Data Fig. 10d, SHERPA"),
  row("Human", "Additional", "Frontal cortex", "Allen Cell Types Database", by_ds(fr, "AIB")$CellSerial,
      by_ds(fr, "AIB")$SubjectSerial, by_ds(fr, "AIB")$Age, "Raw recordings", "Extended Data Fig. 10d, SHERPA"),
  row("Human", "Additional", "Patch-seq reference (temporal cortex)", "Berg et al.", ps$CellSerial,
      ps$SubjectSerial, ps$Age, "Raw recordings", "Fig. 3j,k, Extended Data Fig. 7e,f, Supplementary Fig. 5"),
  row("Human", "Total", "All datasets (each cell and subject once)", "All",
      c(core$CellSerial, inf$CellSerial, fr$CellSerial, ps$CellSerial),
      c(core$SubjectSerial, inf$SubjectSerial, fr$SubjectSerial, ps$SubjectSerial),
      c(core$Age, inf$Age, fr$Age, ps$Age), "", ""),
  row("Human", "Total", "Recorded in this study", "This study",
      c(core$CellSerial, by_ds(inf, "CORE")$CellSerial, by_ds(fr, "CORE")$CellSerial),
      c(core$SubjectSerial, by_ds(inf, "CORE")$SubjectSerial, by_ds(fr, "CORE")$SubjectSerial),
      c(core$Age, by_ds(inf, "CORE")$Age, by_ds(fr, "CORE")$Age), "", ""),
  row("Mouse", "Core", "Temporal association cortex", "This study", mcore$CellSerial,
      mcore$SubjectSerial, mcore$Age, "Raw recordings", "Throughout"),
  row("Mouse", "Additional", "Frontal cortex", "All", mfr$CellID, mfr$Subject, mfr$Age,
      "Raw recordings", "SHERPA"),
  row("Mouse", "Additional", "Frontal cortex", "Kroon et al.", by_ds(mfr, "KRN")$CellID,
      by_ds(mfr, "KRN")$Subject, by_ds(mfr, "KRN")$Age, "Raw recordings", "SHERPA"),
  row("Mouse", "Additional", "Frontal cortex", "This study", by_ds(mfr, "CORE")$CellID,
      by_ds(mfr, "CORE")$Subject, by_ds(mfr, "CORE")$Age, "Raw recordings", "SHERPA"),
  row("Mouse", "Additional", "Auditory cortex", "Oswald and Reyes", aud$CellSerial, aud$Subject,
      aud$Age, "Cell-level values", "SHERPA"),
  row("Mouse", "Additional", "Visual cortex", "Ciganok-Hueckels et al.", vis$CellID, vis$Subject,
      vis$Age, "Raw recordings", "SHERPA"),
  row("Mouse", "Total", "All datasets (each cell and subject once)", "All",
      c(mcore$CellSerial, mfr$CellID, aud$CellSerial, vis$CellID),
      c(mcore$SubjectSerial, mfr$Subject, paste0("aud_", aud$Subject), paste0("vis_", vis$Subject)),
      c(mcore$Age, mfr$Age, aud$Age, vis$Age), "", ""),
  row("Mouse", "Total", "Recorded in this study", "This study",
      c(mcore$CellSerial, by_ds(mfr, "CORE")$CellID),
      c(mcore$SubjectSerial, by_ds(mfr, "CORE")$Subject),
      c(mcore$Age, by_ds(mfr, "CORE")$Age), "", ""))

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
write.csv(tab, OUT, row.names = FALSE)
print(tab[, c("species", "dataset", "source", "cells", "subjects", "age_min", "age_max")], row.names = FALSE)
