# The epilepsy etiology groups of the Methods, as a map from the Etiology code to
# EtiologyGrp: Developmental (FCD, HME, NDD), hippocampal sclerosis
# (MTS, level "Acquired_temporal"), Structural (SVM, coded "MSL", and LGT) and
# Other_Unknown (non-lesional or unavailable: UNK, missing).

etiology_group_map <- c(
  FCD = "Developmental",
  HME = "Developmental",
  NDD = "Developmental",
  MTS = "Acquired_temporal",
  MSL = "Structural",
  LGT = "Structural",
  UNK = "Other_Unknown"
)

# Returns `dat` with EtiologyGrp recomputed from Etiology. Rows with a missing Etiology keep
# their EtiologyGrp (Other_Unknown); a code not in the map stops the run.
recode_etiology_group <- function(dat, label = "") {
  if (!all(c("Etiology", "EtiologyGrp") %in% names(dat))) return(dat)
  code    <- as.character(dat$Etiology)
  code[code %in% c("", "NA")] <- NA  # the workbook stores unavailable etiology as the text "NA"
  unknown <- setdiff(unique(code[!is.na(code)]), names(etiology_group_map))
  if (length(unknown) > 0) {
    stop("recode_etiology_group: Etiology code(s) not in etiology_group_map: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  old <- as.character(dat$EtiologyGrp)
  new <- ifelse(is.na(code), old, unname(etiology_group_map[code]))
  changed <- !is.na(new) & (is.na(old) | new != old)
  if (any(changed)) {
    tab <- table(paste(code[changed], ":", old[changed], "->", new[changed]))
    message(sprintf("EtiologyGrp recoded%s: %s", if (nzchar(label)) paste0(" in ", label) else "",
                    paste(sprintf("%s (%d rows)", names(tab), as.integer(tab)), collapse = "; ")))
  }
  dat$EtiologyGrp <- new
  dat
}
