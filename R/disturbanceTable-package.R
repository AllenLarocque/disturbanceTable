#' @keywords internal
"_PACKAGE"

#' @import data.table
NULL

# Columns used with data.table non-standard evaluation.
utils::globalVariables(c(
  ".", ".age", ".amax", ".amin", ".B0", ".Bafter", ".Bbefore", ".cid", ".dtCid", ".dtPix",
  ".eid", ".kill", ".pg", ".pix", ".rank", ".removed", ".s", ".sp", ".spc",
  "ageMax", "ageMin", "pixelGroup", "pixelIndex", "severity", "speciesCode"
))
