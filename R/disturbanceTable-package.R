#' @keywords internal
"_PACKAGE"

#' @import data.table
NULL

# Columns used with data.table non-standard evaluation.
utils::globalVariables(c(
  ".", ".age", ".amax", ".amin", ".B0", ".Bafter", ".Bbefore", ".cid", ".dtCid", ".dtPix",
  ".eid", ".kill", ".N", ".pg", ".pix", ".rank", ".removed", ".s", ".sev", ".sp", ".spc", ".type",
  "ageMax", "ageMin", "disturbance_order", "pixelGroup", "pixelIndex", "removedB", "severity",
  "speciesCode", "type"
))
