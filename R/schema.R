#' Columns of the disturbance table
#'
#' The disturbance table is one `data.table` holding two kinds of row. Planned
#' rows are rules written by planners and adapters. Applied rows are written
#' only by the apply step, so the record cannot drift from what happened.
#' Applied rows are one per cohort hit (pixel, species and age).
#'
#' Columns of both stages:
#' \describe{
#'   \item{`year`}{integer. Simulation year.}
#'   \item{`pixelIndex`}{integer. Pixel.}
#'   \item{`speciesCode`}{character. Species affected; `NA` means all.}
#'   \item{`ageMin`, `ageMax`}{integer. Age window; `NA` means no limit.}
#'   \item{`severity`}{numeric in 0 to 1. Amount removed, measured as
#'     `severityBasis` says; 1 is the whole cohort or the whole area. Stored
#'     continuous; rounding belongs to the apply step. In applied rows it is
#'     the effective fraction removed from that cohort, which is 1 when the
#'     minimum-biomass rule removes the cohort.}
#'   \item{`severityBasis`}{character, `"biomass"` or `"area"`. `"biomass"`:
#'     fraction of live aboveground biomass removed from each matching cohort
#'     (or from the stand, for models without cohorts).
#'     `"area"`: share of the pixel's (or stand's) area treated, converted by the apply step
#'     to cohort effects (default: the same fraction removed from each matching
#'     cohort).}
#'   \item{`type`}{character. Open vocabulary, for example `"wildfire"`,
#'     `"clearcut"`, `"thinning"`, `"MPB"`, `"budworm"`.}
#'   \item{`source`}{character. Module that wrote the row.}
#'   \item{`stage`}{character, `"planned"` or `"applied"`.}
#'   \item{`prescription`}{character. Id of a row of the `regenPrescriptions`
#'     table; `NA` means natural regeneration.}
#' }
#'
#' Additional columns of the `"applied"` stage:
#' \describe{
#'   \item{`age`}{integer. The cohort actually hit (age before growth);
#'     `NA` in rows from models without cohorts.}
#'   \item{`removedB`}{numeric. Biomass removed, g/m2.}
#' }
#'
#' @param stage `"planned"` or `"applied"`.
#' @return `disturbanceTableColumns()`: a named character vector; names are the
#'   column names and values the column classes. `newDisturbanceTable()`: a
#'   zero-row `data.table` with those columns and classes.
#' @examples
#' disturbanceTableColumns("planned")
#' newDisturbanceTable("applied")
#' @export
disturbanceTableColumns <- function(stage = c("planned", "applied")) {
  stage <- match.arg(stage)
  cols <- c(year = "integer", pixelIndex = "integer", speciesCode = "character",
            ageMin = "integer", ageMax = "integer", severity = "numeric",
            severityBasis = "character", type = "character", source = "character",
            stage = "character", prescription = "character")
  if (stage == "applied") cols <- c(cols, age = "integer", removedB = "numeric")
  cols
}

#' @rdname disturbanceTableColumns
#' @export
newDisturbanceTable <- function(stage = c("planned", "applied")) {
  cols <- disturbanceTableColumns(stage)
  data.table::as.data.table(lapply(cols, function(cl) vector(cl, 0L)))
}
