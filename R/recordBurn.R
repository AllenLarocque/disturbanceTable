#' Record this year's burned cells as applied fire rows
#'
#' Turns a fire module's burn map into applied rows of the disturbance table,
#' so that modules reading applied rows (for example a harvest planner that
#' skips cells disturbed since its plan) see the fire. It records only: it
#' does not change `cohortData` or `pixelGroupMap`. The fire's effects on the
#' cohorts are left to the fire-effects step (for example
#' `LandR::FireDisturbance()`), so call `recordBurn()` before that step, while
#' `cohortData` still holds the cohorts that burn.
#'
#' A cell is burned if its `rstCurrentBurn` value is above 0. `NA` and 0 are
#' not burned, so both the scfm convention (1 burned, 0 flammable and
#' unburned, `NA` not flammable) and the fireSense one (1 burned, `NA`
#' elsewhere, all `NA` in a year without fire) work.
#'
#' Each cohort on a burned cell gives one applied row: `year` is
#' `currentTime`, `speciesCode` and `age` are the cohort's, `severity` is 1,
#' `severityBasis` `"biomass"`, `removedB` the cohort's `B`, `ageMin`,
#' `ageMax` and `prescription` `NA`, and `type` and `source` as given. A
#' burned cell with no cohorts (pixel group 0, or a pixel group with no
#' `cohortData` rows) gives one row with `speciesCode` and `age` `NA` and
#' `removedB` 0, so every burned cell on the landscape appears in the table.
#' Burned cells whose pixel group is `NA` (off the landscape) give no row.
#'
#' @param cohortData A `data.table` (or `data.frame`) with at least the columns
#'   `pixelGroup`, `speciesCode`, `age` and `B`.
#' @param pixelGroupMap A single-layer `SpatRaster` of pixel groups.
#' @param rstCurrentBurn A single-layer `SpatRaster` on the grid of
#'   `pixelGroupMap` (same extent, resolution and crs); values above 0 are
#'   burned this year.
#' @param currentTime The simulation year (a whole number).
#' @param appliedDisturbances `NULL` or a table of applied rows (see
#'   [disturbanceTableColumns()]) to append the fire rows to.
#' @param type,source Values of the `type` and `source` columns of the fire
#'   rows. `source` is usually the fire module's name.
#' @return `appliedDisturbances` (or a new applied table when `NULL`) with
#'   the fire rows appended (other columns it has are kept, `NA` in the fire
#'   rows), validated with [validateDisturbanceTable()].
#'   Unchanged, apart from validation, in a year without burned cells.
#' @examples
#' pixelGroupMap <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 1L, 2L, 0L))
#' cohortData <- data.table::data.table(pixelGroup = c(1L, 2L),
#'   speciesCode = "Pinu_con", age = c(60L, 100L), B = c(6000L, 9000L))
#' burn <- terra::rast(pixelGroupMap, vals = c(1, NA, 1, 1))
#' recordBurn(cohortData, pixelGroupMap, burn, currentTime = 2025)
#' @export
recordBurn <- function(cohortData, pixelGroupMap, rstCurrentBurn, currentTime,
                       appliedDisturbances = NULL, type = "wildfire", source = "fire") {
  if (!inherits(pixelGroupMap, "SpatRaster") || terra::nlyr(pixelGroupMap) != 1L)
    stop("pixelGroupMap must be a single-layer SpatRaster", call. = FALSE)
  if (!inherits(rstCurrentBurn, "SpatRaster") || terra::nlyr(rstCurrentBurn) != 1L)
    stop("rstCurrentBurn must be a single-layer SpatRaster", call. = FALSE)
  if (!terra::compareGeom(pixelGroupMap, rstCurrentBurn, stopOnError = FALSE))
    stop("rstCurrentBurn must be on the grid of pixelGroupMap (extent, resolution and crs)",
         call. = FALSE)
  if (length(currentTime) != 1L || !is.numeric(currentTime) || !is.finite(currentTime) ||
      currentTime != round(currentTime))
    stop("currentTime must be a single whole number", call. = FALSE)
  for (a in c("type", "source"))
    if (length(get(a)) != 1L || !is.character(get(a)) || is.na(get(a)))
      stop(a, " must be a single character string", call. = FALSE)
  if (!is.data.frame(cohortData))
    stop("cohortData must be a data.frame or data.table", call. = FALSE)
  miss <- setdiff(c("pixelGroup", "speciesCode", "age", "B"), names(cohortData))
  if (length(miss))
    stop("cohortData is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)

  if (is.null(appliedDisturbances)) appliedDisturbances <- newDisturbanceTable("applied")
  appliedDisturbances <- validateDisturbanceTable(appliedDisturbances, "applied")

  burnVals <- terra::values(rstCurrentBurn, mat = FALSE)
  cells <- which(!is.na(burnVals) & burnVals > 0)
  pg <- terra::values(pixelGroupMap, mat = FALSE)[cells]
  onLandscape <- !is.na(pg)
  cells <- cells[onLandscape]
  pg <- pg[onLandscape]
  if (!length(cells)) return(appliedDisturbances)

  cd <- data.table::as.data.table(cohortData)[, c("pixelGroup", "speciesCode", "age", "B")]
  burned <- data.table::data.table(pixelIndex = as.integer(cells), pixelGroup = pg)
  hit <- cd[burned, on = "pixelGroup", allow.cartesian = TRUE, nomatch = NULL]
  empty <- burned[!pixelIndex %in% hit$pixelIndex]
  year <- as.integer(currentTime)

  rows <- rbind(
    data.table::data.table(pixelIndex = hit$pixelIndex, speciesCode = as.character(hit$speciesCode),
                           age = as.integer(hit$age), removedB = as.numeric(hit$B)),
    data.table::data.table(pixelIndex = empty$pixelIndex, speciesCode = NA_character_,
                           age = NA_integer_, removedB = 0))
  data.table::setorderv(rows, c("pixelIndex", "speciesCode", "age"), na.last = TRUE)
  rows[, `:=`(year = year, ageMin = NA_integer_, ageMax = NA_integer_, severity = 1,
              severityBasis = "biomass", type = type, source = source, stage = "applied",
              prescription = NA_character_)]
  data.table::setcolorder(rows, names(disturbanceTableColumns("applied")))
  validateDisturbanceTable(rbind(appliedDisturbances, rows, fill = TRUE), "applied")
}
