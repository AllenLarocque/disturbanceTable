#' CBM disturbance types for disturbance table types
#'
#' Lookup from a disturbance table `type` and a 5 % severity bin to a CBM
#' disturbance type, used by [cbmDisturbanceTypeID()] and
#' [toCBMDisturbanceEvents()].
#'
#' Rows:
#' \describe{
#'   \item{`naturalMortality`}{5 to 95 %: "Generic N% mortality" (165 to 183);
#'     100 %: "Stand-replacing natural succession" (200; the database name has an
#'     en dash), as the database
#'     has no generic 100 % mortality type.}
#'   \item{`thinning`}{10 to 75 %: "N% commercial thinning"; 80 %: "75%
#'     commercial thinning" (194); 85 % and 90 %: "85% precommercial thinning"
#'     (197); 95 %: "97% clear-cut" (196); 100 %: "Clearcut harvesting without
#'     salvage" (204).}
#'   \item{`clearcut`}{100 %: "Clearcut harvesting without salvage" (204).}
#'   \item{`wildfire`}{100 %: "Wildfire" (1).}
#' }
#' The table is the single source of truth for the mapping: bins mapped to a
#' neighbouring CBM type appear as explicit rows.
#'
#' @section Known approximations:
#' * `thinning` bins with no CBM type of their own round down to the nearest
#'   thinning type: 80 % uses 75 % commercial thinning and 90 % uses 85 %
#'   precommercial thinning, so CBM removes slightly less than LandR there.
#' * CBM's "97% clear-cut" sits in the 95 % bin (`stepSeverity(0.97, 0.05)` is
#'   0.95): CBM removes 97 % where LandR removes 95 %.
#' * `wildfire` with severity of 0.975 or more rounds to 100 % and uses the
#'   stand-replacing "Wildfire" type, while LandR may leave up to 2.5 % of the
#'   cohort.
#'
#' Other types are mapped by [cbmDisturbanceTypeID()] before the lookup.
#'
#' @format A `data.table` with one row per `type` and `severityPct`:
#' \describe{
#'   \item{`type`}{character. Disturbance table type.}
#'   \item{`severityPct`}{integer. Severity bin in percent, 5 to 100 in steps
#'     of 5.}
#'   \item{`disturbance_type_id`}{integer. CBM disturbance type id.}
#'   \item{`name`}{character. CBM disturbance type name (locale en-CA).}
#' }
#' @source Table `disturbance_type_tr` (locale 1) of the CBM defaults database
#'   `cbm_defaults_v1.2.9300.391.db`, as used by `PredictiveEcology/CBM_defaults`:
#'   <https://raw.githubusercontent.com/cat-cfs/libcbm_py/main/libcbm/resources/cbm_defaults_db/cbm_defaults_v1.2.9300.391.db>.
#'   Built by `data-raw/cbmTypeLookup.R` in the package source repository.
"cbmTypeLookup"

# Types without a CBM type of their own, mapped to another type at the same
# severity. Partial wildfire (severity below 1) is handled in .cbmLookupType().
.cbmTypeAlias <- c(insect = "naturalMortality", MPB = "naturalMortality",
                   budworm = "naturalMortality")

# Lookup type after aliasing; wildfire below 100 % becomes natural mortality.
.cbmLookupType <- function(type, severityPct) {
  lt <- type
  al <- type %in% names(.cbmTypeAlias)
  lt[al] <- .cbmTypeAlias[type[al]]
  pw <- !is.na(type) & type == "wildfire" & !is.na(severityPct) & severityPct < 100L
  lt[pw] <- "naturalMortality"
  lt
}

# Row of cbmTypeLookup (NA if none) for each type and severity, no warning.
.cbmLookupRow <- function(type, severity) {
  pct <- as.integer(round(stepSeverity(severity, 0.05) * 100))
  lk <- disturbanceTable::cbmTypeLookup
  match(paste(.cbmLookupType(type, pct), pct), paste(lk$type, lk$severityPct))
}

.warnNoCBMType <- function(type, severity, what = "value(s)") {
  combos <- unique(paste0(type, " at severity ", round(severity, 4)))
  shown <- utils::head(combos, 5L)
  warning(length(type), " ", what, " with no CBM type: ", paste(shown, collapse = ", "),
          if (length(combos) > length(shown)) ", ...", call. = FALSE)
}

#' CBM disturbance type id for a type and a severity
#'
#' Severity is rounded to 5 % bins with `stepSeverity(severity, 0.05)` and the
#' bin is looked up in [cbmTypeLookup]. `insect`, `MPB`, `budworm` and partial
#' `wildfire` (severity below 100 % after rounding) use the `naturalMortality`
#' type at the same severity; CBM has no partial-fire type, so partial fire is
#' recorded as mortality without combustion.
#'
#' Bins with a CBM type (see [cbmTypeLookup]): `naturalMortality` 5 to
#' 100 %; `thinning` 10 to 100 %; `clearcut` 100 %; `wildfire` 100 %. Other
#' bins (`thinning` 5 %, `clearcut` below 100 %, a severity that rounds to
#' 0 %), types without a mapping (for example `rootRot`) and `NA` give `NA`
#' with a warning.
#'
#' @section Known approximations:
#' * `thinning` 80 % and 90 % round down to the nearest thinning type (75 %
#'   commercial thinning, 85 % precommercial thinning), so CBM removes slightly
#'   less than LandR there.
#' * `thinning` 95 % is CBM's "97% clear-cut".
#' * `wildfire` at 0.975 or more rounds to 100 %, the stand-replacing
#'   "Wildfire" type; below that, partial fire is natural mortality.
#' * `naturalMortality` 100 % is "Stand-replacing natural succession" (200).
#'   So are insects, and fire that combines to 100 % in
#'   [toCBMDisturbanceEvents()], when the selected type (the row with the
#'   largest `removedB`) resolves to `naturalMortality`; if the selected type
#'   is `wildfire`, the 100 % bin is "Wildfire" (1).
#'
#' @param type Character vector of disturbance table types.
#' @param severity Numeric vector of severities in `[0, 1]`; other non-missing
#'   values are an error. `type` and `severity` are recycled to a common length; one of them must
#'   have length 1 if their lengths differ.
#' @return An integer vector of CBM `disturbance_type_id`s.
#' @examples
#' cbmDisturbanceTypeID(c("thinning", "naturalMortality", "wildfire"), c(0.3, 0.3, 1))
#' @export
cbmDisturbanceTypeID <- function(type, severity) {
  if (!is.character(type) && !(is.logical(type) && all(is.na(type))))
    stop("type must be a character vector", call. = FALSE)
  if (!is.numeric(severity) && !(is.logical(severity) && all(is.na(severity))))
    stop("severity must be a numeric vector", call. = FALSE)
  n <- max(length(type), length(severity))
  if (min(length(type), length(severity)) == 0L) n <- 0L
  if (n > 0L && !all(c(length(type), length(severity)) %in% c(1L, n)))
    stop("type and severity must have the same length, or length 1", call. = FALSE)
  type <- rep_len(as.character(type), n)
  severity <- rep_len(as.numeric(severity), n)
  .stopBad("severity must be in [0, 1]", !is.na(severity) & (severity < 0 | severity > 1))
  i <- .cbmLookupRow(type, severity)
  if (anyNA(i)) .warnNoCBMType(type[is.na(i)], severity[is.na(i)])
  disturbanceTable::cbmTypeLookup$disturbance_type_id[i]
}

.cbmEventColumns <- c("year", "pixelIndex", "speciesCode", "age",
                      "disturbance_type_id", "disturbance_order", "name")

#' CBM disturbance events from applied disturbance rows
#'
#' Turns applied rows of a disturbance table into the disturbance event table
#' that CBM modules read (for example `PredictiveEcology/CBM_core` through
#' `LandRCBM_split3pools`). Planned rows are never sent to CBM.
#'
#' Steps:
#' 1. Rows are collapsed to one per `year`, `pixelIndex`, `speciesCode` and
#'    `age`: the severity is [combineSeverity()] of the rows' severities and the
#'    type is that of the row with the largest `removedB` (the first such row
#'    on ties).
#' 2. The CBM type comes from [cbmDisturbanceTypeID()] on the collapsed type
#'    and severity. Rows with no CBM type are dropped, with one warning giving
#'    their number; `NA` ids are never emitted.
#' 3. Rows are sorted by `year`, `pixelIndex`, `speciesCode` and `age`
#'    (ascending, `NA` last), and `disturbance_order` counts `startOrder`,
#'    `startOrder + 1`, ... in that order within each `pixelIndex` and `year`.
#'
#' @section Precondition:
#' The output keeps one row per cohort. In the current
#' `PredictiveEcology/LandRCBM_split3pools` path, disturbed cohorts in a pixel
#' share one growth-curve classifier, so each partial (non-stand-replacing)
#' row would apply to all of them. The output is therefore correct for that
#' path only when each pixel and year has at most one partial row. When any
#' pixel and year has more than one, one warning gives how many pixel-years
#' are affected; the rows are still returned.
#'
#' @param applied An applied disturbance table (see
#'   [validateDisturbanceTable()]); every row must have `stage == "applied"`.
#' @param startOrder Single non-negative whole number: the first
#'   `disturbance_order` in each pixel and year, for example to place these
#'   events after others already in that pixel.
#' @return A `data.table` with exactly the columns `year`, `pixelIndex`,
#'   `speciesCode`, `age`, `disturbance_type_id`, `disturbance_order` (integer
#'   except `speciesCode`) and `name` (character, the CBM type name). Zero rows
#'   in give zero rows out, with the same columns.
#' @examples
#' ap <- data.table::data.table(year = 1L, pixelIndex = c(9L, 9L),
#'   speciesCode = "Pinu_con", ageMin = NA_integer_, ageMax = NA_integer_,
#'   severity = 0.3, severityBasis = "biomass",
#'   type = c("naturalMortality", "thinning"), source = "example",
#'   stage = "applied", prescription = NA_character_, age = 100L,
#'   removedB = c(2700, 1890))
#' toCBMDisturbanceEvents(ap)
#' @export
toCBMDisturbanceEvents <- function(applied, startOrder = 0L) {
  if (!is.numeric(startOrder) || length(startOrder) != 1L || is.na(startOrder) ||
      startOrder < 0 || startOrder != round(startOrder) ||
      startOrder > .Machine$integer.max)
    stop("startOrder must be a single non-negative whole number", call. = FALSE)
  startOrder <- as.integer(startOrder)
  ap <- validateDisturbanceTable(applied, "applied")
  .stopBad('toCBMDisturbanceEvents() takes only rows with stage "applied"',
           ap$stage != "applied")

  ev <- ap[, list(.sev = combineSeverity(severity), .type = type[which.max(removedB)]),
           by = c("year", "pixelIndex", "speciesCode", "age")]
  i <- .cbmLookupRow(ev$.type, ev$.sev)
  if (anyNA(i)) {
    .warnNoCBMType(ev$.type[is.na(i)], ev$.sev[is.na(i)],
                   "collapsed row(s) dropped,")
  }
  lk <- disturbanceTable::cbmTypeLookup
  ev[, `:=`(disturbance_type_id = lk$disturbance_type_id[i], name = lk$name[i])]
  ev <- ev[!is.na(i)]
  data.table::setorderv(ev, c("year", "pixelIndex", "speciesCode", "age"), na.last = TRUE)
  if (nrow(ev)) {
    maxN <- max(ev[, .N, by = c("year", "pixelIndex")]$N)
    if (startOrder + (maxN - 1) > .Machine$integer.max)
      stop("disturbance_order would exceed the integer range: startOrder + ", maxN - 1L,
           " events in one pixel and year is more than .Machine$integer.max", call. = FALSE)
  }
  ev[, disturbance_order := startOrder + (seq_len(.N) - 1L), by = c("year", "pixelIndex")]
  # pixel-years with more than one partial (below 100 %) row
  partial <- round(stepSeverity(ev$.sev, 0.05) * 100) < 100
  if (any(partial)) {
    nPart <- ev[partial, list(.n = .N), by = c("year", "pixelIndex")]
    nMulti <- sum(nPart$.n > 1L)
    if (nMulti > 0L)
      warning(nMulti, " pixel-year(s) have more than one partial (non-stand-replacing) ",
              "CBM row. In the current PredictiveEcology/LandRCBM_split3pools path, ",
              "disturbed cohorts in a pixel share one growth-curve classifier, so each ",
              "of these rows would apply to all of them.", call. = FALSE)
  }
  ev[, .cbmEventColumns, with = FALSE]
}
