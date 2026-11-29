# First offending row (1-based) of a logical vector, or NA if none.
.firstBad <- function(bad) {
  w <- which(bad)
  if (length(w)) w[1L] else NA_integer_
}

.stopBad <- function(what, bad) {
  i <- .firstBad(bad)
  if (!is.na(i)) stop(what, "; first bad value at row ", i, call. = FALSE)
  invisible(NULL)
}

# Duplicated column names make a column ambiguous (dt[[nm]] reads the first).
.stopDupColumns <- function(x) {
  dup <- unique(names(x)[duplicated(names(x))])
  if (length(dup))
    stop("duplicated column name(s): ", paste(dup, collapse = ", "), call. = FALSE)
  invisible(NULL)
}

.checkClass <- function(x, cl, nm) {
  if (is.logical(x) && all(is.na(x)) && cl %in% c("integer", "numeric", "character")) {
    r <- vector(cl, length(x))
    is.na(r) <- seq_along(r)
    return(r)
  }
  if (cl == "integer") {
    if (is.integer(x)) return(x)
    if (is.numeric(x)) {
      .stopBad(paste0(nm, " must be whole numbers within the integer range"),
               !is.na(x) & (!is.finite(x) | x != round(x) |
                              abs(x) > .Machine$integer.max))
      return(as.integer(x))
    }
  } else if (cl == "numeric") {
    if (is.numeric(x)) return(x)
  } else if (cl == "character") {
    if (is.character(x)) return(x)
  } else if (inherits(x, cl)) {
    return(x)
  }
  stop(nm, " must be of class ", cl, ", not ", class(x)[1L], call. = FALSE)
}

#' Validate a disturbance table
#'
#' Checks that the required columns for `stage` exist (see
#' [disturbanceTableColumns()]), coerces integer-valued numeric columns to
#' integer, and checks the values. Column names must be unique. `year` must
#' not be `NA`, and `pixelIndex` must be a positive whole number, not `NA`
#' (the upper bound is checked against the raster when events are applied).
#' `NA` in `speciesCode`, `ageMin` and `ageMax` means "all". Errors name the
#' column and the first offending row.
#'
#' @param dt A `data.frame` or `data.table`. Columns that are entirely bare
#'   `NA` (logical) are taken as `NA` of the schema class.
#' @param stage `"planned"` or `"applied"`; chooses the required columns.
#' @return `dt` invisibly, with integer columns coerced. The caller's table is
#'   not modified; a copy is returned. Stops with an informative message on the
#'   first problem found.
#' @examples
#' validateDisturbanceTable(newDisturbanceTable("planned"))
#' @export
validateDisturbanceTable <- function(dt, stage = c("planned", "applied")) {
  stage <- match.arg(stage)
  cols <- disturbanceTableColumns(stage)
  if (!is.data.frame(dt)) stop("dt must be a data.frame or data.table", call. = FALSE)
  .stopDupColumns(dt)
  miss <- setdiff(names(cols), names(dt))
  if (length(miss))
    stop("missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  dt <- data.table::copy(data.table::as.data.table(dt))
  for (nm in names(cols)) {
    v <- .checkClass(dt[[nm]], cols[[nm]], nm)
    if (!identical(v, dt[[nm]])) data.table::set(dt, j = nm, value = v)
  }
  .stopBad("year must not be NA", is.na(dt$year))
  .stopBad("pixelIndex must be a positive whole number and not NA",
           is.na(dt$pixelIndex) | dt$pixelIndex < 1L)
  s <- dt$severity
  .stopBad("severity must be in [0, 1]", is.na(s) | s < 0 | s > 1)
  .stopBad('severityBasis must be "biomass" or "area"',
           is.na(dt$severityBasis) | !dt$severityBasis %in% c("biomass", "area"))
  .stopBad("ageMin must be <= ageMax (ageMin and ageMax)",
           !is.na(dt$ageMin) & !is.na(dt$ageMax) & dt$ageMin > dt$ageMax)
  .stopBad('stage must be "planned" or "applied"',
           is.na(dt$stage) | !dt$stage %in% c("planned", "applied"))
  if (stage == "applied")
    .stopBad("removedB must be >= 0 and not NA",
             is.na(dt$removedB) | dt$removedB < 0)
  invisible(dt)
}

#' Columns and validation of the regeneration prescriptions table
#'
#' `regenPrescriptions` has one row per prescription: what regenerates after a
#' disturbance. The `prescription` column of the disturbance table refers to it.
#' Model-specific columns (for example `provenance_LandR`, `curveID_WS3`) are
#' allowed in addition.
#'
#' Rules: column names are unique; `prescription` values are non-missing and unique; a row with `prescription == "natural"` must exist; `regenDelay` is a
#' non-negative whole number; each `speciesMix` element is either empty
#' (`numeric(0)`, natural regeneration) or a named numeric vector of shares
#' that are non-negative and sum to 1 (tolerance 1e-6).
#'
#' @param rp A `data.frame` or `data.table` of prescriptions.
#' @return `regenPrescriptionsColumns()`: named character vector of required
#'   column classes. `validateRegenPrescriptions()`: `rp` invisibly (a copy
#'   with `regenDelay` coerced to integer), or an error.
#' @examples
#' regenPrescriptionsColumns()
#' rp <- data.table::data.table(prescription = c("natural", "plant"),
#'   speciesMix = list(numeric(0), c(Pinu_con = 1)), regenDelay = c(0L, 1L))
#' validateRegenPrescriptions(rp)
#' @export
regenPrescriptionsColumns <- function() {
  c(prescription = "character", speciesMix = "list", regenDelay = "integer")
}

#' @rdname regenPrescriptionsColumns
#' @export
validateRegenPrescriptions <- function(rp) {
  cols <- regenPrescriptionsColumns()
  if (!is.data.frame(rp)) stop("rp must be a data.frame or data.table", call. = FALSE)
  .stopDupColumns(rp)
  miss <- setdiff(names(cols), names(rp))
  if (length(miss))
    stop("missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  rp <- data.table::copy(data.table::as.data.table(rp))
  for (nm in names(cols)) {
    v <- .checkClass(rp[[nm]], cols[[nm]], nm)
    if (!identical(v, rp[[nm]])) data.table::set(rp, j = nm, value = v)
  }
  .stopBad("prescription must be non-NA and unique",
           is.na(rp$prescription) | duplicated(rp$prescription))
  if (!"natural" %in% rp$prescription)
    stop('prescription must include a row "natural"', call. = FALSE)
  .stopBad("regenDelay must be >= 0 and not NA", is.na(rp$regenDelay) | rp$regenDelay < 0L)
  for (i in seq_len(nrow(rp))) {
    m <- rp$speciesMix[[i]]
    if (!is.numeric(m))
      stop("speciesMix must be a named numeric vector; first bad value at row ", i,
           call. = FALSE)
    if (length(m) == 0L) next
    if (is.null(names(m)) || anyNA(names(m)) || any(names(m) == ""))
      stop("speciesMix must be a named numeric vector; first bad value at row ", i,
           call. = FALSE)
    if (anyNA(m) || any(m < 0) || abs(sum(m) - 1) > 1e-6)
      stop("speciesMix shares must sum to 1; first bad value at row ", i, call. = FALSE)
  }
  invisible(rp)
}
