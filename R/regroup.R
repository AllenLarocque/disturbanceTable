#' Merge pixel groups whose cohorts are identical
#'
#' Finds pixel groups whose cohorts are identical and gives all their pixels
#' the smallest pixel group number among them. The work is done at pixel group
#' level, never per pixel: each pixel group gets one key from its cohort rows
#' sorted over the key columns, groups with the same key are merged, the
#' `cohortData` rows of the merged-away groups are dropped, and
#' `pixelGroupMap` is updated through a lookup vector indexed by pixel group.
#'
#' With `columns = NULL` (the default) the key columns are all `cohortData`
#' columns except `pixelGroup`, list columns included, so only groups whose
#' whole cohort state is identical are merged and no cohort state is lost.
#' This is the same identity [applyDisturbanceEvents()] uses for new pixel
#' groups. With explicit `columns` (for example
#' [LandR::columnsForPixelGroups()]), groups that differ only in other columns
#' are also merged, and the kept group's rows (with their values in the other
#' columns) win.
#'
#' Values are compared exactly: atomic columns by their distinct values, list
#' elements by their binary serialized form. Two groups are identical when they
#' have the same number of cohort rows and the same rows (as a multiset) over
#' the key columns; the row order within a group does not matter.
#'
#' Pixel group numbers are kept, not renumbered from 1. Only cells holding a
#' merged-away pixel group change; all other `pixelGroupMap` values, including
#' `0` (no cohorts), `NA` and values with no rows in `cohortData`, are left as
#' they are, and values are not coerced. Column names of `cohortData` must be
#' unique. The kept groups' `cohortData` rows are returned in their input
#' order.
#'
#' @param cohortData A `data.table` (or `data.frame`) with a `pixelGroup`
#'   column (positive whole numbers, no `NA`) and the key columns. It is not
#'   modified.
#' @param pixelGroupMap A single-layer `SpatRaster` of pixel groups. It is not
#'   modified.
#' @param columns `NULL` (default: all columns except `pixelGroup`) or a
#'   character vector of `cohortData` column names that define identical
#'   cohorts; it must not include `pixelGroup`.
#' @return A list with `cohortData` (a new `data.table`) and `pixelGroupMap` (a
#'   `SpatRaster` with the same geometry and name as the input).
#' @examples
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   pixelGroupMap <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 2L, 3L, 0L))
#'   cohortData <- data.table::data.table(pixelGroup = c(1L, 2L, 3L),
#'     ecoregionGroup = factor("1_01"), speciesCode = "Pinu_con",
#'     age = c(60L, 100L, 60L), B = c(6000L, 9000L, 6000L))
#'   out <- mergeIdenticalPixelGroups(cohortData, pixelGroupMap)
#'   terra::values(out$pixelGroupMap, mat = FALSE) # 1 2 1 0
#'   out$cohortData
#' }
#' @export
mergeIdenticalPixelGroups <- function(cohortData, pixelGroupMap, columns = NULL) {
  if (!is.data.frame(cohortData))
    stop("cohortData must be a data.table or data.frame", call. = FALSE)
  if (!"pixelGroup" %in% names(cohortData))
    stop("cohortData is missing column: pixelGroup", call. = FALSE)
  .stopDupNames(cohortData)
  if (!inherits(pixelGroupMap, "SpatRaster") || terra::nlyr(pixelGroupMap) != 1L)
    stop("pixelGroupMap must be a single-layer SpatRaster", call. = FALSE)
  columns <- .mergeColumns(cohortData, columns)
  cohortData <- data.table::as.data.table(cohortData)
  # values are not coerced: only cells holding a merged-away group change
  vals <- terra::values(pixelGroupMap, mat = FALSE)
  res <- .mergeIdentical(cohortData, vals, columns)
  list(cohortData = res$cohortData,
       pixelGroupMap = if (res$changed) terra::setValues(pixelGroupMap, res$vals)
                       else pixelGroupMap)
}

# Duplicated column names would make a column ambiguous (dt[[nm]] reads the
# first one), so cohort state could be lost; they are refused.
.stopDupNames <- function(cohortData) {
  dup <- unique(names(cohortData)[duplicated(names(cohortData))])
  if (length(dup))
    stop("cohortData has duplicated column name(s): ", paste(dup, collapse = ", "),
         call. = FALSE)
  invisible(NULL)
}

# Checks `columns` and resolves NULL to all columns except pixelGroup.
.mergeColumns <- function(cohortData, columns) {
  if (is.null(columns)) return(setdiff(names(cohortData), "pixelGroup"))
  if (!is.character(columns) || anyNA(columns))
    stop("columns must be NULL or a character vector of column names", call. = FALSE)
  if ("pixelGroup" %in% columns)
    stop("columns must not include pixelGroup", call. = FALSE)
  miss <- setdiff(columns, names(cohortData))
  if (length(miss))
    stop("cohortData is missing column(s) named in columns: ",
         paste(miss, collapse = ", "), call. = FALSE)
  unique(columns)
}

# The work of mergeIdenticalPixelGroups() on a data.table and the map values
# as a vector (integer or double, any values), so applyDisturbanceEvents() can call it without
# building an intermediate raster. Returns list(cohortData, vals, changed).
# The returned cohortData is a new table, except that with copy = FALSE an
# unchanged input (one the caller already owns) is returned as is.
.mergeIdentical <- function(cohortData, vals, columns, copy = TRUE) {
  pg <- .checkClass(cohortData$pixelGroup, "integer", "cohortData pixelGroup")
  .stopBad("cohortData pixelGroup must be a positive whole number", is.na(pg) | pg < 1L)
  # the copy is made only on the unchanged return, so a merge never holds two
  # full copies of the table
  unchanged <- function()
    list(cohortData = if (copy) data.table::copy(cohortData) else cohortData,
         vals = vals, changed = FALSE)
  if (!nrow(cohortData)) return(unchanged())

  # one integer code per distinct row state over the key columns
  if (length(columns)) {
    rc <- data.table::frankv(.encodeColumns(cohortData, columns), ties.method = "dense")
  } else {
    rc <- rep(1L, length(pg))
  }

  # Group keys built over the sorted rows, one pass per row position (the most
  # rows any group has), each pass vectorised over groups: the key starts as
  # the group's row count and is refined with the row code at each position.
  # Equal keys mean the same number of rows and the same sorted row codes.
  o <- order(pg, rc, method = "radix")
  pgo <- pg[o]
  rco <- rc[o]
  ug <- unique(pgo) # ascending
  gidx <- match(pgo, ug)
  pos <- data.table::rowid(pgo)
  gcode <- tabulate(gidx, nbins = length(ug))
  for (k in seq_len(max(pos))) {
    sel <- which(pos == k)
    atK <- integer(length(ug))
    atK[gidx[sel]] <- rco[sel]
    gcode <- data.table::frankv(list(gcode, atK), ties.method = "dense")
  }

  # ug is ascending, so the first group with each key has the smallest number
  to <- ug[match(gcode, gcode)]
  merged <- to != ug
  if (!any(merged)) return(unchanged())

  # map only the merged-away groups (from -> to) by match(), so memory does not
  # scale with the largest group number; other cells (0, NA, numbers with no
  # cohort rows, any value) keep their value and storage type
  from <- ug[merged]
  m <- match(vals, from)
  hit <- which(!is.na(m))
  vals[hit] <- to[merged][m[hit]]
  keepRows <- which(!pg %in% from)
  list(cohortData = cohortData[keepRows], vals = vals, changed = TRUE)
}

# Exact integer codes for the columns `cols` of `dt`, one integer vector per
# column (a list): atomic columns are coded by match(x, unique(x)); list
# elements by the hex of their binary serialization, since match() on a list
# coerces (list(1L, "1") would match) and ASCII serialization rounds doubles.
# Codes carry no separators, so combining them cannot collide.
.encodeColumns <- function(dt, cols) {
  codes <- lapply(cols, function(nm) {
    x <- dt[[nm]]
    if (is.list(x))
      x <- vapply(x, function(e)
        paste(as.character(serialize(e, NULL, ascii = FALSE, xdr = TRUE)), collapse = ""), "")
    match(x, unique(x))
  })
  names(codes) <- cols
  codes
}
