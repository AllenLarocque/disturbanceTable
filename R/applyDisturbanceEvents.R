#' Apply this year's planned disturbance events to cohorts
#'
#' Applies the planned rows of a disturbance table to a LandR-style
#' `cohortData` and `pixelGroupMap`, removing a fraction of the biomass of each
#' matching cohort (partial within-cohort disturbance), and returns the applied
#' rows that record what happened.
#'
#' Only rows of `events` with `year == currentTime` and `stage == "planned"`
#' are used. An event matches the cohorts on its `pixelIndex` whose
#' `speciesCode` equals the event's (`NA` matches all species) and whose `age`
#' is within `ageMin` to `ageMax` (`NA` means no limit). Each event removes the
#' fraction `stepSeverity(severity, severityStep)` of the biomass a matching
#' cohort has when the event is applied. Events are applied in row order, so
#' several events on one cohort compound: the fraction remaining is the product
#' of the fractions each event leaves. `severityBasis = "area"` is converted
#' to cohort effects by removing the same fraction from each matching cohort,
#' as for `"biomass"`.
#'
#' A match whose effective (stepped) severity is 0 removes nothing: it is not
#' a hit, gives no applied row and does not change the pixel's group.
#'
#' A cohort left with `B < minB` by an event is removed (the comparison uses
#' the biomass before any integer rounding, and also removes a cohort whose
#' rounded biomass is below `minB`). A cohort left with no biomass (`B` 0) is
#' removed too, also when `minB = 0`. That event's applied row records
#' `severity = 1` and `removedB` equal to all the cohort's biomass before that
#' event, and later events find no cohort to hit. A cohort that
#' already has `B < minB` is therefore removed by any event with severity
#' above 0 that hits it.
#'
#' Only the pixels with an event are expanded to pixel level. Pixels whose
#' cohorts changed get new pixel groups from [LandR::generatePixelGroups()],
#' numbered above the current maximum. Changed pixels share a new group only
#' if their whole cohort state is identical: the grouping columns are
#' [LandR::columnsForPixelGroups()] plus every other `cohortData` column except
#' `pixelGroup`, list columns included, for example `prevMortality`. Values
#' are compared exactly, list elements by their binary serialized form (each column
#' is passed to [LandR::generatePixelGroups()] as integer codes of its
#' distinct values). The new groups' rows carry all `cohortData` columns. All
#' other pixels keep their pixel group. A pixel left with no cohorts gets pixel
#' group `0L`. `cohortData` rows of pixel
#' groups that no longer occur on the map are dropped. With `regroup = TRUE`,
#' pixel groups with identical cohorts are then merged into the smallest pixel
#' group number among them (see [mergeIdenticalPixelGroups()]). Regrouping
#' runs only in calls that change at least one pixel: a call that changes
#' nothing (for example a year with no events) returns `cohortData` and
#' `pixelGroupMap` identical to the inputs, even if they contain identical
#' groups. Call [mergeIdenticalPixelGroups()] directly to tidy an existing map.
#'
#' A `pixelGroupMap` cell is a pixel group only if its value equals a positive
#' whole-number `pixelGroup` of `cohortData`. Raster values are compared as
#' they are, never coerced: other values (`NA`, `0`, fractional values, values
#' beyond the integer range, or numbers with no `cohortData` rows) are
#' unmatched cells. Events on them are ignored, and they keep their value and
#' storage type in the returned map. New pixel group numbers must stay within
#' the integer range: if the largest existing pixel group (among
#' `cohortData$pixelGroup` and whole-number map values up to
#' `.Machine$integer.max`) plus the number of new groups would exceed it, the
#' function stops before returning anything.
#'
#' If `B` is integer (as in some LandR versions), each event applies its
#' fraction to the stored biomass left by the previous event on that cohort,
#' and the result is rounded to the nearest integer, so `B` stays integer and
#' each applied row's `removedB` is exactly the change in the stored `B`.
#' The applied row's `severity` is then the fraction actually removed by that
#' event, `removedB` divided by the cohort's `B` before it (e.g. `B = 10` and
#' two events of 0.14: `B` 10, 9, 8; severities 0.1 and 1/9). A hit on a
#' surviving cohort that removes nothing after rounding (e.g. `B = 3` and
#' 0.15) gives no applied row and changes nothing; a removed cohort keeps
#' severity 1. If `B` is double, nothing is rounded and `severity` is the
#' stepped severity.
#'
#' `cohortData` may have any extra columns, including `pixelIndex`; they are
#' kept as cohort attributes and do not affect which pixels are hit (events
#' locate pixels through `pixelGroupMap`). The column names `.dtPix` and
#' `.dtCid` are reserved for internal use, and column names must be unique.
#' `speciesCode` may be character or factor; `age` must hold whole numbers.
#'
#' @param cohortData A `data.table` (or `data.frame`) with at least the columns
#'   `pixelGroup`, `ecoregionGroup`, `speciesCode`, `age` and `B`. Other
#'   columns are kept (see Details). It is not modified.
#' @param pixelGroupMap A single-layer `SpatRaster` of pixel groups. It is not
#'   modified.
#' @param events A planned disturbance table (see [disturbanceTableColumns()]);
#'   validated with [validateDisturbanceTable()]. `pixelIndex` values must be
#'   cells of `pixelGroupMap`.
#' @param currentTime The current simulation year (a single number).
#' @param severityStep `NA` (exact) or a step in `(0, 1]`; see [stepSeverity()].
#' @param minB Cohorts left with less biomass than this (same units as `B`,
#'   g/m2) are removed. Default `1`.
#' @param regroup Logical. If `TRUE` (default) and some pixel's cohorts
#'   changed, pixel groups with identical cohorts are then merged with
#'   [mergeIdenticalPixelGroups()] (default `columns`, i.e. the whole cohort
#'   state), so a changed pixel joins an existing group with the same cohorts.
#'   If `FALSE`, new groups are never merged with existing ones.
#' @return A list with `cohortData` (a new `data.table`; a `data.frame` input
#'   comes back as a `data.table`, also in a call that changes nothing),
#'   `pixelGroupMap` (a
#'   `SpatRaster` with the same geometry as the input) and `applied` (a
#'   `data.table` with the columns and classes of
#'   `disturbanceTableColumns("applied")`, one row per event row and cohort
#'   actually hit (effective severity above 0), in event row order, with
#'   `stage = "applied"`, the cohort's `speciesCode` and `age` (age before
#'   growth), `severity` the effective fraction removed, and `removedB` the biomass removed).
#' @examples
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   pixelGroupMap <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 1L, 2L, 2L))
#'   cohortData <- data.table::data.table(pixelGroup = c(1L, 2L),
#'     ecoregionGroup = factor("1_01"), speciesCode = "Pinu_con",
#'     age = c(60L, 100L), B = c(6000L, 9000L))
#'   events <- data.table::data.table(year = 1L, pixelIndex = 1L,
#'     speciesCode = "Pinu_con", ageMin = 40L, ageMax = 120L, severity = 0.3,
#'     severityBasis = "biomass", type = "thinning", source = "example",
#'     stage = "planned", prescription = NA_character_)
#'   out <- applyDisturbanceEvents(cohortData, pixelGroupMap, events,
#'                                 currentTime = 1L)
#'   out$applied
#' }
#' @export
applyDisturbanceEvents <- function(cohortData, pixelGroupMap, events, currentTime,
                                   severityStep = NA, minB = 1, regroup = TRUE) {
  ## ---- checks --------------------------------------------------------------
  if (!is.data.frame(cohortData))
    stop("cohortData must be a data.table or data.frame", call. = FALSE)
  needCD <- c("pixelGroup", "ecoregionGroup", "speciesCode", "age", "B")
  miss <- setdiff(needCD, names(cohortData))
  if (length(miss))
    stop("cohortData is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  .stopDupNames(cohortData)
  # working columns added to the pixel x cohort table
  wk <- c(".dtPix", ".dtCid")
  clash <- intersect(wk, names(cohortData))
  if (length(clash))
    stop("cohortData must not have column(s) ", paste(clash, collapse = ", "),
         " (used internally)", call. = FALSE)
  if (!inherits(pixelGroupMap, "SpatRaster") || terra::nlyr(pixelGroupMap) != 1L)
    stop("pixelGroupMap must be a single-layer SpatRaster", call. = FALSE)
  if (!is.numeric(currentTime) || length(currentTime) != 1L || is.na(currentTime))
    stop("currentTime must be a single number", call. = FALSE)
  if (!is.numeric(minB) || length(minB) != 1L || is.na(minB) || minB < 0)
    stop("minB must be a single non-negative number", call. = FALSE)
  if (!is.logical(regroup) || length(regroup) != 1L || is.na(regroup))
    stop("regroup must be TRUE or FALSE", call. = FALSE)
  stepSeverity(0, severityStep) # validates severityStep
  events <- validateDisturbanceTable(events, "planned")
  cohortData <- data.table::as.data.table(cohortData)

  noChange <- function() list(cohortData = data.table::copy(cohortData),
                              pixelGroupMap = pixelGroupMap,
                              applied = newDisturbanceTable("applied"))

  # schema columns only, so caller columns cannot shadow local variables
  ev <- events[events$year == currentTime & events$stage == "planned",
               names(disturbanceTableColumns("planned")), with = FALSE]
  if (!nrow(ev)) return(noChange())
  nc <- terra::ncell(pixelGroupMap)
  badPix <- is.na(ev$pixelIndex) | ev$pixelIndex < 1L | ev$pixelIndex > nc
  .stopBad("events pixelIndex must be a cell of pixelGroupMap", badPix)

  ## ---- step severities; drop events that remove nothing --------------------
  # Locals are never referenced inside a data.table `[`: vectors are computed
  # outside and passed as bare symbols (looked up in the calling scope), so
  # caller columns cannot shadow them.
  data.table::set(ev, j = ".eid", value = seq_len(nrow(ev)))
  data.table::set(ev, j = ".s", value = as.numeric(stepSeverity(ev$severity, severityStep)))
  idxEv <- which(ev$.s > 0)
  ev <- ev[idxEv]
  if (!nrow(ev)) return(noChange())

  ## ---- expand the event pixels to pixel x cohort ---------------------------
  # Raw map values are never coerced: a cell is a pixel group only if its value
  # equals a positive whole-number cohortData pixelGroup (compared by match(),
  # so 1.8 or 2147483650 never match). Other cells are unmatched and keep
  # their value and storage type.
  pgRaw <- terra::values(pixelGroupMap, mat = FALSE)
  cdPG <- cohortData$pixelGroup
  upg <- unique(cdPG[!is.na(cdPG) & cdPG >= 1 & cdPG == round(cdPG)])
  data.table::set(ev, j = ".pg", value = upg[match(pgRaw[ev$pixelIndex], upg)])
  idxEv <- which(!is.na(ev$.pg))
  ev <- ev[idxEv]
  if (!nrow(ev)) return(noChange())
  px <- unique(ev[, list(.dtPix = pixelIndex, pixelGroup = .pg)])
  cdPix <- cohortData[px, on = "pixelGroup", nomatch = NULL, allow.cartesian = TRUE]
  if (!nrow(cdPix)) return(noChange())
  data.table::set(cdPix, j = ".dtCid", value = seq_len(nrow(cdPix)))

  ## ---- match events to cohorts ---------------------------------------------
  # a slim cohort table with schema classes for the applied rows
  sp <- cdPix$speciesCode
  if (is.factor(sp)) sp <- as.character(sp)
  sp <- .checkClass(sp, "character", "cohortData speciesCode")
  coh <- data.table::data.table(.cid = cdPix$.dtCid, .pix = cdPix$.dtPix, .spc = sp,
    .age = .checkClass(cdPix$age, "integer", "cohortData age"), .B0 = cdPix$B)
  evm <- ev[, list(.eid, .pix = pixelIndex, .sp = speciesCode, .amin = ageMin,
                   .amax = ageMax, .s)]
  hits <- coh[evm, on = ".pix", nomatch = NULL, allow.cartesian = TRUE]
  hits <- hits[(is.na(.sp) | .spc == .sp) &
                 (is.na(.amin) | .age >= .amin) & (is.na(.amax) | .age <= .amax)]
  if (!nrow(hits)) return(noChange())

  ## ---- apply hits per cohort, in event row order ---------------------------
  # Vectorised over cohorts, one pass per hit rank (the most events hitting one
  # cohort). The stored biomass is carried forward from hit to hit.
  intB <- is.integer(cohortData$B)
  data.table::setorderv(hits, c(".cid", ".eid"))
  hits[, .rank := data.table::rowid(.cid)]
  curB <- as.numeric(cdPix$B)
  alive <- rep(TRUE, nrow(cdPix))
  n <- nrow(hits)
  Bbefore <- Bafter <- rep(NA_real_, n)
  kill <- keep <- rep(FALSE, n)
  for (k in seq_len(max(hits$.rank))) {
    i <- which(hits$.rank == k)
    cid <- hits$.cid[i]
    i <- i[alive[cid]]
    cid <- hits$.cid[i]
    if (!length(i)) next
    b0 <- curB[cid]
    prov <- b0 * (1 - hits$.s[i])
    b1 <- if (intB) round(prov) else prov
    # a cohort left with no biomass is removed even when minB = 0
    kl <- prov < minB | b1 < minB | b1 <= 0
    b1[kl] <- 0
    Bbefore[i] <- b0
    Bafter[i] <- b1
    kill[i] <- kl
    keep[i] <- TRUE
    curB[cid] <- b1
    alive[cid[kl]] <- FALSE
  }
  data.table::set(hits, j = ".Bbefore", value = Bbefore)
  data.table::set(hits, j = ".Bafter", value = Bafter)
  data.table::set(hits, j = ".kill", value = kill)
  data.table::set(hits, j = ".removed", value = Bbefore - Bafter)
  # Integer B: a surviving cohort's severity is the fraction actually removed
  # by the rounded change, and a hit that removed nothing is not a hit. Double
  # B keeps the stepped severity. A removed cohort has severity 1.
  if (intB) {
    noop <- !kill & !is.na(Bbefore) & hits$.removed == 0
    keep <- keep & !noop
    data.table::set(hits, j = ".s", value = ifelse(kill | !keep, hits$.s,
                                                   hits$.removed / Bbefore))
  }
  hits <- hits[keep]
  if (!nrow(hits)) return(noChange())
  hits[(.kill), .s := 1]

  ## ---- applied rows ----------------------------------------------------------
  plannedCols <- names(disturbanceTableColumns("planned"))
  evCols <- setdiff(plannedCols, c("pixelIndex", "speciesCode", "severity", "stage"))
  applied <- ev[, c(".eid", evCols), with = FALSE][
    hits[, list(.eid, .cid, pixelIndex = .pix, speciesCode = .spc, age = .age,
                severity = .s, removedB = .removed)],
    on = ".eid"]
  data.table::setorderv(applied, c(".eid", ".cid"))
  applied[, `:=`(stage = "applied", .eid = NULL, .cid = NULL)]
  data.table::setcolorder(applied, names(disturbanceTableColumns("applied")))
  applied <- validateDisturbanceTable(applied, "applied")

  ## ---- new cohorts and pixel groups for the changed pixels -----------------
  changed <- hits$.removed > 0 | hits$.kill
  changedPix <- unique(hits$.pix[changed])
  if (!length(changedPix))
    return(list(cohortData = data.table::copy(cohortData), pixelGroupMap = pixelGroupMap,
                applied = applied))
  idxCh <- which(cdPix$.dtPix %in% changedPix)
  cdCh <- cdPix[idxCh]
  newB <- curB[cdCh$.dtCid]
  data.table::set(cdCh, j = "B", value = if (intB) as.integer(round(newB)) else newB)
  idxAlive <- which(alive[cdCh$.dtCid])
  cdCh <- cdCh[idxAlive]

  newVals <- pgRaw
  newVals[changedPix] <- 0L
  if (nrow(cdCh)) {
    # Pixels share a new group only if their whole cohort state is identical:
    # LandR's grouping columns plus every other cohortData column (list
    # columns included). generatePixelGroups() pastes values with spaces, so
    # each column is replaced by an integer code (no separators, no collisions)
    # in the throwaway table it receives; cdCh keeps the real values.
    pgCols <- intersect(LandR::columnsForPixelGroups(), names(cohortData))
    grpCols <- c(pgCols, setdiff(names(cohortData), c("pixelGroup", pgCols)))
    gpNames <- paste0("g", seq_along(grpCols))
    codes <- .encodeColumns(cdCh, grpCols)
    names(codes) <- gpNames
    ord <- do.call(order, c(list(cdCh$.dtPix), unname(codes)))
    cdCh <- cdCh[ord]
    gp <- data.table::as.data.table(c(list(pixelIndex = cdCh$.dtPix),
                                      lapply(codes, function(cc) cc[ord])))
    # New groups are numbered above every existing group that could collide:
    # cohortData groups and whole-number map values in the integer range
    # (fractional values or values beyond the integer range cannot equal a new
    # integer group). Numbered from 1 first so the range is checked before
    # any number is made.
    inRange <- !is.na(pgRaw) & pgRaw >= 1 & pgRaw <= .Machine$integer.max &
      pgRaw == round(pgRaw)
    maxPG <- max(c(0, upg, pgRaw[inRange]))
    newPG <- .generatePixelGroups(gp, 0L, gpNames)
    nNew <- max(newPG)
    if (maxPG + nNew > .Machine$integer.max)
      stop("new pixel groups would exceed the integer range: the largest existing ",
           "pixel group is ", format(maxPG, scientific = FALSE), " and ", nNew,
           " new group(s) are needed (.Machine$integer.max is ",
           .Machine$integer.max, ")", call. = FALSE)
    data.table::set(cdCh, j = "pixelGroup", value = newPG + as.integer(maxPG))
    pixPG <- unique(cdCh[, list(.dtPix, pixelGroup)])
    newVals[pixPG$.dtPix] <- pixPG$pixelGroup
    firstPix <- cdCh[, list(.dtPix = .dtPix[1L]), by = "pixelGroup"]
    newRows <- cdCh[firstPix, on = c("pixelGroup", ".dtPix")]
    data.table::set(newRows, j = wk, value = NULL)
    data.table::setcolorder(newRows, names(cohortData))
  } else {
    newRows <- cohortData[0L]
  }

  oldPG <- unique(pgRaw[changedPix])
  gone <- oldPG[!oldPG %in% newVals]
  keepOld <- which(!cohortData$pixelGroup %in% gone)
  outCD <- data.table::rbindlist(list(cohortData[keepOld], newRows), use.names = TRUE)

  if (regroup) {
    # outCD is already a new table, so no copy is needed
    mrg <- .mergeIdentical(outCD, newVals, setdiff(names(outCD), "pixelGroup"),
                           copy = FALSE)
    outCD <- mrg$cohortData
    newVals <- mrg$vals
  }

  list(cohortData = outCD,
       pixelGroupMap = terra::setValues(pixelGroupMap, newVals),
       applied = applied)
}

# LandR::generatePixelGroups() reads getOption("LandR.assertions") in an if();
# make sure the option is set while it runs. Its input is modified by
# reference, so pass a throwaway table.
.generatePixelGroups <- function(pixelDataTable, maxPixelGroup, columns) {
  if (is.null(getOption("LandR.assertions"))) {
    op <- options(LandR.assertions = FALSE)
    on.exit(options(op), add = TRUE)
  }
  LandR::generatePixelGroups(pixelDataTable, maxPixelGroup = maxPixelGroup,
                             columns = columns)
}
