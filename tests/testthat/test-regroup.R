test_that("identical groups merge, others untouched", {
  L <- landscape()
  dup <- data.table::copy(L$cohortData[pixelGroup == 1L])[, pixelGroup := 3L]
  cd <- rbind(L$cohortData, dup); pgm <- L$pixelGroupMap; pgm[5:8] <- 3L
  out <- mergeIdenticalPixelGroups(cd, pgm)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_true(all(v[1:8] == 1L)); expect_true(all(v[9:16] == 2L))
  expect_false(3L %in% out$cohortData$pixelGroup)
  expect_identical(nrow(out$cohortData), nrow(L$cohortData))
})
test_that("applyDisturbanceEvents with regroup leaves no identical groups", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = c(1:4, 5:8), speciesCode = "Pinu_con", severity = 0.3)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L, regroup = TRUE)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(length(unique(v[1:8])), 1L)
  keys <- out$cohortData[order(speciesCode, age), paste(ecoregionGroup, speciesCode, age, B,
                         collapse = "|"), by = pixelGroup]$V1
  expect_false(anyDuplicated(keys) > 0)
})

# Additional checks beyond the brief's tests.
# Groups 1 and 3 have the same cohorts in a different row order; group 4
# repeats group 2. Pixels: 1-4 -> 3, 5-8 -> 1, 9-12 -> 4, 13 -> 2, 14 -> 0,
# 15 -> NA, 16 -> 2.
mergeFixture <- function() {
  L <- landscape()
  g1 <- L$cohortData[pixelGroup == 1L]
  g3 <- data.table::copy(g1[2:1])[, pixelGroup := 3L]
  g4 <- data.table::copy(L$cohortData[pixelGroup == 2L])[, pixelGroup := 4L]
  cd <- rbind(g3, L$cohortData, g4)
  pgm <- terra::setValues(L$pixelGroupMap,
                          c(rep(3L, 4), rep(1L, 4), rep(4L, 4), 2L, 0L, NA, 2L))
  list(cohortData = cd, pixelGroupMap = pgm)
}
test_that("groups map to the smallest number, rows of kept groups are kept as given", {
  M <- mergeFixture()
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v, c(rep(1L, 8), rep(2L, 4), 2L, 0L, NA, 2L))
  expect_identical(out$cohortData, M$cohortData[pixelGroup %in% 1:2])
  expect_true(terra::compareGeom(out$pixelGroupMap, M$pixelGroupMap))
  expect_identical(names(out$pixelGroupMap), names(M$pixelGroupMap))
})
test_that("numbers are not renumbered from 1", {
  M <- mergeFixture()
  M$cohortData[, pixelGroup := pixelGroup + 10L]
  M$pixelGroupMap <- M$pixelGroupMap + 10L
  M$pixelGroupMap[14] <- 0L
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(as.integer(v), c(rep(11L, 8), rep(12L, 4), 12L, 0L, NA, 12L))
  expect_setequal(out$cohortData$pixelGroup, c(11L, 12L))
})
test_that("0 and NA pixels are untouched and inputs are not modified", {
  M <- mergeFixture()
  cd0 <- data.table::copy(M$cohortData); v0 <- terra::values(M$pixelGroupMap)
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v[14], 0L)
  expect_true(is.na(v[15]))
  expect_identical(M$cohortData, cd0)
  expect_identical(terra::values(M$pixelGroupMap), v0)
  out$cohortData[, B := 0L]
  expect_identical(M$cohortData, cd0)
})
test_that("an extra column that differs prevents merging under the default", {
  M <- mergeFixture()
  M$cohortData[, prevMortality := c(1L, 1L, 2L, 2L, 3L, 4L)]
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v[1:8], c(rep(3L, 4), rep(1L, 4)))
  expect_identical(v[9:12], rep(4L, 4))
  expect_identical(out$cohortData, M$cohortData)
  # a list column that differs also prevents merging; equal ones allow it
  M2 <- mergeFixture()
  M2$cohortData[, hist := list(1, 1, 1, 1, 3, 3L)]
  out2 <- mergeIdenticalPixelGroups(M2$cohortData, M2$pixelGroupMap)
  v2 <- terra::values(out2$pixelGroupMap, mat = FALSE)
  expect_identical(v2[1:8], rep(1L, 8))
  expect_identical(v2[9:12], rep(4L, 4))
})
test_that("explicit columns merge groups that differ only in other columns; the kept group's values win", {
  M <- mergeFixture()
  M$cohortData[, prevMortality := c(1L, 1L, 2L, 2L, 3L, 4L)]
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap,
                                   columns = LandR::columnsForPixelGroups())
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v, c(rep(1L, 8), rep(2L, 4), 2L, 0L, NA, 2L))
  expect_identical(out$cohortData[pixelGroup == 1L, prevMortality], c(2L, 2L))
  expect_identical(out$cohortData[pixelGroup == 2L, prevMortality], 3L)
  expect_identical(nrow(out$cohortData), 3L)
})
test_that("groups with a subset of another group's cohorts or a repeated row are not merged", {
  L <- landscape()
  cd <- rbind(L$cohortData,
              data.table::copy(L$cohortData[1])[, pixelGroup := 3L],
              data.table::copy(L$cohortData[c(1, 1, 2)])[, pixelGroup := 4L])
  pgm <- terra::setValues(L$pixelGroupMap, rep(1:4, each = 4))
  out <- mergeIdenticalPixelGroups(cd, pgm)
  expect_identical(terra::values(out$pixelGroupMap), terra::values(pgm))
  expect_identical(out$cohortData, cd)
})
test_that("no identical groups returns the inputs' values; empty cohortData works", {
  L <- landscape()
  out <- mergeIdenticalPixelGroups(L$cohortData, L$pixelGroupMap)
  expect_identical(out$cohortData, L$cohortData)
  expect_identical(terra::values(out$pixelGroupMap), terra::values(L$pixelGroupMap))
  out0 <- mergeIdenticalPixelGroups(L$cohortData[0L], L$pixelGroupMap)
  expect_identical(nrow(out0$cohortData), 0L)
  expect_identical(terra::values(out0$pixelGroupMap), terra::values(L$pixelGroupMap))
})
test_that("caller columns named like internal variables do not change results", {
  M <- mergeFixture()
  ref <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap,
                                   columns = LandR::columnsForPixelGroups())
  locals <- c("pg", "ug", "to", "keep", "keepRows", "lut", "rc", "o", "pos", "gidx",
              "gcode", "codes", "columns", "vals", "newVals", "sel", "i", "k")
  for (nm in locals) data.table::set(M$cohortData, j = nm, value = 0L)
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap,
                                   columns = LandR::columnsForPixelGroups())
  expect_identical(terra::values(out$pixelGroupMap), terra::values(ref$pixelGroupMap))
  expect_identical(out$cohortData[, names(ref$cohortData), with = FALSE], ref$cohortData)
})
test_that("input checks", {
  L <- landscape()
  expect_error(mergeIdenticalPixelGroups(L$cohortData[, -"pixelGroup"], L$pixelGroupMap),
               "pixelGroup")
  expect_error(mergeIdenticalPixelGroups(L$cohortData, terra::values(L$pixelGroupMap)),
               "SpatRaster")
  expect_error(mergeIdenticalPixelGroups(L$cohortData, L$pixelGroupMap, columns = "nope"),
               "nope")
  expect_error(mergeIdenticalPixelGroups(L$cohortData, L$pixelGroupMap, columns = "pixelGroup"),
               "pixelGroup")
  cd <- data.table::copy(L$cohortData)[1, pixelGroup := NA]
  expect_error(mergeIdenticalPixelGroups(cd, L$pixelGroupMap), "pixelGroup")
})
test_that("regroup = TRUE merges a changed pixel into an existing identical group", {
  L <- landscape()
  # pixel 9 thinned to the state of a group that already exists elsewhere
  L$cohortData <- rbind(L$cohortData,
                        data.table::data.table(pixelGroup = 3L, ecoregionGroup = factor("1_01"),
                                               speciesCode = "Pinu_con", age = 100L, B = 4500L))
  L$pixelGroupMap[16] <- 3L
  ev <- plannedRows(pixelIndex = 9L, severity = 0.5)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v[9], 3L)
  expect_identical(v[16], 3L)
  expect_identical(nrow(out$cohortData), 4L)
  out0 <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L, regroup = FALSE)
  v0 <- terra::values(out0$pixelGroupMap, mat = FALSE)
  expect_true(v0[9] > 3L)
  expect_identical(nrow(out0$cohortData), 5L)
  expect_identical(out0$applied, out$applied)
})

# Review fix round 1.
test_that("a call with no events returns inputs identical even with identical groups", {
  M <- mergeFixture()
  for (ev in list(plannedRows(year = 2L), plannedRows(pixelIndex = 14L),
                  plannedRows(pixelIndex = 1L, severity = 0.02))) {
    out <- applyDisturbanceEvents(M$cohortData, M$pixelGroupMap, ev, 1L,
                                  severityStep = 0.05, regroup = TRUE)
    expect_identical(out$cohortData, M$cohortData)
    expect_identical(terra::values(out$pixelGroupMap), terra::values(M$pixelGroupMap))
  }
  # tidying an existing map is done with mergeIdenticalPixelGroups() itself
  out <- mergeIdenticalPixelGroups(M$cohortData, M$pixelGroupMap)
  expect_false(3L %in% terra::values(out$pixelGroupMap))
})
test_that("duplicated column names are refused by both functions", {
  L <- landscape()
  cd <- cbind(L$cohortData, extra = 1L, extra = c(1L, 2L, 3L))
  expect_error(mergeIdenticalPixelGroups(cd, L$pixelGroupMap), "duplicated.*extra")
  expect_error(mergeIdenticalPixelGroups(cd, L$pixelGroupMap, columns = "B"),
               "duplicated.*extra")
  expect_error(applyDisturbanceEvents(cd, L$pixelGroupMap, plannedRows(), 1L),
               "duplicated.*extra")
  expect_error(applyDisturbanceEvents(cd, L$pixelGroupMap, plannedRows(), 1L,
                                      regroup = FALSE), "duplicated.*extra")
  expect_error(mergeIdenticalPixelGroups(L$cohortData, L$pixelGroupMap,
                                         columns = c("B", "nope", "nope2")), "nope, nope2")
})
test_that("a sparse group number near the integer limit merges without a large lookup", {
  big <- .Machine$integer.max
  cd <- data.table::data.table(pixelGroup = c(5L, big), speciesCode = "Pinu_con",
                               age = 60L, B = 6000L)
  pgm <- terra::rast(nrows = 1, ncols = 4, vals = c(big, 5L, 0L, NA))
  mem0 <- gc(reset = TRUE)
  out <- mergeIdenticalPixelGroups(cd, pgm)
  mem1 <- gc()
  expect_lt(mem1[2, 6] - mem0[2, 2], 100) # Vcells max used, MB
  expect_equal(terra::values(out$pixelGroupMap, mat = FALSE), c(5, 5, 0, NA))
  expect_identical(out$cohortData$pixelGroup, 5L)
})
test_that("raster values outside the integer range are kept, without warnings", {
  cd <- data.table::data.table(pixelGroup = c(10L, 20L), speciesCode = "Pinu_con",
                               age = 60L, B = 6000L)
  pgm <- terra::rast(nrows = 1, ncols = 5, vals = c(10, 20, 2147483650, 0, NA))
  expect_silent(out <- mergeIdenticalPixelGroups(cd, pgm))
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v, c(10, 10, 2147483650, 0, NA))
  expect_type(v, "double")
})
