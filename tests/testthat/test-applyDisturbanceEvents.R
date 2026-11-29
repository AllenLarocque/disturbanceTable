test_that("30% thinning of pine 40-120 on pixels 1:4", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = 1:4, speciesCode = "Pinu_con", ageMin = 40L, ageMax = 120L,
                    severity = 0.3)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, currentTime = 1L,
                                regroup = FALSE)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(length(unique(pgv[1:4])), 1L)
  expect_false(pgv[1] %in% pgv[5:16])
  newPG <- out$cohortData[pixelGroup == pgv[1]]
  expect_equal(newPG[speciesCode == "Pinu_con", B], 4200)
  expect_equal(newPG[speciesCode == "Pice_gla", B], 2000)
  expect_equal(out$cohortData[pixelGroup == pgv[5] & speciesCode == "Pinu_con", B], 6000)
  expect_identical(nrow(out$applied), 4L)
  expect_equal(out$applied$removedB, rep(1800, 4))
  expect_identical(out$applied$age, rep(60L, 4))
  expect_true(all(out$applied$stage == "applied"))
})
test_that("severityStep rounds before applying", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = 9L, speciesCode = NA_character_, severity = 0.37)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L, severityStep = 0.05)
  expect_equal(out$applied$severity, 0.35)
  expect_equal(out$applied$removedB, 9000 * 0.35)
})
test_that("cohort below minB is removed and recorded as severity 1", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = 9L, severity = 0.99995)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L, minB = 1)
  pg <- terra::values(out$pixelGroupMap, mat = FALSE)[9]
  expect_false(any(out$cohortData$pixelGroup == pg & out$cohortData$speciesCode == "Pinu_con"))
  expect_equal(out$applied$severity, 1)
  expect_equal(out$applied$removedB, 9000)
})
test_that("no events this year returns inputs unchanged", {
  L <- landscape()
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, plannedRows(year = 2L), 1L)
  expect_identical(out$cohortData, L$cohortData)
  expect_identical(terra::values(out$pixelGroupMap), terra::values(L$pixelGroupMap))
  expect_identical(names(out$applied), names(disturbanceTableColumns("applied")))
  expect_identical(nrow(out$applied), 0L)
})
test_that("events on treeless pixels are ignored", {
  L <- landscape(); L$pixelGroupMap[16] <- NA
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 16L, severity = 0.5), 1L)
  expect_identical(nrow(out$applied), 0L)
})
test_that("two events on one cohort compound", {
  L <- landscape()
  ev <- rbind(plannedRows(pixelIndex = 9L, severity = 0.3, type = "wildfire"),
              plannedRows(pixelIndex = 9L, severity = 0.3, type = "thinning"))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  expect_identical(nrow(out$applied), 2L)
  expect_equal(sum(out$applied$removedB), 9000 * 0.51)
})

# Additional checks beyond the brief's tests.
test_that("applied table has the schema columns and classes, in event row order", {
  L <- landscape()
  ev <- rbind(plannedRows(pixelIndex = 2L, severity = 0.5, type = "wildfire"),
              plannedRows(pixelIndex = 1L, speciesCode = "Pice_gla", severity = 0.25))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  a <- out$applied
  expect_identical(vapply(a, function(x) class(x)[1], ""), disturbanceTableColumns("applied"))
  expect_identical(a$pixelIndex, c(2L, 2L, 1L))
  expect_identical(a$type, c("wildfire", "wildfire", "thinning"))
  expect_setequal(a$speciesCode[1:2], c("Pinu_con", "Pice_gla"))
  expect_identical(a$speciesCode[3], "Pice_gla")
  expect_equal(a$removedB[3], 500)
  expect_silent(validateDisturbanceTable(a, "applied"))
})
test_that("caller's cohortData and map are not modified", {
  L <- landscape()
  cd0 <- data.table::copy(L$cohortData); v0 <- terra::values(L$pixelGroupMap)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, plannedRows(pixelIndex = 1:16), 1L)
  expect_identical(L$cohortData, cd0)
  expect_identical(terra::values(L$pixelGroupMap), v0)
  expect_true(terra::compareGeom(out$pixelGroupMap, L$pixelGroupMap))
})
test_that("a pixel with all cohorts removed gets pixelGroup 0 and old groups not on the map are dropped", {
  L <- landscape()
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 9:16, severity = 1), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(pgv[9:16], rep(0L, 8))
  expect_identical(pgv[1:8], rep(1L, 8))
  expect_false(2L %in% out$cohortData$pixelGroup)
  expect_identical(sort(unique(out$cohortData$pixelGroup)), 1L)
  expect_equal(out$applied$removedB, rep(9000, 8))
})
test_that("pixels changed the same way share one new pixelGroup; species, age filters and area basis", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = c(1L, 2L, 3L, 10L), ageMin = c(50L, 50L, NA, 200L),
                    severityBasis = "area", severity = 0.5)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(pgv[1], pgv[2])            # same change: pine halved
  expect_false(pgv[3] %in% c(pgv[1], 1L))     # both cohorts halved
  expect_identical(pgv[10], 2L)               # age filter matched nothing
  expect_identical(out$applied$pixelIndex, c(1L, 2L, 3L, 3L))
  expect_equal(out$cohortData[pixelGroup == pgv[3], sort(B)], c(1000, 3000))
  expect_identical(sort(unique(out$cohortData$pixelGroup)), sort(unique(pgv)))
})
test_that("double B is kept double and not rounded", {
  L <- landscape(); L$cohortData[, B := as.numeric(B)]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 9L, severity = 1 / 3), 1L)
  expect_type(out$cohortData$B, "double")
  expect_equal(out$applied$removedB, 3000)
  L2 <- landscape()
  out2 <- applyDisturbanceEvents(L2$cohortData, L2$pixelGroupMap,
                                 plannedRows(pixelIndex = 9L, severity = 0.33333), 1L)
  expect_type(out2$cohortData$B, "integer")
  pg <- terra::values(out2$pixelGroupMap, mat = FALSE)[9]
  expect_identical(out2$cohortData[pixelGroup == pg, B], 6000L)
  expect_equal(out2$applied$removedB, 3000)
})
test_that("input checks", {
  L <- landscape()
  expect_error(applyDisturbanceEvents(L$cohortData[, B := NULL], L$pixelGroupMap,
                                      plannedRows(), 1L), "cohortData.*B")
  L <- landscape()
  expect_error(applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                      plannedRows(severity = 2), 1L), "severity")
  expect_error(applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                      plannedRows(pixelIndex = 17L), 1L), "pixelIndex")
})
test_that("works when the LandR.assertions option is unset", {
  op <- options(LandR.assertions = NULL); on.exit(options(op))
  L <- landscape()
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, plannedRows(pixelIndex = 1L), 1L)
  expect_identical(nrow(out$applied), 2L)
  expect_null(getOption("LandR.assertions"))
})
test_that("a hit whose stepped severity is 0 gives no applied row and changes nothing", {
  L <- landscape()
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 9L, severity = 0.02), 1L,
                                severityStep = 0.05)
  expect_identical(nrow(out$applied), 0L)
  expect_identical(out$cohortData, L$cohortData)
  expect_identical(terra::values(out$pixelGroupMap), terra::values(L$pixelGroupMap))
  ev <- rbind(plannedRows(pixelIndex = 9L, severity = 0, type = "wildfire"),
              plannedRows(pixelIndex = 9L, severity = 0.3))
  out2 <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  expect_identical(out2$applied$type, "thinning")
  expect_equal(out2$applied$removedB, 2700)
})

# Review fix round 1.
test_that("minB is compared on the unrounded biomass for integer B", {
  L <- landscape(); L$cohortData[3, B := 2L]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 9L, severity = 0.6), 1L)
  expect_equal(out$applied$severity, 1)
  expect_equal(out$applied$removedB, 2)
  expect_identical(terra::values(out$pixelGroupMap, mat = FALSE)[9], 0L)
})
test_that("integer B is carried forward per hit, so removedB matches the stored change", {
  L <- landscape(); L$cohortData[3, B := 10L]
  ev <- plannedRows(pixelIndex = c(9L, 9L), severity = 0.14)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  expect_equal(out$applied$removedB, c(1, 1))
  pg <- terra::values(out$pixelGroupMap, mat = FALSE)[9]
  expect_identical(out$cohortData[pixelGroup == pg, B], 8L)
  L2 <- landscape(); L2$cohortData[, B := as.numeric(B)]; L2$cohortData[3, B := 10]
  out2 <- applyDisturbanceEvents(L2$cohortData, L2$pixelGroupMap, ev, 1L)
  expect_equal(out2$applied$removedB, c(1.4, 10 * 0.86 * 0.14))
})
test_that("applied columns follow the schema whatever the cohortData classes", {
  L <- landscape()
  L$cohortData[, `:=`(speciesCode = factor(speciesCode), age = as.numeric(age))]
  ev <- plannedRows(pixelIndex = 9L)
  ev[, severity := 1L]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  a <- out$applied
  expect_identical(vapply(a, function(x) class(x)[1], ""), disturbanceTableColumns("applied"))
  expect_identical(a$speciesCode, "Pinu_con")
  expect_identical(a$age, 100L)
  expect_identical(a$severity, 1)
  expect_silent(validateDisturbanceTable(a, "applied"))
  L$cohortData[3, age := 100.5]
  expect_error(applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, plannedRows(pixelIndex = 9L), 1L),
               "age")
})
test_that("new pixel groups do not merge pixels whose other cohort columns differ", {
  L <- landscape()
  L$cohortData <- data.table::data.table(pixelGroup = c(1L, 2L),
    ecoregionGroup = factor(c("1_01", "1_01")), speciesCode = "Pinu_con",
    age = 60L, B = 6000L, prevMortality = c(1L, 2L))
  ev <- plannedRows(pixelIndex = c(1L, 9L), severity = 0.5)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(pgv[1] == pgv[9])
  expect_identical(out$cohortData[pixelGroup == pgv[1], prevMortality], 1L)
  expect_identical(out$cohortData[pixelGroup == pgv[9], prevMortality], 2L)
  expect_identical(out$cohortData[pixelGroup %in% pgv[c(1, 9)], B], c(3000L, 3000L))
})
test_that("extra pixelIndex and .cid columns in cohortData are kept", {
  L <- landscape()
  L$cohortData[, `:=`(pixelIndex = c(101L, 102L, 103L), .cid = c("a", "b", "c"))]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(names(out$cohortData), names(L$cohortData))
  cd <- out$cohortData
  expect_identical(cd[pixelGroup == pgv[1]][order(speciesCode), .cid], c("b", "a"))
  expect_identical(cd[pixelGroup == pgv[1]][order(speciesCode), pixelIndex], c(102L, 101L))
  expect_identical(cd[pixelGroup == pgv[9], .cid], "c")
  expect_identical(cd[pixelGroup == 1L, .cid], c("a", "b"))
  expect_identical(out$applied$pixelIndex, c(1L, 1L, 9L))
})
test_that("zero-stepped events are dropped and applied rows keep event order", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = c(9L, 1L, 9L), severity = c(0.02, 0.3, 0.3),
                    type = c("a", "b", "c"))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L, severityStep = 0.05)
  expect_identical(out$applied$type, c("b", "b", "c"))
  expect_identical(out$applied$pixelIndex, c(1L, 1L, 9L))
})
test_that("working column names in cohortData are refused", {
  L <- landscape(); L$cohortData[, .dtCid := 1L]
  expect_error(applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, plannedRows(), 1L),
               "\\.dtCid")
})
test_that("caller columns named like internal variables do not change results", {
  L <- landscape()
  L$cohortData[, `:=`(gone = 1L, alive = FALSE, changedPix = 0L)]
  ev <- plannedRows(pixelIndex = 9:16, severity = 1)
  ev[, `:=`(pgVals = 0L, severityStep = 0.9, .eid = 5L)]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  expect_identical(terra::values(out$pixelGroupMap, mat = FALSE)[9:16], rep(0L, 8))
  expect_false(2L %in% out$cohortData$pixelGroup)
  expect_equal(out$applied$removedB, rep(9000, 8))
})

# Review fix round 2.
twoPG <- function(...) {
  L <- landscape()
  L$cohortData <- data.table::data.table(pixelGroup = c(1L, 2L),
    ecoregionGroup = factor(c("1_01", "1_01")), speciesCode = "Pinu_con",
    age = 60L, B = 6000L)
  extra <- list(...)
  for (nm in names(extra)) data.table::set(L$cohortData, j = nm, value = extra[[nm]])
  L
}
test_that("values that would collide when pasted give different groups", {
  L <- twoPG(a1 = c("a b", "a"), a2 = c("c", "b c"))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(pgv[1] == pgv[9])
  expect_identical(out$cohortData[pixelGroup == pgv[1], c(a1, a2)], c("a b", "c"))
  expect_identical(out$cohortData[pixelGroup == pgv[9], c(a1, a2)], c("a", "b c"))
})
test_that("list columns count toward group identity and keep their values", {
  L <- twoPG(hist = list(c(1, 2), 3))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(pgv[1] == pgv[9])
  expect_identical(out$cohortData[pixelGroup == pgv[1], hist], list(c(1, 2)))
  expect_identical(out$cohortData[pixelGroup == pgv[9], hist], list(3))
  L2 <- twoPG(hist = list(3, 3))
  out2 <- applyDisturbanceEvents(L2$cohortData, L2$pixelGroupMap,
                                 plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv2 <- terra::values(out2$pixelGroupMap, mat = FALSE)
  expect_identical(pgv2[1], pgv2[9])
})
test_that("the LandR.assertions = TRUE path works", {
  op <- options(LandR.assertions = TRUE); on.exit(options(op))
  L <- twoPG(a1 = c("a b", "a"), a2 = c("c", "b c"), hist = list(1, 2))
  ev <- plannedRows(pixelIndex = c(1L, 2L, 9L, 10L, 3L), severity = c(0.5, 0.5, 0.5, 0.5, 0.2))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(pgv[1], pgv[2])
  expect_identical(pgv[9], pgv[10])
  expect_length(unique(pgv[c(1, 9, 3)]), 3L)
})
test_that("caller columns named after every local used inside [ ] do not change results", {
  locals <- c("changedPix", "alive", "idxCh", "idxAlive", "keepOld", "gone", "px",
              "firstPix", "ord", "wk", "curB", "newB", "newVals", "pgVals", "severityStep",
              "keep", "Bbefore", "Bafter", "kill", "i", "cid", "j", "other", "grpCols")
  L <- landscape()
  for (nm in locals) data.table::set(L$cohortData, j = nm, value = 0L)
  ev <- plannedRows(pixelIndex = c(1L, 9:16), severity = c(0.5, rep(1, 8)))
  for (nm in locals) data.table::set(ev, j = nm, value = 0L)
  ref <- applyDisturbanceEvents(landscape()$cohortData, L$pixelGroupMap, ev[, 1:11], 1L)
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  expect_identical(terra::values(out$pixelGroupMap), terra::values(ref$pixelGroupMap))
  expect_identical(out$applied, ref$applied)
  expect_identical(out$cohortData[, names(ref$cohortData), with = FALSE], ref$cohortData)
})
test_that("list column values are compared exactly, without type coercion", {
  L <- twoPG(hist = list(1L, "1"))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(pgv[1] == pgv[9])
  expect_identical(out$cohortData[pixelGroup == pgv[1], hist], list(1L))
  expect_identical(out$cohortData[pixelGroup == pgv[9], hist], list("1"))
})
test_that("list column doubles differing in the last bit give different groups", {
  x <- 1 + .Machine$double.eps
  L <- twoPG(hist = list(1, x))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(pgv[1] == pgv[9])
  expect_identical(out$cohortData[pixelGroup == pgv[1], hist], list(1))
  expect_identical(out$cohortData[pixelGroup == pgv[9], hist], list(x))
})
test_that("atomic double columns differing in the last bit give different groups", {
  x <- 1 + .Machine$double.eps
  L <- twoPG(d = c(1, x))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(1L, 9L), severity = 0.5), 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(pgv[1] == pgv[9])
  expect_identical(out$cohortData[pixelGroup == pgv[1], d], 1)
  expect_identical(out$cohortData[pixelGroup == pgv[9], d], x)
})

# Final review fixes.
test_that("integer B: applied severity is the fraction actually removed, through the CBM adapter", {
  L <- landscape(); L$cohortData[3, B := 3L]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 9L, severity = 0.15), 1L,
                                severityStep = 0.05)
  expect_identical(nrow(out$applied), 0L)
  expect_identical(out$cohortData, L$cohortData)
  expect_identical(terra::values(out$pixelGroupMap), terra::values(L$pixelGroupMap))
  expect_identical(nrow(toCBMDisturbanceEvents(out$applied)), 0L)

  L <- landscape(); L$cohortData[3, B := 10L]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(9L, 9L), severity = 0.14), 1L)
  expect_equal(out$applied$severity, c(0.1, 1 / 9))
  expect_equal(out$applied$removedB, c(1, 1))
  cbm <- toCBMDisturbanceEvents(out$applied)
  expect_identical(nrow(cbm), 1L)
  expect_identical(cbm$disturbance_type_id, cbmDisturbanceTypeID("thinning", 0.2))

  # a no-op hit among real ones is dropped; a removed cohort keeps severity 1
  L <- landscape(); L$cohortData[3, B := 3L]
  ev <- plannedRows(pixelIndex = c(9L, 9L), severity = c(0.15, 0.9), type = c("thinning", "wildfire"))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L)
  expect_identical(out$applied$type, "wildfire")
  expect_equal(out$applied$severity, 1)
  expect_equal(out$applied$removedB, 3)
})
test_that("double B: applied severity stays the stepped severity", {
  L <- landscape(); L$cohortData[, B := as.numeric(B)]; L$cohortData[3, B := 10]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = c(9L, 9L), severity = 0.14), 1L)
  expect_identical(out$applied$severity, c(0.14, 0.14))
})
test_that("a fully depleted cohort is removed even with minB = 0", {
  L <- landscape()
  ev <- plannedRows(pixelIndex = c(9L, 9L), severity = c(1, 0.3), type = c("wildfire", "thinning"))
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap, ev, 1L, minB = 0)
  expect_identical(terra::values(out$pixelGroupMap, mat = FALSE)[9], 0L)
  expect_identical(out$applied$type, "wildfire")
  expect_equal(out$applied$severity, 1)
  expect_equal(out$applied$removedB, 9000)
  expect_false(any(out$cohortData$B == 0))
  # integer B rounded to 0 at minB = 0
  L <- landscape(); L$cohortData[3, B := 1L]
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 9L, severity = 0.6), 1L, minB = 0)
  expect_identical(terra::values(out$pixelGroupMap, mat = FALSE)[9], 0L)
  expect_equal(out$applied$severity, 1)
  expect_equal(out$applied$removedB, 1)
})
test_that("map values that are not cohortData pixel groups are preserved, not coerced", {
  cd <- data.table::data.table(pixelGroup = 1L, ecoregionGroup = factor("1_01"),
                               speciesCode = "Pinu_con", age = 60L, B = 6000L)
  m <- terra::rast(nrows = 1, ncols = 3, vals = c(1, 2147483650, 1))
  expect_no_warning(out <- applyDisturbanceEvents(cd, m, plannedRows(pixelIndex = 1L), 1L))
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_identical(v[2:3], c(2147483650, 1))
  expect_false(is.na(v[1]) || v[1] == 1)
  expect_identical(nrow(out$applied), 1L)
  expect_true(v[1] %in% out$cohortData$pixelGroup)

  m2 <- terra::rast(nrows = 1, ncols = 3, vals = c(1.8, 1, 0))
  out2 <- applyDisturbanceEvents(cd, m2, plannedRows(pixelIndex = c(1L, 3L)), 1L)
  expect_identical(nrow(out2$applied), 0L)
  expect_identical(terra::values(out2$pixelGroupMap), terra::values(m2))
  expect_identical(out2$cohortData, cd)
  # an unmatched fractional cell is kept when another cell changes
  out3 <- applyDisturbanceEvents(cd, m2, plannedRows(pixelIndex = 2L), 1L)
  expect_identical(terra::values(out3$pixelGroupMap, mat = FALSE)[c(1, 3)], c(1.8, 0))
})
test_that("new pixel groups beyond the integer range stop before returning", {
  cd <- data.table::data.table(pixelGroup = 1L, ecoregionGroup = factor("1_01"),
                               speciesCode = "Pinu_con", age = 60L, B = 6000L)
  m <- terra::rast(nrows = 1, ncols = 3, vals = c(1L, .Machine$integer.max, 1L))
  for (rg in c(TRUE, FALSE))
    expect_error(applyDisturbanceEvents(cd, m, plannedRows(pixelIndex = 1L), 1L, regroup = rg),
                 "integer range")
})
