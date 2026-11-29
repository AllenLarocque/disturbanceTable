test_that("severity 1 removes the same cohorts as processPartialDist", {
  skip_if_not_installed("disturbanceMgmt")
  L <- landscape()
  loc <- L$pixelGroupMap; loc[] <- NA; loc[1:4] <- 1
  # processPartialDist reads ageMin/ageMax from the table when it has them; the
  # arguments are given too so both functions see the same rule (40 to 120).
  ref <- disturbanceMgmt::processPartialDist(L$cohortData,
    data.table::data.table(speciesCode = "Pinu_con", distYear = 1L, ageMin = 40L, ageMax = 120L),
    L$pixelGroupMap, replanting = FALSE, currentTime = 1L, partialDistLoc = loc,
    ageMin = 40L, ageMax = 120L)
  ours <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
    plannedRows(pixelIndex = 1:4, speciesCode = "Pinu_con", ageMin = 40L, ageMax = 120L,
                severity = 1), 1L, regroup = FALSE)
  perPixel <- function(o) {
    v <- terra::values(o$pixelGroupMap, mat = FALSE)
    data.table::data.table(pixelIndex = 1:16, pixelGroup = v)[o$cohortData, on = "pixelGroup",
      allow.cartesian = TRUE][order(pixelIndex, speciesCode, age), .(pixelIndex, speciesCode, age, B)]
  }
  expect_equal(perPixel(ours), perPixel(ref))
})
