# landscape(): pixelGroup 1 (Pinu_con 60 B 6000, Pice_gla 30 B 2000) on pixels 1-8,
# pixelGroup 2 (Pinu_con 100 B 9000) on pixels 9-16.
burnMap <- function(pixelGroupMap, burned, other = NA) {
  vals <- rep(other, terra::ncell(pixelGroupMap))
  vals[burned] <- 1
  terra::rast(pixelGroupMap, vals = vals)
}

test_that("one applied row per cohort on each burned cell", {
  ls <- landscape()
  out <- recordBurn(ls$cohortData, ls$pixelGroupMap, burnMap(ls$pixelGroupMap, c(2L, 10L)),
                    currentTime = 2025, source = "scfmSpread")
  expect_identical(names(out), names(disturbanceTableColumns("applied")))
  expect_identical(out$pixelIndex, c(2L, 2L, 10L))
  expect_identical(out$speciesCode, c("Pice_gla", "Pinu_con", "Pinu_con"))
  expect_identical(out$age, c(30L, 60L, 100L))
  expect_identical(out$removedB, c(2000, 6000, 9000))
  expect_true(all(out$year == 2025L & out$severity == 1 & out$severityBasis == "biomass" &
                    out$type == "wildfire" & out$source == "scfmSpread" & out$stage == "applied"))
  expect_true(all(is.na(out$ageMin) & is.na(out$ageMax) & is.na(out$prescription)))
  expect_silent(validateDisturbanceTable(out, "applied"))
})

test_that("scfm (1/0/NA) and fireSense (1/NA) burn maps give the same rows", {
  ls <- landscape()
  scfm <- burnMap(ls$pixelGroupMap, c(1L, 16L), other = 0)
  scfm[3] <- NA
  fs <- burnMap(ls$pixelGroupMap, c(1L, 16L))
  expect_identical(recordBurn(ls$cohortData, ls$pixelGroupMap, scfm, 1),
                   recordBurn(ls$cohortData, ls$pixelGroupMap, fs, 1))
})

test_that("a year without fire adds no rows and changes nothing", {
  ls <- landscape()
  prior <- appliedRows(year = 2024L, source = "disturbanceApply_LandR")
  allNA <- burnMap(ls$pixelGroupMap, integer())
  zeros <- burnMap(ls$pixelGroupMap, integer(), other = 0)
  expect_identical(recordBurn(ls$cohortData, ls$pixelGroupMap, allNA, 2025, prior),
                   validateDisturbanceTable(prior, "applied"))
  expect_identical(recordBurn(ls$cohortData, ls$pixelGroupMap, zeros, 2025, prior),
                   validateDisturbanceTable(prior, "applied"))
  expect_identical(nrow(recordBurn(ls$cohortData, ls$pixelGroupMap, allNA, 2025)), 0L)
})

test_that("fire rows are appended to existing applied rows, keeping their columns", {
  ls <- landscape()
  prior <- appliedRows(year = 2025L, pixelIndex = 5L, source = "disturbanceApply_LandR")
  prior[, note := "harvest"]
  out <- recordBurn(ls$cohortData, ls$pixelGroupMap, burnMap(ls$pixelGroupMap, 9L), 2025, prior)
  expect_identical(nrow(out), 2L)
  expect_identical(out$source, c("disturbanceApply_LandR", "fire"))
  expect_identical(out$note, c("harvest", NA))
})

test_that("burned cells with no cohorts give one empty row; cells off the landscape none", {
  ls <- landscape()
  pgm <- ls$pixelGroupMap
  pgm[3] <- 0L   # forest without cohorts
  pgm[4] <- 7L   # a pixel group with no cohortData rows
  pgm[5] <- NA   # off the landscape
  out <- recordBurn(ls$cohortData, pgm, burnMap(pgm, 3:5), 2025)
  expect_identical(out$pixelIndex, 3:4)
  expect_true(all(is.na(out$speciesCode) & is.na(out$age) & out$removedB == 0 & out$severity == 1))
})

test_that("cohortData and pixelGroupMap are not changed", {
  ls <- landscape()
  cd <- data.table::copy(ls$cohortData)
  pgmVals <- terra::values(ls$pixelGroupMap, mat = FALSE)
  recordBurn(ls$cohortData, ls$pixelGroupMap, burnMap(ls$pixelGroupMap, 1:16), 2025)
  expect_identical(ls$cohortData, cd)
  expect_identical(terra::values(ls$pixelGroupMap, mat = FALSE), pgmVals)
})

test_that("factor speciesCode and a data.frame cohortData work", {
  ls <- landscape()
  cd <- as.data.frame(ls$cohortData)
  cd$speciesCode <- factor(cd$speciesCode)
  out <- recordBurn(cd, ls$pixelGroupMap, burnMap(ls$pixelGroupMap, 1L), 2025)
  expect_identical(out$speciesCode, c("Pice_gla", "Pinu_con"))
})

test_that("bad inputs stop with a clear message", {
  ls <- landscape()
  b <- burnMap(ls$pixelGroupMap, 1L)
  other <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 400, ymin = 0, ymax = 400, vals = 1)
  expect_error(recordBurn(ls$cohortData, ls$pixelGroupMap, other, 1), "grid of pixelGroupMap")
  expect_error(recordBurn(ls$cohortData, ls$pixelGroupMap, b, 1.5), "whole number")
  expect_error(recordBurn(ls$cohortData, ls$pixelGroupMap, b, c(1, 2)), "whole number")
  expect_error(recordBurn(ls$cohortData[, -"B"], ls$pixelGroupMap, b, 1), "missing column.*B")
  expect_error(recordBurn(ls$cohortData, terra::values(ls$pixelGroupMap), b, 1), "SpatRaster")
  expect_error(recordBurn(ls$cohortData, ls$pixelGroupMap, b, 1, source = NA_character_), "source")
  expect_error(recordBurn(ls$cohortData, ls$pixelGroupMap, b, 1,
                          appliedDisturbances = data.frame(x = 1)), "missing column")
})
