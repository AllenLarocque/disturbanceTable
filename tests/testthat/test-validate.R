planned <- function(...) {
  dt <- data.table::data.table(year = 1L, pixelIndex = 5L, speciesCode = "Pinu_con",
    ageMin = 40L, ageMax = 120L, severity = 0.3, severityBasis = "biomass",
    type = "thinning", source = "test", stage = "planned", prescription = NA_character_)
  if (...length()) dt[, names(list(...)) := list(...)]
  dt
}
test_that("valid planned table passes", expect_silent(validateDisturbanceTable(planned())))
test_that("NA species and ages mean all", expect_silent(validateDisturbanceTable(
  planned(speciesCode = NA_character_, ageMin = NA_integer_, ageMax = NA_integer_))))
test_that("bad values stop with column and row", {
  expect_error(validateDisturbanceTable(planned(severity = 1.2)), "severity.*row 1")
  expect_error(validateDisturbanceTable(planned(severity = NA_real_)), "severity.*row 1")
  expect_error(validateDisturbanceTable(planned(ageMin = 130L)), "ageMin.*ageMax.*row 1")
  expect_error(validateDisturbanceTable(planned(severityBasis = "stems")), "severityBasis.*row 1")
  expect_error(validateDisturbanceTable(planned()[, type := NULL]), "missing.*type")
})
test_that("applied rows need age and removedB", {
  expect_error(validateDisturbanceTable(planned(stage = "applied"), "applied"), "missing.*age")
})
test_that("regenPrescriptions", {
  rp <- data.table::data.table(prescription = c("natural", "pl_improved"),
    speciesMix = list(numeric(0), c(Pinu_con = 1)), regenDelay = c(0L, 1L))
  expect_silent(validateRegenPrescriptions(rp))
  expect_error(validateRegenPrescriptions(rp[2]), "natural")
  rp2 <- data.table::copy(rp); rp2$speciesMix[[2]] <- c(Pinu_con = 0.6)
  expect_error(validateRegenPrescriptions(rp2), "sum to 1")
})

test_that("extra checks: coercion, copy, whole numbers, regen details", {
  dt <- planned(year = 3, pixelIndex = 7)
  out <- validateDisturbanceTable(dt)
  expect_type(out$year, "integer"); expect_type(dt$year, "double")
  expect_error(validateDisturbanceTable(planned(year = 1.5)), "year.*row 1")
  expect_error(validateDisturbanceTable(planned(ageMin = 50L, ageMax = 40L)), "ageMin.*ageMax")
  expect_error(validateDisturbanceTable(planned(severity = 0.1)[, year := "a"]), "year")
  rp <- data.table::data.table(prescription = "natural", speciesMix = list(numeric(0)),
    regenDelay = 0L, provenance_LandR = "x")
  expect_silent(validateRegenPrescriptions(rp))
  expect_error(validateRegenPrescriptions(data.table::copy(rp)[, regenDelay := -1L]), "regenDelay")
  expect_error(validateRegenPrescriptions(rp[, prescription := NULL]), "missing.*prescription")
  rp3 <- data.table::data.table(prescription = c("natural", "a"),
    speciesMix = list(numeric(0), c(0.5, 0.5)), regenDelay = c(0L, 0L))
  expect_error(validateRegenPrescriptions(rp3), "speciesMix.*named")
})

test_that("fix round 1: range, bare NA, applied rows", {
  expect_error(validateDisturbanceTable(planned(ageMax = 2147483648)), "ageMax.*row 1")
  expect_error(validateDisturbanceTable(planned(pixelIndex = 2^31)), "pixelIndex.*row 1")
  expect_silent(validateDisturbanceTable(planned(ageMin = NA, ageMax = NA, speciesCode = NA)))
  out <- validateDisturbanceTable(planned(ageMin = NA, ageMax = NA))
  expect_type(out$ageMin, "integer"); expect_true(is.na(out$ageMin))
  expect_error(validateDisturbanceTable(planned(severity = NA)),
               "severity.*first bad value at row 1")
  ap <- planned(stage = "applied")[, `:=`(age = 50L, removedB = 12.5)]
  expect_silent(validateDisturbanceTable(ap, "applied"))
  expect_error(validateDisturbanceTable(ap[, age := NULL], "applied"), "missing.*age")
  ap2 <- planned(stage = "applied")[, age := 50L]
  expect_error(validateDisturbanceTable(ap2, "applied"), "missing.*removedB")
  expect_error(validateDisturbanceTable(list(1)), "data.frame or data.table")
})

test_that("fix round 2: first invalid row for either reason", {
  expect_error(validateDisturbanceTable(
    data.table::rbindlist(list(planned(), planned()))[, ageMax := c(2^31, 1.5)]),
    "ageMax.*row 1")
})

test_that("final review: duplicated names, missing year, bad pixelIndex", {
  expect_error(validateDisturbanceTable(cbind(planned(), severity = 2)), "duplicated.*severity")
  expect_error(validateDisturbanceTable(planned(year = NA_integer_)), "year.*row 1")
  expect_error(validateDisturbanceTable(
    data.table::rbindlist(list(planned(), planned()))[, year := c(1L, NA)]), "year.*row 2")
  expect_error(validateDisturbanceTable(planned(pixelIndex = NA_integer_)), "pixelIndex.*row 1")
  expect_error(validateDisturbanceTable(planned(pixelIndex = 0L)), "pixelIndex.*row 1")
  expect_error(validateDisturbanceTable(planned(pixelIndex = -2L)), "pixelIndex.*row 1")
  ap <- appliedRows(year = NA_integer_, pixelIndex = 0L)
  expect_error(toCBMDisturbanceEvents(ap), "year|pixelIndex")
  expect_silent(validateDisturbanceTable(
    planned(speciesCode = NA_character_, ageMin = NA_integer_, ageMax = NA_integer_)))
  rp <- data.table::data.table(prescription = "natural", speciesMix = list(numeric(0)),
                               regenDelay = 0L)
  expect_error(validateRegenPrescriptions(cbind(rp, regenDelay = 1L)), "duplicated.*regenDelay")
})
