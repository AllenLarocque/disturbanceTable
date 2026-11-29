test_that("verified type ids", {
  expect_identical(cbmDisturbanceTypeID("naturalMortality", 0.30), 170L)
  expect_identical(cbmDisturbanceTypeID("thinning", 0.30), 185L)
  expect_identical(cbmDisturbanceTypeID("wildfire", 1), 1L)
  expect_identical(cbmDisturbanceTypeID("MPB", 0.30), 170L)
  expect_warning(id <- cbmDisturbanceTypeID("rootRot", 0.3), "no CBM type")
  expect_true(is.na(id))
})
test_that("adapter columns and collapse", {
  ap <- appliedRows(pixelIndex = c(9L, 9L), speciesCode = "Pinu_con", age = 100L,
                    severity = c(0.3, 0.3), type = c("naturalMortality", "thinning"),
                    removedB = c(2700, 1890))
  out <- toCBMDisturbanceEvents(ap)
  expect_identical(names(out), c("year", "pixelIndex", "speciesCode", "age",
                                 "disturbance_type_id", "disturbance_order", "name"))
  expect_identical(nrow(out), 1L)
  expect_identical(out$disturbance_type_id, cbmDisturbanceTypeID("naturalMortality", 0.5))
  expect_identical(out$disturbance_order, 0L)
})

test_that("cbmTypeLookup has the documented shape", {
  lk <- cbmTypeLookup
  expect_identical(names(lk), c("type", "severityPct", "disturbance_type_id", "name"))
  expect_type(lk$type, "character")
  expect_type(lk$severityPct, "integer")
  expect_type(lk$disturbance_type_id, "integer")
  expect_type(lk$name, "character")
  expect_true(all(lk$severityPct %in% seq(5L, 100L, by = 5L)))
  expect_false(anyDuplicated(lk[, c("type", "severityPct")]) > 0L)
  expect_setequal(unique(lk$type), c("naturalMortality", "thinning", "clearcut", "wildfire"))
  expect_identical(lk[type == "thinning", severityPct], seq(10L, 100L, by = 5L))
  expect_identical(lk[type == "naturalMortality", severityPct], seq(5L, 100L, by = 5L))
})

test_that("type ids by bin and the rounding to 5 % bins", {
  expect_identical(cbmDisturbanceTypeID("naturalMortality", c(0.05, 0.95)), c(165L, 183L))
  expect_identical(cbmDisturbanceTypeID("thinning", c(0.10, 0.75, 0.85)), c(203L, 194L, 197L))
  expect_identical(cbmDisturbanceTypeID("thinning", 0.97), 196L) # 97 % clear-cut, bin 95
  expect_identical(cbmDisturbanceTypeID("clearcut", 1), 204L)
  # ruling: no 100 % removal is dropped; missing thinning bins round down
  expect_identical(cbmDisturbanceTypeID("naturalMortality", 1), 200L)
  expect_identical(cbmDisturbanceTypeID(c("MPB", "budworm", "insect"), 1), rep(200L, 3L))
  expect_identical(cbmDisturbanceTypeID("thinning", 1), 204L)
  expect_identical(cbmDisturbanceTypeID("thinning", 0.8), 194L)
  expect_identical(cbmDisturbanceTypeID("thinning", 0.9), 197L)
  expect_identical(cbmDisturbanceTypeID("thinning", 0.95), 196L)
  # 0.32 rounds to 0.30, 0.33 to 0.35
  expect_identical(cbmDisturbanceTypeID("thinning", c(0.32, 0.33)), c(185L, 186L))
  # vectorised over type and severity
  expect_identical(cbmDisturbanceTypeID(c("thinning", "naturalMortality"), 0.3), c(185L, 170L))
})

test_that("insects and partial wildfire map to natural mortality without warning", {
  expect_no_warning(ids <- cbmDisturbanceTypeID(c("insect", "MPB", "budworm", "wildfire"), 0.4))
  expect_identical(ids, rep(172L, 4L))
  expect_identical(cbmDisturbanceTypeID("wildfire", 0.98), 1L) # rounds to 100 %
})

test_that("bins and types with no CBM type give NA with a warning", {
  expect_warning(id <- cbmDisturbanceTypeID("thinning", 0.05), "no CBM type")
  expect_true(is.na(id))
  expect_warning(id <- cbmDisturbanceTypeID("thinning", 0.02), "no CBM type") # rounds to 0
  expect_true(is.na(id))
  expect_warning(id <- cbmDisturbanceTypeID("clearcut", 0.5), "no CBM type")
  expect_true(is.na(id))
  expect_warning(id <- cbmDisturbanceTypeID("somethingElse", 0.5), "no CBM type")
  expect_true(is.na(id))
  expect_warning(ids <- cbmDisturbanceTypeID(c("rootRot", "thinning"), 0.3), "no CBM type")
  expect_identical(ids, c(NA_integer_, 185L))
})

test_that("typed NAs keep their positions with one warning", {
  w <- character(0)
  ids <- withCallingHandlers(
    cbmDisturbanceTypeID(c("thinning", NA_character_, "naturalMortality", "thinning"),
                         c(0.3, 0.3, NA_real_, 0.5)),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_identical(ids, c(185L, NA_integer_, NA_integer_, 189L))
  expect_length(w, 1L)
  expect_match(w, "2 value\\(s\\) with no CBM type")
})

test_that("cbmDisturbanceTypeID checks its arguments", {
  expect_error(cbmDisturbanceTypeID(1, 0.3), "type")
  expect_error(cbmDisturbanceTypeID("thinning", "a"), "severity")
  expect_error(cbmDisturbanceTypeID(c("a", "b", "c"), c(0.1, 0.2)), "length")
  expect_identical(cbmDisturbanceTypeID(character(0), numeric(0)), integer(0))
})

test_that("disturbance_order counts from startOrder within pixel and year", {
  ap <- appliedRows(year = c(1L, 1L, 1L, 2L), pixelIndex = c(9L, 9L, 3L, 9L),
                    speciesCode = c("Pinu_con", "Pice_gla", "Pinu_con", "Pinu_con"),
                    age = c(100L, 30L, 60L, 100L), severity = 0.3,
                    type = "thinning", removedB = 100)
  expect_warning(out <- toCBMDisturbanceEvents(ap, startOrder = 2L), "classifier")
  expect_identical(out$year, c(1L, 1L, 1L, 2L))
  expect_identical(out$pixelIndex, c(3L, 9L, 9L, 9L))
  expect_identical(out$speciesCode, c("Pinu_con", "Pice_gla", "Pinu_con", "Pinu_con"))
  expect_identical(out$disturbance_order, c(2L, 2L, 3L, 2L))
  expect_identical(out$name, rep("30% commercial thinning", 4L))
  expect_warning(out0 <- toCBMDisturbanceEvents(ap), "classifier")
  expect_identical(out0$disturbance_order, c(0L, 0L, 1L, 0L))
  expect_error(toCBMDisturbanceEvents(ap, startOrder = -1L), "startOrder")
  expect_error(toCBMDisturbanceEvents(ap, startOrder = 1.5), "startOrder")
})

test_that("disturbance_order does not overflow the integer range", {
  big <- .Machine$integer.max
  out <- toCBMDisturbanceEvents(appliedRows(), startOrder = big)
  expect_identical(out$disturbance_order, big)
  ap <- appliedRows(pixelIndex = c(1L, 2L, 2L), age = c(60L, 60L, 30L))
  expect_error(toCBMDisturbanceEvents(ap, startOrder = big), "integer")
  expect_warning(outB <- toCBMDisturbanceEvents(ap, startOrder = big - 1L), "classifier")
  expect_identical(outB$disturbance_order, c(big - 1L, big - 1L, big))
})

test_that("collapse takes the type of the largest removedB, first on ties", {
  ap <- appliedRows(severity = c(0.2, 0.2), type = c("thinning", "naturalMortality"),
                    removedB = c(500, 500))
  out <- toCBMDisturbanceEvents(ap)
  expect_identical(out$disturbance_type_id, cbmDisturbanceTypeID("thinning", 0.36))
  ap$removedB[2] <- 501
  expect_identical(toCBMDisturbanceEvents(ap)$disturbance_type_id, 171L) # 36 % -> 35 % mortality
})

test_that("a cohort removed by the minimum-biomass rule reaches CBM", {
  ap <- appliedRows(severity = c(1, 1, 1), pixelIndex = 1:3,
                    type = c("thinning", "MPB", "wildfire"))
  expect_no_warning(out <- toCBMDisturbanceEvents(ap))
  expect_identical(out$disturbance_type_id, c(204L, 200L, 1L))
})

test_that("rows with no CBM type are dropped with one warning", {
  ap <- appliedRows(pixelIndex = 1:3, type = c("rootRot", "thinning", "rootRot"))
  expect_warning(out <- toCBMDisturbanceEvents(ap), "2 .*no CBM type")
  expect_identical(out$pixelIndex, 2L)
  expect_false(anyNA(out$disturbance_type_id))
  w <- 0L
  withCallingHandlers(toCBMDisturbanceEvents(ap),
                      warning = function(cnd) { w <<- w + 1L; invokeRestart("muffleWarning") })
  expect_identical(w, 1L)
})

test_that("zero rows give zero rows with the exact columns and classes", {
  out <- toCBMDisturbanceEvents(newDisturbanceTable("applied"))
  expect_identical(nrow(out), 0L)
  expect_identical(vapply(out, class, ""),
                   c(year = "integer", pixelIndex = "integer", speciesCode = "character",
                     age = "integer", disturbance_type_id = "integer",
                     disturbance_order = "integer", name = "character"))
  ap <- appliedRows(type = "rootRot")
  expect_warning(out <- toCBMDisturbanceEvents(ap), "no CBM type")
  expect_identical(nrow(out), 0L)
  expect_identical(names(out), c("year", "pixelIndex", "speciesCode", "age",
                                 "disturbance_type_id", "disturbance_order", "name"))
})

test_that("the adapter accepts only applied rows", {
  expect_error(toCBMDisturbanceEvents(plannedRows()), "missing column")
  ap <- appliedRows(stage = "planned")
  expect_error(toCBMDisturbanceEvents(ap), "applied")
})

test_that("cbmDisturbanceTypeID rejects severities outside [0, 1]", {
  expect_error(cbmDisturbanceTypeID("wildfire", 2), "severity.*\\[0, 1\\]")
  expect_error(cbmDisturbanceTypeID("thinning", c(0.3, -0.1)), "severity.*row 2")
  expect_warning(id <- cbmDisturbanceTypeID("thinning", NA_real_), "no CBM type")
  expect_true(is.na(id))
})

test_that("several partial rows in one pixel-year warn about the shared classifier", {
  L <- landscape()
  out <- applyDisturbanceEvents(L$cohortData, L$pixelGroupMap,
                                plannedRows(pixelIndex = 1L, severity = 0.3), 1L)
  expect_warning(cbm <- toCBMDisturbanceEvents(out$applied),
                 "1 pixel-year.*growth-curve classifier")
  expect_identical(nrow(cbm), 2L)
  expect_identical(cbm$disturbance_order, 0:1)
  ap <- appliedRows(pixelIndex = c(1L, 1L, 2L, 2L, 3L), age = c(60L, 30L, 60L, 30L, 60L),
                    speciesCode = c("Pinu_con", "Pice_gla")[c(1, 2, 1, 2, 1)])
  w <- character(0)
  withCallingHandlers(toCBMDisturbanceEvents(ap), warning = function(cnd) {
    w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning")
  })
  expect_length(w, 1L)
  expect_match(w, "^2 pixel-year")
  # one partial and one stand-replacing row, or partial rows in different pixels: no warning
  expect_no_warning(toCBMDisturbanceEvents(appliedRows(age = c(60L, 30L), severity = c(0.3, 1))))
  expect_no_warning(toCBMDisturbanceEvents(appliedRows(pixelIndex = 1:2)))
})
