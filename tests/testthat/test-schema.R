test_that("schema columns and classes", {
  p <- disturbanceTableColumns("planned")
  expect_identical(names(p), c("year", "pixelIndex", "speciesCode", "ageMin", "ageMax",
                               "severity", "severityBasis", "type", "source", "stage",
                               "prescription"))
  a <- disturbanceTableColumns("applied")
  expect_identical(names(a), c(names(p), "age", "removedB"))
  dt <- newDisturbanceTable("applied")
  expect_s3_class(dt, "data.table")
  expect_identical(nrow(dt), 0L)
  expect_identical(vapply(dt, function(x) class(x)[1], ""), a)
  expect_identical(a, c(year = "integer", pixelIndex = "integer", speciesCode = "character",
                        ageMin = "integer", ageMax = "integer", severity = "numeric",
                        severityBasis = "character", type = "character",
                        source = "character", stage = "character",
                        prescription = "character", age = "integer",
                        removedB = "numeric"))
  expect_identical(disturbanceTableColumns(), p)
})
