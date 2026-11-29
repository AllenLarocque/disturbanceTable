# A 4 x 4 landscape: pixelGroup 1 on pixels 1-8, pixelGroup 2 on pixels 9-16.
# pixelGroup 1: Pinu_con age 60 B 6000 and Pice_gla age 30 B 2000;
# pixelGroup 2: Pinu_con age 100 B 9000. B is integer, as in LandR's cohortData.
landscape <- function() {
  pixelGroupMap <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400,
                               ymin = 0, ymax = 400, vals = rep(1:2, each = 8L),
                               names = "pixelGroup")
  cohortData <- data.table::data.table(
    pixelGroup = c(1L, 1L, 2L),
    ecoregionGroup = factor(rep("1_01", 3L)),
    speciesCode = c("Pinu_con", "Pice_gla", "Pinu_con"),
    age = c(60L, 30L, 100L),
    B = c(6000L, 2000L, 9000L)
  )
  list(pixelGroupMap = pixelGroupMap, cohortData = cohortData)
}

# A valid planned disturbance table; any column can be overridden through `...`.
plannedRows <- function(...) {
  dt <- data.table::data.table(year = 1L, pixelIndex = 1L, speciesCode = NA_character_,
    ageMin = NA_integer_, ageMax = NA_integer_, severity = 0.3, severityBasis = "biomass",
    type = "thinning", source = "test", stage = "planned", prescription = NA_character_)
  args <- list(...)
  if (length(args)) {
    n <- max(lengths(args), nrow(dt))
    dt <- dt[rep(1L, n)]
    dt[, names(args) := args]
  }
  dt
}

# A valid applied disturbance table; any column can be overridden through `...`.
appliedRows <- function(...) {
  dt <- data.table::data.table(year = 1L, pixelIndex = 1L, speciesCode = "Pinu_con",
    ageMin = NA_integer_, ageMax = NA_integer_, severity = 0.3, severityBasis = "biomass",
    type = "thinning", source = "test", stage = "applied", prescription = NA_character_,
    age = 60L, removedB = 1800)
  args <- list(...)
  if (length(args)) {
    n <- max(lengths(args), nrow(dt))
    dt <- dt[rep(1L, n)]
    dt[, names(args) := args]
  }
  dt
}
