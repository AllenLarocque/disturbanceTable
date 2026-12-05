# disturbanceTable 0.2.0

* `recordBurn()`: records a fire module's burn map (`rstCurrentBurn`, values
  above 0 burned) as applied `"wildfire"` rows, one per cohort burned
  (severity 1, `removedB` the cohort's biomass), appended to an applied table.
  Record only: the fire's effects on the cohorts stay with the fire-effects
  step (e.g. `LandR::FireDisturbance()`), so it is called just before that
  step. Works with both the scfm (1/0/NA) and fireSense (1/NA) burn maps.

# disturbanceTable 0.1.0

First release.

* `disturbanceTableColumns()` and `newDisturbanceTable()`: the shared table of
  planned and applied disturbance rows.
* `validateDisturbanceTable()` and `validateRegenPrescriptions()`, with
  `regenPrescriptionsColumns()` for the regeneration prescription table.
* `stepSeverity()` and `combineSeverity()`: rounding of severity to a grid and
  combination of independent severities.
* `applyDisturbanceEvents()`: partial within-cohort disturbance of LandR
  `cohortData` and `pixelGroupMap`, returning the applied rows. At severity 1 it
  is tested equivalent to `disturbanceMgmt`.
* `mergeIdenticalPixelGroups()`: merge pixel groups whose cohorts are identical.
* `cbmTypeLookup`, `cbmDisturbanceTypeID()` and `toCBMDisturbanceEvents()`:
  adapter from applied rows to CBM disturbance events.
