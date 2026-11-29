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
