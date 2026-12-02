# disturbanceTable

A shared disturbance-event table, plus partial within-cohort disturbance, for
LandR-style forest models (cohorts in pixel groups).

- One `data.table` holds **planned** rows (rules written by planners such as
  harvest, fire or insect modules) and **applied** rows (one per cohort hit,
  written only by the apply step).
- `applyDisturbanceEvents()` removes a fraction of the biomass of each matching
  cohort, regroups pixels, and returns the applied rows.
- `toCBMDisturbanceEvents()` turns applied rows into CBM disturbance events.
- `recordBurn()` records a fire module's burn map (`rstCurrentBurn`) as applied
  wildfire rows, so readers of applied rows see the fire. It records only; call
  it just before the fire-effects step (e.g. `LandR::FireDisturbance()`).

## Install

```r
Require::Install("AllenLarocque/disturbanceTable")
# or
remotes::install_github("AllenLarocque/disturbanceTable")
```

`disturbanceMgmt` and `RSQLite` are only in Suggests (used by tests and by
rebuilding the CBM lookup).

## Example

```r
library(data.table)
library(disturbanceTable)

pixelGroupMap <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 1L, 2L, 2L))
cohortData <- data.table(pixelGroup = c(1L, 2L), ecoregionGroup = factor("1_01"),
                         speciesCode = "Pinu_con", age = c(60L, 100L),
                         B = c(6000L, 9000L))

events <- newDisturbanceTable("planned")
events <- rbind(events, data.table(
  year = 1L, pixelIndex = 1L, speciesCode = "Pinu_con",
  ageMin = NA_integer_, ageMax = NA_integer_, severity = 0.3,
  severityBasis = "biomass", type = "thinning", source = "example",
  stage = "planned", prescription = NA_character_))

out <- applyDisturbanceEvents(cohortData, pixelGroupMap, events,
                              currentTime = 1L, severityStep = 0.05)
out$applied                       # what happened
toCBMDisturbanceEvents(out$applied)  # for CBM
```

## The table

Columns of both stages (`?disturbanceTableColumns` has the full schema,
including the applied-only columns `age` and `removedB`):

| Column | Meaning |
|---|---|
| `year`, `pixelIndex` | when and where |
| `speciesCode`, `ageMin`, `ageMax` | which cohorts (`NA` = all / no limit) |
| `severity`, `severityBasis` | amount removed, 0 to 1. `"biomass"`: fraction of live aboveground biomass removed from each matching cohort. `"area"`: share of the pixel's area treated, converted by default to the same fraction removed from each matching cohort |
| `type`, `source` | what kind of disturbance, and which module wrote it |
| `stage` | `"planned"` or `"applied"` |
| `prescription` | regeneration prescription id (`NA` = natural) |

## Severity

Severity is stored continuous. Rounding happens only in the apply step, through
`severityStep` (`stepSeverity()`; `NA` keeps the exact value). A severity of 0
after stepping is not a hit: no applied row, and the pixel keeps its group.
Several events on one cohort compound (`combineSeverity()`). A cohort left with
less than `minB` is removed whole, and its applied row records severity 1.

Pixel groups: only pixels whose cohorts changed get new groups, and they share
one only when their whole cohort state is identical. Regrouping
(`regroup = TRUE`, the default) runs only in calls that change a pixel;
`mergeIdenticalPixelGroups()` tidies an existing map. With `regroup = TRUE`,
merging identical groups can renumber pixels whose own cohorts were not
touched (they may move into a smaller identical group number). Use
`regroup = FALSE` to keep untouched pixels' group IDs.

## CBM limits

The CBM adapter has known approximations (see `?cbmDisturbanceTypeID`). For CBM
runs, call `applyDisturbanceEvents()` with `severityStep = 0.05`, so the biomass
LandR removes uses the same 5 % bins as the CBM types.

- Severity is binned to 5 % steps.
- CBM has no disturbance type for root rot, so those rows are dropped with a
  warning. Partial fire maps to generic natural mortality, since CBM has no
  partial-fire type.
- Bins without their own CBM type round as documented (for example 80 %
  thinning uses 75 % commercial thinning).
- Partial (non-lethal) severities in a LandR-CBM run need two changes in
  [`PredictiveEcology/LandRCBM_split3pools`](https://github.com/PredictiveEcology/LandRCBM_split3pools).
  Today CBM resets a disturbed cohort's age to 0, so the surviving LandR cohort
  no longer matches its CBM cohort by pixel, species and age. And disturbed
  cohorts are all given the same growth-curve classifier, so cohorts in one
  pixel cannot receive different severities. Until then, treat these as current
  limitations of the integration.

## Relation to other packages

- [`camillegiuliano/disturbanceMgmt`](https://github.com/camillegiuliano/disturbanceMgmt):
  equivalence at severity 1 is tested. This package adds partial severity, the
  shared table, regrouping and the CBM adapter.
- [LandR](https://github.com/PredictiveEcology/LandR):
  `applyDisturbanceEvents()` and `mergeIdenticalPixelGroups()` are written to
  move into LandR.
