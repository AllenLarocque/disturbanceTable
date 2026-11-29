# disturbanceTable

A shared disturbance-event table, plus partial within-cohort disturbance, for
LandR-style forest models. Under development.

The table is one `data.table` with planned rows (rules written by planners and
adapters) and applied rows (one per cohort hit, written only by the apply step).
`disturbanceTableColumns()` gives the columns and classes and
`newDisturbanceTable()` returns an empty table.

## Relation to disturbanceMgmt

[`camillegiuliano/disturbanceMgmt`](https://github.com/camillegiuliano/disturbanceMgmt)
already covers parts of this ground. This package calls its functions where they
fit and adds the table, partial kill, regrouping of cohorts and a CBM adapter.

## Planned

These are not written yet:

- validators for the table;
- severity stepping (rounding of continuous severity);
- a partial-kill function for LandR cohorts;
- a CBM adapter;
- `applyDisturbanceEvents()`, which is meant to move into LandR.

## Install

```r
remotes::install_github("AllenLarocque/disturbanceTable")
```
