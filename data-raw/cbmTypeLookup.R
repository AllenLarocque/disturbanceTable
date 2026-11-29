# Builds data/cbmTypeLookup.rda: CBM disturbance types for disturbanceTable
# types, keyed by type and 5 % severity bin.
#
# Source: the CBM defaults database used by PredictiveEcology/CBM_defaults
# (libcbm resources, cat-cfs/libcbm_py), table `disturbance_type_tr`, locale 1
# (en-CA). Run from the package root: Rscript data-raw/cbmTypeLookup.R
# Needs DBI, RSQLite, reproducible and data.table.

library(data.table)

dbVersion <- "1.2.9300.391"
dbFile <- paste0("cbm_defaults_v", dbVersion, ".db")
dbURL <- paste0("https://raw.githubusercontent.com/cat-cfs/libcbm_py/main/",
                "libcbm/resources/cbm_defaults_db/", dbFile)

destDir <- file.path(tempdir(), "cbm_defaults")
dir.create(destDir, showWarnings = FALSE, recursive = TRUE)
dbPath <- reproducible::preProcess(url = dbURL, targetFile = dbFile,
                                   destinationPath = destDir)$targetFilePath

con <- DBI::dbConnect(RSQLite::SQLite(), dbPath)
types <- data.table::as.data.table(DBI::dbGetQuery(con,
  "SELECT disturbance_type_id, name FROM disturbance_type_tr WHERE locale_id = 1"))
DBI::dbDisconnect(con)

# One row per (type, severityPct), with the exact CBM name it must match.
pctName <- function(pct, fmt) sprintf(fmt, pct)
wanted <- data.table::rbindlist(list(
  data.table::data.table(type = "naturalMortality", severityPct = seq(5L, 95L, 5L),
                         name = pctName(seq(5L, 95L, 5L), "Generic %d%% mortality")),
  data.table::data.table(type = "thinning", severityPct = seq(10L, 75L, 5L),
                         name = pctName(seq(10L, 75L, 5L), "%d%% commercial thinning")),
  data.table::data.table(type = "thinning", severityPct = 85L,
                         name = "85% precommercial thinning"),
  # CBM's 97 % clear-cut sits in the 95 % bin: stepSeverity(0.97, 0.05) is 0.95.
  data.table::data.table(type = "thinning", severityPct = 95L, name = "97% clear-cut"),
  # Bins with no thinning type of their own: 80 and 90 round down to the
  # nearest thinning type (CBM removes slightly less than LandR), 100 is a clearcut.
  data.table::data.table(type = "thinning", severityPct = c(80L, 90L, 100L),
                         name = c("75% commercial thinning", "85% precommercial thinning",
                                  "Clearcut harvesting without salvage")),
  # No generic 100 % mortality type: use the stand-replacing natural type, so
  # removals at 100 % (including the minimum-biomass rule) still reach CBM.
  data.table::data.table(type = "naturalMortality", severityPct = 100L,
                         name = "Stand\u2013replacing natural succession"),
  data.table::data.table(type = "clearcut", severityPct = 100L,
                         name = "Clearcut harvesting without salvage"),
  data.table::data.table(type = "wildfire", severityPct = 100L, name = "Wildfire")
))

cbmTypeLookup <- types[wanted, on = "name"]
if (anyNA(cbmTypeLookup$disturbance_type_id) ||
    nrow(cbmTypeLookup) != nrow(wanted))
  stop("names not found exactly once in the database: ",
       paste(setdiff(wanted$name, types$name), collapse = ", "))
cbmTypeLookup <- cbmTypeLookup[, .(type, severityPct = as.integer(severityPct),
                                   disturbance_type_id = as.integer(disturbance_type_id),
                                   name)]
data.table::setkeyv(cbmTypeLookup, NULL)
cbmTypeLookup <- cbmTypeLookup[order(match(type, unique(type)), severityPct)]

print(cbmTypeLookup[, .N, by = type])
print(cbmTypeLookup, nrows = 200)

save(cbmTypeLookup, file = file.path("data", "cbmTypeLookup.rda"),
     compress = "xz", version = 2)
