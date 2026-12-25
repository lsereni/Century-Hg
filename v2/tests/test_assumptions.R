# =============================================================================
# Test : how much do the hypotheses on water and temperature change version 2 ?
# -----------------------------------------------------------------------------
# Each case changes ONE input that is not published by ORCHIDEE-Hg. The sizes of the changes (20 %, 1 degC,
# half the seasonal cycle) are test values, not estimates of the real error.
# century_hg_v2.R is read, not changed.      Usage : Rscript test_assumptions.R
# =============================================================================
main_dir <- "/mnt/project-files/century_hg/"         # <- change this on your computer
commandArgs <- function(...) "none"                  # functions only, no simulation
source(paste0(main_dir, "v2/century_hg_v2.R"))
rm(commandArgs)

set_temperature <- function(new) f_temperature <<- pmin(exp(0.69 * (new - 30) / 10), 1)
set_runoff <- function(new) { runoff <<- pmin(new, water_out); drainage <<- water_out - runoff }
year_mean <- t(rowsum(t(temperature), month_year) / 12)[, match(month_year, years)]
runoff_total <- t(rowsum(t(runoff), month_year))[, match(month_year, years)]

cases <- list(
  "Version 2, default"                                 = function() NULL,
  "Surface runoff + 20 %"                              = function() set_runoff(runoff * 1.2),
  "Surface runoff - 20 %"                              = function() set_runoff(runoff * 0.8),
  "Same surface runoff every month of the year"        = function() { runoff <<- runoff_total / 12; drainage <<- pmax(water_out - runoff, 0) },
  "Temperature + 1 degC"                               = function() set_temperature(temperature + 1),
  "Half the seasonal cycle of temperature, all layers" = function() set_temperature((temperature + year_mean) / 2))

results <- parallel::mclapply(names(cases), function(name) {
  cases[[name]]()
  x <- profile_table(simulate())
  x <- x[x$period == "2010-2019" & x$layer <= 7, ]
  data.frame(run = name, Hg_mg_m2 = sum(x$Hg_active + x$Hg_slow + x$Hg_passive) / length(cell_names) / 1000,
             C_kg_m2 = sum(x$C_active + x$C_slow + x$C_passive) / length(cell_names) / 1000)
}, mc.cores = 4, mc.preschedule = FALSE)
if (!all(sapply(results, is.data.frame))) stop(results[!sapply(results, is.data.frame)][[1]])
table <- do.call(rbind, results)
table$Hg_change_pct <- 100 * (table$Hg_mg_m2 / table$Hg_mg_m2[1] - 1)
table$C_change_pct  <- 100 * (table$C_kg_m2 / table$C_kg_m2[1] - 1)
table[-1] <- lapply(table[-1], signif, 3)
write.csv(table, paste0(main_dir, "v2/tests/assumptions.csv"), row.names = FALSE)
print(table, row.names = FALSE)
