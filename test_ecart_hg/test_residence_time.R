# =============================================================================
# Residence time of C and Hg in the soil : CENTURY-Hg against ORCHIDEE-Hg, 53 cells
# -----------------------------------------------------------------------------
# Soil = active + slow + passive pools (0-18.6 cm in ORCHIDEE-Hg, 0-20 cm in CENTURY-Hg).
#   Hg residence time (yr) = soil Hg / (Hg emitted by the soil + Hg exported), 1901-1920
#   C  residence time (yr) = soil C / litter C input, 1901-1920. Both models get the
#      same litter, so for C the ratio of the times is the ratio of the stocks.
# Response to the change of the inputs : both models start near equilibrium, then deposition rises
# after 1970. Hg gained (1961-1970 to 2013-2022) tests the speed of the soil, not only its stock.
#
# Input : ../donnees_orchidee_grille/       Usage : Rscript test_residence_time.R (1 minute)
# =============================================================================
model_dir <- "/mnt/project-files/century_hg/"        # <- change this on your computer
test_dir  <- paste0(model_dir, "test_ecart_hg/")
grid_dir  <- paste0(model_dir, "donnees_orchidee_grille/")
code <- readLines(paste0(model_dir, "century_hg.R"))
swap <- function(pattern, new) {
  i <- grep(pattern, code)
  if (length(i) != 1) stop("Line not found in century_hg.R : ", pattern)
  code[i] <<- new
}
swap("^data_dir <-", "data_dir <- grid_dir")
swap("^amplitude <-", "amplitude <- cbind(air_temp[, 1:4], amplitude_thermique_degC = 0)  # not used here")
commandArgs <- function(...) "none"
eval(parse(text = code), envir = globalenv())
rm(commandArgs)

steady <- 1901:1920; before <- 1961:1970; after <- 2013:2022
mean_in <- function(x, cell, year, period) tapply(x[year %in% period], cell[year %in% period], mean)
pool_names <- c("active", "slow", "passive")

# --- ORCHIDEE-Hg ---------------------------------------------------------------------
r <- reference; r$cell <- paste(r$maille_lat, r$maille_lon)
b <- read_data("reference_bilan_hg_par_maille.csv"); b$cell <- paste(b$maille_lat, b$maille_lon)
o <- data.frame(C_active = r$C_actif_gC_m2_0_18.6cm, C_slow = r$C_lent_gC_m2_0_18.6cm, C_passive = r$C_passif_gC_m2_0_18.6cm,
                Hg_active = r$Hg_actif_ug_m2_0_18.6cm, Hg_slow = r$Hg_lent_ug_m2_0_18.6cm, Hg_passive = r$Hg_passif_ug_m2_0_18.6cm)
s <- b[b$annee %in% steady, ]
change <- tapply(s$Hg_stock_total_ug_m2, s$cell, function(x) (x[length(x)] - x[1]) / (length(x) - 1))
m <- function(n) tapply(s[[n]], s$cell, mean)
orc_air <- m("Hg_emis_sol_ug_m2_an")
orc_export <- m("Hg_litiere_ug_m2_an") + m("Hg_depot_ug_m2_an") - m("Hg_emis_litiere_ug_m2_an") - orc_air - change
cells <- names(orc_air)
litter_C <- rowsum(rowMeans((C_in_surface + C_in_soil)[, month_year %in% steady]) * units$fraction, units$cell)[cells, 1]
line <- function(run, pools_tab, cell, year, air, export) {
  st <- sapply(names(pools_tab), function(p) mean_in(pools_tab[[p]], cell, year, steady)[cells])
  Hg <- rowSums(pools_tab[, 4:6])
  data.frame(run, cell = cells, tau_C = rowSums(st[, 1:3]) / litter_C, tau_Hg = rowSums(st[, 4:6]) / (air + export)[cells],
             air_share = (air / (air + export))[cells], Hg_soil = rowSums(st[, 4:6]),
             gain = (mean_in(Hg, cell, year, after) - mean_in(Hg, cell, year, before))[cells])
}
all <- line("ORCHIDEE-Hg", o, r$cell, r$annee, orc_air, orc_export)

# --- CENTURY-Hg ------------------------------------------------------------------------
runs <- list("leaching 1" = list(leaching = 1), "leaching 3, phi 0.081" = list(leaching = 3), "leaching 4, beta by cell" = list(leaching = 4))
res <- parallel::mclapply(names(runs), function(n) {
  a <- annual_table(do.call(simulate, runs[[n]]))
  key <- paste(a$lat, a$lon, a$year)
  x <- rowsum(a[, c(paste0("C_", pool_names), paste0("Hg_", pool_names), "Hg_air_soil", "Hg_leached")] * a$fraction, key)
  id <- a[match(rownames(x), key), ]; cell <- paste(id$lat, id$lon)
  line(n, x[, 1:6], cell, id$year, mean_in(x$Hg_air_soil, cell, id$year, steady), mean_in(x$Hg_leached, cell, id$year, steady))
}, mc.cores = 3)
if (any(!sapply(res, is.data.frame))) stop(res[!sapply(res, is.data.frame)][[1]])
all <- rbind(all, do.call(rbind, res))
write.csv(format(all, digits = 5), paste0(test_dir, "residence_time_by_cell.csv"), row.names = FALSE)
ref <- all[all$run == "ORCHIDEE-Hg", ]
rank_cor <- function(x, y) cor(x, y, method = "spearman")
out <- do.call(rbind, lapply(split(all, factor(all$run, unique(all$run))), function(x) data.frame(
  C_years = median(x$tau_C), C_ratio = median(x$tau_C / ref$tau_C), C_rank = rank_cor(x$tau_C, ref$tau_C),
  Hg_years = median(x$tau_Hg), Hg_ratio = median(x$tau_Hg / ref$tau_Hg), Hg_rank = rank_cor(x$tau_Hg, ref$tau_Hg),
  Hg_factor2 = sum(abs(log2(x$tau_Hg / ref$tau_Hg)) < 1), emitted_share = median(x$air_share),
  gain_ug_m2 = mean(x$gain), gain_ratio = median(x$gain / ref$gain), gain_rank = rank_cor(x$gain, ref$gain))))
write.csv(cbind(run = rownames(out), signif(out, 4)), paste0(test_dir, "residence_time_scores.csv"), row.names = FALSE)
options(width = 200); print(signif(out, 3))
