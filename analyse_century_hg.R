# =============================================================================
# Soil Hg : CENTURY-Hg against ORCHIDEE-Hg, then against observations
# -----------------------------------------------------------------------------
# This file does not contain the model. It loads the functions of century_hg.R,
# runs the comparisons and writes tables and figures in results/analysis/.
#
#   Comparison 1 : CENTURY-Hg forced by the ORCHIDEE-Hg litterfall, against ORCHIDEE-Hg
#   Comparison 2 : CENTURY-Hg forced by the observed litterfall (MLN), against observed soil Hg
#   Sensitivity  : change of the forcing, one at a time (secondary)
#
# Usage : Rscript analyse_century_hg.R          everything (5 minutes on 4 cores)
#         Rscript analyse_century_hg.R main     the two comparisons only (1 minute)
#         Rscript analyse_century_hg.R figure   sensitivity figure only, from its table
#         Base R only, no package.
#
# Sections : 1. paths and model   2. choices   3. functions   4. comparison 1
#            5. comparison 2      6. sensitivity
# =============================================================================


# =============================================================================
# 1. PATHS AND MODEL
# =============================================================================
model_dir <- "/mnt/project-files/century_hg/"     # <- change this on your computer, also in century_hg.R

mode_analysis <- c(commandArgs(trailingOnly = TRUE), "run")[1]

# century_hg.R runs its own simulations unless its argument is "none".
commandArgs <- function(...) "none"
source(paste0(model_dir, "century_hg.R"))
rm(commandArgs)

table_dir <- paste0(out_dir, "analysis/")
dir.create(table_dir, showWarnings = FALSE)
observations <- read.csv(paste0(main_dir, "observations/observations_hg.csv"))   # litterfall and soil
raw_deposition <- read_data("depots_geoschem_mensuels.csv")               # GEOS-Chem, monthly
sites <- read.csv(paste0(main_dir, "observations/sites_mln.csv"))         # observed Hg litterfall


# =============================================================================
# 2. CHOICES (all are ours, no literature value)
# =============================================================================
# Hypotheses of the comparisons, and how each can be tested
#  H1 litterfall is 50 % C (ORCHIDEE-Hg preprint)      -> C content measured on MLN samples
#  H2 the MLN / ORCHIDEE-Hg ratio of 2007-2025 holds for the whole history
#                                                      -> run with the ratio applied after 1970 only
#  H3 all surface Hg, wood and fruit included, gets this ratio (wood Hg is not published alone)
#                                                      -> run with leaf Hg only scaled (column of leaf Hg in the litter file)
#  H4 the USGS A horizon can be compared with 0-20 cm  -> profiles with depth and bulk density at the sites
#  H5 bulk density of the model = the one of ORCHIDEE  -> bulk density measured at the sites
#  H6 NY20 profile : 1/3 of the Bs1 horizon completes the 20 cm, densities are estimates of the source table
#                                                      -> measured densities, or the table of the original paper
#  H7 water that leaves 0-20 cm = runoff + drainage of ORCHIDEE (water flux between layers not published)
#                                                      -> output of this flux from ORCHIDEE
#  H8 soil temperature = NOAA air temperature          -> run with CRU-JRA
# Checked : the only USGS value below the detection limit changes no cell median.
# The size of each sensitivity change below is arbitrary : it ranks the forcings, it is not their uncertainty.
change_pct  <- 20          # %, change of each forcing, one at a time
change_T    <- 2           # degC, change of air temperature
fall_months <- 9:11        # months that receive all surface litter in the seasonal test
summergreen <- c(6, 8, 9)  # PFTs that lose their leaves in autumn (ORCHIDEE numbering)
fd_min_test <- 0.053       # -, value of the ORCHIDEE-Hg paper, instead of 0.04
C_in_biomass <- 0.5        # gC g-1, litterfall; ORCHIDEE-Hg preprint, accepted in the specification
forest_soils <- c("Forested Upland / Deciduous Forest", "Forested Upland / Mixed Forest")  # USGS points kept
period      <- 2010:2019   # years used in the tables
cells6      <- soil$cell[soil$pft_sites == 6]       # grid cells of the broadleaf sites
site_unit   <- which(units$cell %in% cells6 & units$pft == 6)


# =============================================================================
# 3. FUNCTIONS
# =============================================================================

# --- 3.1 Keep the original forcing, to restore it before each run ---------------
forcing_names <- c("C_in_surface", "C_in_soil", "Hg_in_surface", "Hg_in_soil", "Hg_deposition",
                   "wood_surface", "temperature", "rain", "water_out", "theta_surface", "theta_soil", "water_0_20", "water_0_30")
original <- mget(forcing_names)
restore_forcing <- function() for (n in forcing_names) assign(n, original[[n]], envir = globalenv())

multiply <- function(names, factor) {
  for (n in names) assign(n, original[[n]] * factor, envir = globalenv())
}

# --- 3.2 Seasonal forcing : same amount per year, different months ----------------
seasonal_litter <- function() {
  shape <- ifelse(month_number %in% fall_months, 12 / length(fall_months), 0)
  for (n in c("C_in_surface", "Hg_in_surface")) {
    x <- original[[n]]
    rows <- units$pft %in% summergreen
    x[rows, ] <- x[rows, ] * rep(shape, each = sum(rows))
    assign(n, x, envir = globalenv())
  }
}
seasonal_deposition <- function() {
  # mean seasonal cycle of the total GEOS-Chem deposition of each cell
  total <- rowSums(raw_deposition[, grep("^depot_", names(raw_deposition))])
  cycle <- tapply(total, list(paste(raw_deposition$maille_lat, raw_deposition$maille_lon), raw_deposition$mois), mean)
  cycle <- cycle / rowMeans(cycle)                                   # mean of 1 over the year
  Hg_deposition <<- original$Hg_deposition * cycle[units$cell, ][, month_number]
}

# --- 3.3 Observed litterfall (MLN), PFT 6 of the broadleaf sites ------------------------
# As in the specification : C and Hg of leaves and fine litter are observed,
# wood C, roots and Hg deposition stay those of ORCHIDEE-Hg.
# The observed means (2007-2025) are used with the 1901-2022 evolution of ORCHIDEE-Hg.
# The Hg of wood is not published alone : it is neglected here.
# Hg fluxes of 2023 are left out (abnormal concentrations). Sites of the same cell are averaged.
in_model  <- sites$parmi_17_sites_ancien_code == "oui"
site_cell <- paste(sites$maille_lat, sites$maille_lon)
mean_by_cell <- function(x) as.vector(tapply(x[in_model], site_cell[in_model], mean)[units$cell[site_unit]])
mass <- observations[observations$variable == "masse_litiere" & observations$site %in% sites$site[in_model], ]
sites$mass  <- as.vector(tapply(mass$valeur, mass$site, mean)[sites$site])              # g m-2 per season
recent      <- month_year %in% 2007:2022
leaf_C      <- original$C_in_surface * (1 - original$wood_surface)                       # all litter except wood
obs_Hg      <- mean_by_cell(sites$Hg_flux_moyen_sans_2023)                               # ug m-2 per season
obs_C       <- mean_by_cell(sites$mass) * C_in_biomass                                   # gC m-2 per season
orc_Hg      <- rowMeans(original$Hg_in_surface[site_unit, recent])
orc_C       <- rowMeans(leaf_C[site_unit, recent])
observed_litterfall <- function() {
  u <- site_unit
  C_wood <- original$C_in_surface[u, ] * original$wood_surface[u, ]
  C_leaf <- leaf_C[u, ] * obs_C / orc_C
  C_in_surface[u, ]  <<- C_leaf + C_wood
  wood_surface[u, ]  <<- C_wood / (C_leaf + C_wood)
  Hg_in_surface[u, ] <<- original$Hg_in_surface[u, ] * obs_Hg / orc_Hg
}

# --- 3.4 One simulation -----------------------------------------------------------------
# change     : function that modifies the forcing (applied to spin-up and to 1901-2022)
# ...        : options of century_hg.R
one_simulation <- function(change = NULL, ...) {
  restore_forcing()
  if (!is.null(change)) change()
  opt   <- modifyList(default_options, list(...))
  prep  <- prepare(opt)
  start <- spinup(prep)
  sim <- run_months(prep, start$C, start$Hg, 1:n_months, record = TRUE)  # stops if C or Hg is not balanced
  sim$opt <- prep$opt
  restore_forcing()
  list(annual = annual_table(sim), worst = sim$worst)
}

# --- 3.5 Means over 2010-2019 ---------------------------------------------------------------
add_totals <- function(t) {
  t$C_soil  <- (t$C_active  + t$C_slow  + t$C_passive)  / 1000      # kg m-2
  t$Hg_soil <- (t$Hg_active + t$Hg_slow + t$Hg_passive) / 1000      # mg m-2
  t
}
kept_columns <- c("C_soil", "Hg_soil", "CO2", "Hg_air_litter", "Hg_air_soil", "Hg_leached")
# mean of each cell, all PFTs weighted by their area
cell_means <- function(annual) {
  t <- add_totals(annual)
  t$cell <- paste(t$lat, t$lon)
  t <- t[t$cell %in% cells6 & t$year %in% period, ]
  x <- aggregate(t[, kept_columns] * t$fraction / length(period), list(cell = t$cell), sum)
  x[match(cells6, x$cell), ]
}


write_table <- function(t, name) {
  number <- sapply(t, is.numeric)
  t[number] <- signif(t[number], 4)
  write.csv(t, paste0(table_dir, name), row.names = FALSE)
  cat("\n---", name, "---\n")
  print(t, row.names = FALSE, width = 200)
}
open_figure <- function(name, width, height) {
  png(paste0(table_dir, name), width = width, height = height, units = "in", res = 300, pointsize = 11)
  par(las = 1, bty = "l", tcl = -0.3, mgp = c(2.4, 0.6, 0), cex.main = 1, font.main = 1)
}
cores   <- if (.Platform$OS.type == "windows") 1 else max(1, parallel::detectCores() - 1)
col_set <- c(ORCHIDEE = "#0072B2", CENTURY = "#D55E00")

if (mode_analysis != "figure") {

# --- 3.6 The eight main simulations : two forcings, two settings, two leaching versions ---------
main_plan <- expand.grid(setting = c("ORCHIDEE", "CENTURY"), leaching = c(1, 3),
                         litterfall = c("ORCHIDEE-Hg", "MLN"), stringsAsFactors = FALSE)
main_run <- function(i) {
  x <- main_plan[i, ]
  r <- one_simulation(if (x$litterfall == "MLN") observed_litterfall else NULL, setting = x$setting, leaching = x$leaching)
  t <- add_totals(r$annual)
  t$cell <- paste(t$lat, t$lon)
  data.frame(x, t[t$cell %in% cells6, ], balance_error = r$worst, row.names = NULL)
}
main <- parallel::mclapply(seq_len(nrow(main_plan)), main_run, mc.cores = cores, mc.preschedule = FALSE)
if (!all(sapply(main, is.data.frame))) stop("A main simulation failed")
main <- do.call(rbind, main)
cat("Largest C or Hg balance error of a time step :", max(main$balance_error), "\n")


# =============================================================================
# 4. COMPARISON 1 : same litterfall, CENTURY-Hg against ORCHIDEE-Hg
# =============================================================================
# Mean of all PFTs of the cell. ORCHIDEE-Hg : 0-18.6 cm, CENTURY-Hg : 0-20 cm.
ref <- reference
ref$cell <- paste(ref$maille_lat, ref$maille_lon)
ref <- ref[ref$cell %in% cells6, ]
ref <- data.frame(cell = ref$cell, year = ref$annee,
  C_active  = ref$C_actif_gC_m2_0_18.6cm / 1000, C_slow = ref$C_lent_gC_m2_0_18.6cm / 1000, C_passive = ref$C_passif_gC_m2_0_18.6cm / 1000,
  Hg_active = ref$Hg_actif_ug_m2_0_18.6cm / 1000, Hg_slow = ref$Hg_lent_ug_m2_0_18.6cm / 1000, Hg_passive = ref$Hg_passif_ug_m2_0_18.6cm / 1000)
ref$C_soil  <- ref$C_active  + ref$C_slow  + ref$C_passive
ref$Hg_soil <- ref$Hg_active + ref$Hg_slow + ref$Hg_passive
pool_names <- c("C_active", "C_slow", "C_passive", "Hg_active", "Hg_slow", "Hg_passive")

one <- main[main$litterfall == "ORCHIDEE-Hg", ]
one[pool_names] <- one[pool_names] / 1000                          # kg m-2 and mg m-2
stocks <- c(pool_names, "C_soil", "Hg_soil")
one <- aggregate(one[stocks] * one$fraction, one[c("setting", "leaching", "cell", "year")], sum)

# --- 4.1 Scores, chosen before looking at the results ------------------------------------------
mean_cell <- function(t, v) tapply(t[[v]][t$year %in% period], t$cell[t$year %in% period], mean)[cells6]
change_since_1901 <- function(t) {
  x <- tapply(t$Hg_soil, t$year, mean)
  100 * (mean(x[as.character(period)]) / mean(x[as.character(1901:1910)]) - 1)
}
# The p-value takes the cells as independent, which close cells are not : it is optimistic.
rank_p <- function(x, y) cor.test(x, y, method = "spearman", exact = FALSE)$p.value
score <- function(x, y) data.frame(mean = mean(x), bias_pct = 100 * (mean(x) / mean(y) - 1), rmse = sqrt(mean((x - y)^2)),
  rank_correlation = cor(x, y, method = "spearman"), rank_p_value = rank_p(x, y), cells_within_factor_2 = sum(x / y > 0.5 & x / y < 2))
table1 <- pools1 <- NULL
for (l in c(1, 3)) for (s in names(col_set)) {
  t <- one[one$setting == s & one$leaching == l, ]
  table1 <- rbind(table1, data.frame(setting = s, leaching = l, variable = "soil Hg, mg m-2", score(mean_cell(t, "Hg_soil"), mean_cell(ref, "Hg_soil"))),
                          data.frame(setting = s, leaching = l, variable = "soil C, kg m-2",  score(mean_cell(t, "C_soil"),  mean_cell(ref, "C_soil"))))
  pools1 <- rbind(pools1, data.frame(model = paste0("CENTURY-Hg, ", s, " setting, leaching ", l),
                                     t(sapply(stocks, function(v) mean(mean_cell(t, v)))), Hg_change_since_1901_1910_pct = change_since_1901(t)))
}
pools1 <- rbind(data.frame(model = "ORCHIDEE-Hg", t(sapply(stocks, function(v) mean(mean_cell(ref, v)))),
                           Hg_change_since_1901_1910_pct = change_since_1901(ref)), pools1)
write_table(table1[order(table1$variable, decreasing = TRUE), ], "table1_century_vs_orchidee.csv")
write_table(pools1, "table2_pools.csv")

# Check : same means as century_hg.R
written <- read.csv(paste0(out_dir, "comparison_2010_2019.csv"))
for (i in 1:4 + 1) {
  name <- sub("CENTURY-Hg, (.*) setting", "\\1", pools1$model[i])
  if (abs(1000 * pools1$Hg_soil[i] / written$Hg_soil[written$run == name] - 1) > 1e-3) stop("Differs from comparison_2010_2019.csv")
}

# --- 4.2 Terms of the equations that differ between the two settings ----------------------------
# Mean over 2010-2019 of the PFT 6 units of the broadleaf sites, ORCHIDEE-Hg litterfall, leaching 1.
math_terms <- function(setting) {
  prep <- prepare(modifyList(default_options, list(setting = setting)))
  u <- site_unit
  m <- which(month_year %in% period)
  f <- prep$f$soil[u, m]                                      # climate factor
  k <- prep$k0[u, ]                                           # yr-1, rates at optimum
  tab   <- lapply(m, function(i) transfer_table(prep$opt, prep$Ls_surf[, i], prep$Ls_soil[, i]))
  share <- function(x, p) mean(sapply(tab, function(t) mean(t[[x]][u, p])))
  to    <- function(a, b) mean(sapply(tab, function(t) mean(t$to[u, a, b])))
  years_of <- function(p) mean(1 / (k[, p] * rowMeans(f)))
  c("Climate factor, soil (0-1)" = mean(f),
    "Residence time at optimum, active (yr)"  = mean(1 / k[, "active"]),
    "Residence time at optimum, slow (yr)"    = mean(1 / k[, "slow"]),
    "Residence time at optimum, passive (yr)" = mean(1 / k[, "passive"]),
    "Real residence time, active (yr)"  = years_of("active"),
    "Real residence time, slow (yr)"    = years_of("slow"),
    "Real residence time, passive (yr)" = years_of("passive"),
    "C kept when active decomposes (-)"  = share("C1", "active")  * share("C2", "active"),
    "C kept when slow decomposes (-)"    = share("C1", "slow")    * share("C2", "slow"),
    "C kept when passive decomposes (-)" = share("C1", "passive") * share("C2", "passive"),
    "Hg kept when active decomposes (-)" = share("H1", "active")  * share("H2", "active"),
    "Share of active outflow to passive (-)" = to("active", "passive"),
    "Share of slow outflow to passive (-)"   = to("slow", "passive"),
    "Metabolic share of surface litter (-)"  = mean(prep$q_surf$metabolic[u, m]))
}
restore_forcing()
terms_o <- math_terms("ORCHIDEE")
terms_c <- math_terms("CENTURY")
write_table(data.frame(term = names(terms_o), ORCHIDEE = terms_o, CENTURY = terms_c, ratio = terms_c / terms_o), "table6_math_terms.csv")

# --- 4.3 Figure 1 ---------------------------------------------------------------------------------
open_figure("fig1_century_vs_orchidee.png", 9.5, 4.5)
par(mfrow = c(1, 3), mar = c(4, 4.2, 2, 1), oma = c(3.8, 0, 0, 0), cex = 0.9)
log_ticks <- c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
for (v in c("Hg_soil", "C_soil")) {
  x <- mean_cell(ref, v)
  y <- lapply(seq_len(4), function(i) mean_cell(one[one$setting == main_plan$setting[i] & one$leaching == main_plan$leaching[i], ], v))
  lim <- range(x, unlist(y)) * c(0.85, 1.18)
  unit <- if (v == "Hg_soil") "soil Hg (mg m-2)" else "soil C (kg m-2)"
  plot(NA, xlim = lim, ylim = lim, log = "xy", xaxt = "n", yaxt = "n", xlab = paste("ORCHIDEE-Hg,", unit), ylab = paste("CENTURY-Hg,", unit))
  axis(1, log_ticks, log_ticks); axis(2, log_ticks, log_ticks)
  abline(0, 1, col = "grey40"); abline(log10(2), 1, col = "grey70", lty = 2); abline(-log10(2), 1, col = "grey70", lty = 2)
  for (i in 1:4) points(x, y[[i]], col = col_set[main_plan$setting[i]], pch = c(16, 1, 17, 2)[2 * (main_plan$setting[i] == "CENTURY") + 1 + (main_plan$leaching[i] == 3)])
  title(if (v == "Hg_soil") "Soil Hg of each grid cell, 2010-2019" else "Soil C of each grid cell, 2010-2019", adj = 0)
}
series <- function(t) tapply(t$Hg_soil, t$year, mean)
y <- lapply(seq_len(4), function(i) series(one[one$setting == main_plan$setting[i] & one$leaching == main_plan$leaching[i], ]))
plot(NA, xlim = range(years), ylim = range(unlist(y), series(ref)) * c(0.85, 1.18), log = "y", yaxt = "n", xlab = "Year", ylab = "Soil Hg (mg m-2)")
axis(2, log_ticks, log_ticks)
lines(years, series(ref), lwd = 2.5)
for (i in 1:4) lines(years, y[[i]], lwd = 2, col = col_set[main_plan$setting[i]], lty = if (main_plan$leaching[i] == 1) 1 else 2)
title("Mean of the 13 cells", adj = 0)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", c("ORCHIDEE setting, leaching 1", "ORCHIDEE setting, leaching 3", "CENTURY setting, leaching 1", "CENTURY setting, leaching 3",
                   "ORCHIDEE-Hg (right)", "1:1, and factor 2 (dashed)"), pch = c(16, 1, 17, 2, NA, NA), lty = c(1, 2, 1, 2, 1, 1),
       lwd = c(2, 2, 2, 2, 2.5, 1), col = c(rep(col_set, each = 2), "black", "grey40"), bty = "n", ncol = 2, cex = 0.85)
invisible(dev.off())


# =============================================================================
# 5. COMPARISON 2 : observed litterfall, CENTURY-Hg against observed soil Hg
# =============================================================================
# One soil profile with a stock exists, 0.4 km from NY20 by the coordinates of observations_hg.csv (section 5.4). No other 0-20 cm stock
# was found for these sites. Everywhere else, two quantities can be compared :
#   Hg concentration (ng g-1) : needs a bulk density for the model (the one of ORCHIDEE)
#   Hg/C ratio (ug g-1)       : needs no density
# Observations : USGS Data Series 801, A horizon, points under deciduous or mixed forest, in the
# same 2 degree cell. Their depth and distance to the MLN sites are in table4d.
soil_mass <- function(cell, depth) soil$densite_kg_m3[match(cell, soil$cell)] * depth     # kg m-2

obs <- observations[grepl("Data Series 801", observations$source) & observations$horizon == "A" & observations$occupation %in% forest_soils, ]
obs$cell <- paste(obs$maille_lat, obs$maille_lon)
obs <- obs[obs$cell %in% cells6, ]
hg <- obs[obs$variable == "Hg_concentration", ]
oc <- obs[obs$variable == "C_organique", ]
hg$C_pct <- oc$valeur[match(hg$site, oc$site)]
below    <- hg$censure %in% "<"                       # below the detection limit : the limit is used
hg$ratio <- hg$valeur / (hg$C_pct * 10)               # ug Hg per g C
hg$ratio[!is.finite(hg$ratio)] <- NA
cat("\nUSGS points :", nrow(hg), ", below detection :", sum(below), ", without C :", sum(is.na(hg$ratio)), "\n")

two <- main[main$pft == 6 & main$year %in% period, ]
two <- aggregate(two[c("C_soil", "Hg_soil")], two[c("litterfall", "setting", "leaching", "cell")], mean)
two$Hg_ng_g <- 1000 * two$Hg_soil / soil_mass(two$cell, 0.2)
two$C_pct   <- 100  * two$C_soil  / soil_mass(two$cell, 0.2)
two$ratio   <- two$Hg_soil / two$C_soil
orc <- data.frame(litterfall = "ORCHIDEE-Hg", setting = "ORCHIDEE-Hg itself", leaching = NA, cell = cells6,
                  C_soil = mean_cell(ref, "C_soil"), Hg_soil = mean_cell(ref, "Hg_soil"))
orc$Hg_ng_g <- 1000 * orc$Hg_soil / soil_mass(orc$cell, 0.186)
orc$C_pct   <- 100  * orc$C_soil  / soil_mass(orc$cell, 0.186)
orc$ratio   <- orc$Hg_soil / orc$C_soil
two <- rbind(two, orc)

# --- 5.1 Tables ---------------------------------------------------------------------------------------
quart <- function(x, p) as.vector(tapply(x, factor(hg$cell, cells6), quantile, p, na.rm = TRUE))
by_cell <- data.frame(cell = cells6, sites = soil$sites[match(cells6, soil$cell)], n_points = as.vector(table(factor(hg$cell, cells6))),
  obs_Hg_ng_g = quart(hg$valeur, 0.5), obs_Hg_q25 = quart(hg$valeur, 0.25), obs_Hg_q75 = quart(hg$valeur, 0.75),
  obs_C_pct = quart(hg$C_pct, 0.5), obs_ratio = quart(hg$ratio, 0.5))
forcing <- data.frame(cell = units$cell[site_unit], litterfall_Hg_MLN = obs_Hg, litterfall_Hg_ORCHIDEE = orc_Hg,
                      litterfall_C_MLN = obs_C, litterfall_C_ORCHIDEE_without_wood = orc_C)
write_table(merge(by_cell[1:2], forcing)[match(cells6, sort(cells6)), ], "table3_litterfall_forcing.csv")
enough <- by_cell$n_points >= 3                       # cells used for the scores
table4 <- NULL
for (g in split(two, paste(two$litterfall, two$setting, two$leaching))) {
  g <- g[match(cells6, g$cell), ][enough, ]
  o <- by_cell[enough, ]
  table4 <- rbind(table4, data.frame(litterfall = g$litterfall[1], setting = g$setting[1], leaching = g$leaching[1],
    Hg_ng_g = median(g$Hg_ng_g), Hg_over_obs = median(g$Hg_ng_g / o$obs_Hg_ng_g), Hg_factor_2 = sum(abs(log2(g$Hg_ng_g / o$obs_Hg_ng_g)) < 1),
    Hg_rank_cor = cor(g$Hg_ng_g, o$obs_Hg_ng_g, method = "spearman"), Hg_rank_p_value = rank_p(g$Hg_ng_g, o$obs_Hg_ng_g),
    C_pct = median(g$C_pct), C_over_obs = median(g$C_pct / o$obs_C_pct),
    ratio = median(g$ratio), ratio_over_obs = median(g$ratio / o$obs_ratio), ratio_factor_2 = sum(abs(log2(g$ratio / o$obs_ratio)) < 1)))
}
cat("\nObserved medians of the", sum(enough), "cells with 3 points or more : Hg", median(by_cell$obs_Hg_ng_g[enough]), "ng g-1, C",
    median(by_cell$obs_C_pct[enough]), "%, Hg/C", median(by_cell$obs_ratio[enough]), "ug g-1\n")
write_table(table4, "table4_century_vs_observations.csv")
write_table(by_cell, "table4b_observed_soils.csv")
write_table(two[two$cell == "43 -75", ], "table4c_model_at_NY20.csv")

# --- 5.2 Summary of the observed points -------------------------------------------------------------------
distance_km <- function(lat1, lon1, lat2, lon2) {               # great circle
  r <- pi / 180
  2 * 6371 * asin(sqrt(sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2))
}
used    <- sites[in_model & site_cell %in% cells6, ]
nearest <- sapply(seq_len(nrow(hg)), function(i) min(distance_km(hg$lat[i], hg$lon[i], used$lat, used$lon)))
write_table(data.frame(quantity = c("USGS points", "of which below the detection limit", "of which without organic C", "cells with 3 points or more",
                                    "median Hg of these cells (ng g-1)", "median organic C (%)", "median Hg/C (ug g-1)",
                                    "median depth of the top of the A horizon (cm)", "median depth of its bottom (cm)",
                                    "nearest point to an MLN site (km)", "median distance to the nearest MLN site (km)"),
                       value = c(nrow(hg), sum(below), sum(is.na(hg$ratio)), sum(enough), median(by_cell$obs_Hg_ng_g[enough]),
                                 median(by_cell$obs_C_pct[enough]), median(by_cell$obs_ratio[enough]),
                                 median(hg$prof_haut_cm, na.rm = TRUE), median(hg$prof_bas_cm, na.rm = TRUE), min(nearest), median(nearest))),
            "table4d_observed_summary.csv")

# --- 5.3 Hg of the observed litterfall against the leaf Hg and the dry deposition of ORCHIDEE-Hg --------------
# Question : why is the MLN Hg flux higher ? In ORCHIDEE-Hg, leaves can fix at most 25 % of the dry Hg(0) deposition.
# Means over the years of 2010-2019 for which the GEOS-Chem deposition is available, ug m-2 yr-1.
hg0      <- raw_deposition[raw_deposition$annee %in% period, ]
hg0_cell <- paste(hg0$maille_lat, hg0$maille_lon)
hg0_year <- unique(hg0$annee)
dry_Hg0  <- tapply(hg0$depot_sec_Hg0_ug_m2_mois, hg0_cell, sum) / length(hg0_year)
leaves   <- litter[litter$pft == 6 & litter$annee %in% hg0_year, ]
leaf_Hg  <- tapply(leaves$Hg_litiere_feuilles_seules_ug_m2_an, paste(leaves$maille_lat, leaves$maille_lon), mean)
u_cell   <- units$cell[site_unit]
leaf_check <- data.frame(cell = u_cell, MLN = obs_Hg, ORCHIDEE_surface_litter = orc_Hg, ORCHIDEE_leaves = as.vector(leaf_Hg[u_cell]),
                         dry_Hg0_deposition = as.vector(dry_Hg0[u_cell]))
leaf_check$MLN_over_surface_litter <- leaf_check$MLN / leaf_check$ORCHIDEE_surface_litter
leaf_check$MLN_over_leaves         <- leaf_check$MLN / leaf_check$ORCHIDEE_leaves
leaf_check$ORCHIDEE_leaves_share_of_dry_Hg0 <- leaf_check$ORCHIDEE_leaves / leaf_check$dry_Hg0_deposition
leaf_check$MLN_share_of_dry_Hg0             <- leaf_check$MLN / leaf_check$dry_Hg0_deposition
leaf_check$ORCHIDEE_max_with_25_pct         <- 0.25 * leaf_check$dry_Hg0_deposition
leaf_check <- rbind(leaf_check[match(cells6, u_cell), ], data.frame(cell = "median", t(sapply(leaf_check[-1], median))))
write_table(leaf_check, "table7_litterfall_and_dry_Hg0.csv")

# --- 5.4 The only soil profile with a stock (Huntington Forest, hardwood, near NY20) ----------------------------
# Oa + Bh + the part of Bs1 that completes 20 cm. Stock ratio = concentration ratio x density ratio.
profile <- observations[observations$site == "Huntington_feuillus" & observations$horizon %in% c("Oa", "Bh", "Bs1"), ]
stock   <- profile[profile$variable == "Hg_stock", ]                                        # mg m-2
thick   <- as.numeric(sub(".*epaisseur ([0-9.]+) cm.*", "\\1", stock$controle))             # cm
dens    <- as.numeric(sub(".*estimee ([0-9.]+) g/cm3.*", "\\1", stock$methode))             # g cm-3, estimates of the source table
part    <- pmin(1, pmax(0, 20 - (cumsum(thick) - thick)) / thick)                           # share of each horizon above 20 cm
if (nrow(stock) == 0) {   # the NY20 profile is not distributed with the repository (see README)
  cat("Section 5.4 skipped : no Huntington profile in observations_hg.csv\n")
} else {
seen    <- data.frame(stock_mg_m2 = sum(stock$valeur * part), soil_kg_m2 = sum(thick * dens * part) * 10)
seen$density_g_cm3 <- seen$soil_kg_m2 / 200
seen$Hg_ng_g       <- 1000 * seen$stock_mg_m2 / seen$soil_kg_m2
near <- two[two$cell == "43 -75", ]
near$density_g_cm3 <- soil_mass(near$cell, 1) / 1000
# ORCHIDEE-Hg stops at 18.6 cm : its stock ratio also holds the depth ratio, 0.93
write_table(rbind(data.frame(litterfall = "observed profile", setting = "", leaching = NA, stock_mg_m2 = seen$stock_mg_m2,
                             Hg_ng_g = seen$Hg_ng_g, density_g_cm3 = seen$density_g_cm3, stock_ratio = 1, concentration_ratio = 1, density_ratio = 1),
                  data.frame(near[c("litterfall", "setting", "leaching")], stock_mg_m2 = near$Hg_soil, Hg_ng_g = near$Hg_ng_g,
                             density_g_cm3 = near$density_g_cm3, stock_ratio = near$Hg_soil / seen$stock_mg_m2,
                             concentration_ratio = near$Hg_ng_g / seen$Hg_ng_g, density_ratio = near$density_g_cm3 / seen$density_g_cm3)),
            "table4e_profile_near_NY20.csv")
}

# --- 5.5 Figure 2 -----------------------------------------------------------------------------------------
label <- paste0(by_cell$sites, " (", by_cell$n_points, ")")
label <- sub("(.*) (.*) \\(", "\\1, \\2 (", label)
open_figure("fig2_century_vs_observations.png", 9.5, 5.6)
par(mfrow = c(1, 2), oma = c(3.6, 7, 0, 0), mar = c(4, 0.6, 2, 0.8), cex = 0.9)
height <- rev(seq_along(cells6))
for (v in c("Hg_ng_g", "ratio")) {
  points_obs <- if (v == "Hg_ng_g") hg$valeur else hg$ratio
  medians    <- if (v == "Hg_ng_g") by_cell$obs_Hg_ng_g else by_cell$obs_ratio
  shown <- two[two$litterfall == "MLN" | is.na(two$leaching), ]
  plot(NA, xlim = range(points_obs, shown[[v]], na.rm = TRUE) * c(0.85, 1.15), ylim = c(0.6, length(cells6) + 0.4), log = "x", xaxt = "n", yaxt = "n",
       ylab = "", xlab = if (v == "Hg_ng_g") "Hg concentration (ng g-1)" else "Hg/C ratio (ug Hg per g C)")
  ticks <- c(0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500); axis(1, ticks, ticks)
  abline(h = height, col = "grey92")
  points(points_obs, height[match(hg$cell, cells6)] + 0.2, pch = 16, cex = 0.7, col = "grey65")
  segments(medians, height + 0.02, medians, height + 0.38, lwd = 3)
  for (i in seq_len(nrow(shown))) {
    g <- shown[i, ]
    itself <- is.na(g$leaching)
    points(g[[v]], height[match(g$cell, cells6)] - 0.18, pch = if (itself) 5 else c(16, 1, 17, 2)[2 * (g$setting == "CENTURY") + 1 + (g$leaching == 3)],
           col = if (itself) "black" else col_set[g$setting])
  }
  title(if (v == "Hg_ng_g") "Soil Hg concentration" else "Soil Hg/C ratio", adj = 0)
  if (v == "Hg_ng_g") axis(2, height, label, tick = FALSE, xpd = NA)
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", c("Observed, A horizon, one point per sample", "Observed median", "ORCHIDEE-Hg, own litterfall", "CENTURY-Hg, ORCHIDEE setting, leaching 1", "same, leaching 3",
                   "CENTURY-Hg, CENTURY setting, leaching 1", "same, leaching 3"), pch = c(16, 124, 5, 16, 1, 17, 2),
       col = c("grey65", "black", "black", rep(col_set, each = 2)), bty = "n", ncol = 3, cex = 0.85)
invisible(dev.off())
}


# =============================================================================
# 6. SENSITIVITY TO THE FORCING
# =============================================================================
# --- 6.0 Why more or less soil water has not the same effect -----------------------
# The moisture function of ORCHIDEE has a minimum of 0.25. Share of the months of the PFT 6 units, 2010-2019, at this minimum.
if (mode_analysis != "figure") {
restore_forcing()
water <- theta_soil[site_unit, month_year %in% period]
floor_share <- function(x) mean(-1.1 * (x * water)^2 + 2.4 * x * water - 0.29 <= 0.25)
write_table(data.frame(soil_water = c("-20 %", "reference", "+20 %"), months_at_minimum_pct = 100 * sapply(c(0.8, 1, 1.2), floor_share)),
            "table8_moisture_minimum.csv")
}

# --- 6.1 Simulations -------------------------------------------------------------
if (mode_analysis == "run") {
up   <- 1 + change_pct / 100
down <- 1 - change_pct / 100
soil_water <- c("theta_surface", "theta_soil", "water_0_20", "water_0_30")
pct <- paste0(c("+", "-"), change_pct, " %")
deg <- paste0(c("+", "-"), change_T, " degC")

test <- function(name, label, origin, ...) list(name = name, label = label, origin = origin, args = list(...))
tests <- list(
  test("Reference", "", "request"),
  # forcing
  test("Litter C", pct[1], "request", change = function() multiply(c("C_in_surface", "C_in_soil"), up)),
  test("Litter C", pct[2], "request", change = function() multiply(c("C_in_surface", "C_in_soil"), down)),
  test("Litter Hg", pct[1], "request", change = function() multiply(c("Hg_in_surface", "Hg_in_soil"), up)),
  test("Litter Hg", pct[2], "request", change = function() multiply(c("Hg_in_surface", "Hg_in_soil"), down)),
  test("Hg deposition", pct[1], "request", change = function() multiply("Hg_deposition", up)),
  test("Hg deposition", pct[2], "request", change = function() multiply("Hg_deposition", down)),
  test("Air temperature", deg[1], "request", change = function() temperature <<- original$temperature + change_T),
  test("Air temperature", deg[2], "request", change = function() temperature <<- original$temperature - change_T),
  test("Rain", pct[1], "request", change = function() multiply("rain", up)),
  test("Rain", pct[2], "request", change = function() multiply("rain", down)),
  test("Runoff + drainage", pct[1], "request", change = function() multiply("water_out", up)),
  test("Runoff + drainage", pct[2], "request", change = function() multiply("water_out", down)),
  test("Litter in autumn", "Sep-Nov", "request", change = seasonal_litter),
  test("Seasonal Hg deposition", "GEOS-Chem", "request", change = seasonal_deposition),
  # soil moisture given to the ORCHIDEE function (asked earlier)
  test("Relative soil moisture", "option", "request", moisture = "relative"),
  # own initiative
  test("Soil water content", pct[1], "initiative", change = function() multiply(soil_water, up)),
  test("Soil water content", pct[2], "initiative", change = function() multiply(soil_water, down)),
  test("Emission factor fd_min", "0.053", "initiative", fd_min = fd_min_test))

plan <- expand.grid(test = seq_along(tests), setting = c("ORCHIDEE", "CENTURY"), leaching = c(1, 3), stringsAsFactors = FALSE)
# The option "relative" exists only in the ORCHIDEE climate functions
plan <- plan[!(sapply(tests, function(x) x$name)[plan$test] == "Relative soil moisture" & plan$setting == "CENTURY"), ]

one_line <- function(i) {
  x <- tests[[plan$test[i]]]
  r <- do.call(one_simulation, c(x$args, list(setting = plan$setting[i], leaching = plan$leaching[i])))
  id <- data.frame(origin = x$origin, test = x$name, change = x$label, setting = plan$setting[i], leaching = plan$leaching[i])
  cbind(id, t(colMeans(cell_means(r$annual)[, kept_columns])), balance_error = r$worst)
}
cat(nrow(plan), "simulations on", cores, "cores\n")
runs   <- parallel::mclapply(seq_len(nrow(plan)), one_line, mc.cores = cores, mc.preschedule = FALSE)
failed <- !sapply(runs, is.data.frame)
if (any(failed)) stop("Simulation failed: ", runs[[which(failed)[1]]])
means <- do.call(rbind, runs)
cat("Largest C or Hg balance error of a time step :", max(means$balance_error), "\n")

# Check : the reference runs must give the results already written by century_hg.R
written <- read.csv(paste0(out_dir, "comparison_2010_2019.csv"))
for (i in which(means$test == "Reference")) {
  w <- written[written$run == paste0(means$setting[i], ", leaching ", means$leaching[i]), ]
  if (max(abs(c(means$C_soil[i] * 1000 / w$C_soil, means$Hg_soil[i] * 1000 / w$Hg_soil) - 1)) > 1e-3)
    stop("Reference run differs from comparison_2010_2019.csv")
}


# --- 6.2 Sensitivity : change (%) against the reference of the same setting and leaching -----------
b <- means[means$test == "Reference", ]
b <- b[match(paste(means$setting, means$leaching), paste(b$setting, b$leaching)), ]
sensitivity <- cbind(means[, 1:5], 100 * (means[, kept_columns] / b[, kept_columns] - 1))
names(sensitivity)[-(1:5)] <- paste0(kept_columns, "_pct")
sensitivity <- sensitivity[!sensitivity$test == "Reference", ]
sensitivity[, -(1:5)] <- round(sensitivity[, -(1:5)], 2)
write_table(sensitivity, "table5_sensitivity.csv")
write_table(means, "table5b_sensitivity_absolute.csv")

}

# --- 6.3 Figure ------------------------------------------------------------------------------
if (mode_analysis != "main") {
sensitivity <- read.csv(paste0(table_dir, "table5_sensitivity.csv"))
rows <- unique(sensitivity[, c("origin", "test")])
rows$y <- rev(seq_len(nrow(rows))) + ifelse(rows$origin == "request", 1, 0)    # one empty line between origins
label <- rows$test
size  <- tapply(sensitivity$change, sensitivity$test, function(x) unique(x)[1])[rows$test]
size  <- sub("^[+]", "\u00b1", sub("degC", "\u00b0C", size))
label <- paste0(rows$test, ", ", size)
panels <- list(list(v = "C_soil_pct", l = 1, title = "Soil C, leaching 1"),
               list(v = "Hg_soil_pct", l = 1, title = "Soil Hg, leaching 1"),
               list(v = "Hg_soil_pct", l = 3, title = "Soil Hg, leaching 3"))
limits <- range(sensitivity[, c("C_soil_pct", "Hg_soil_pct")]) * 1.05
png(paste0(table_dir, "fig_sensitivity.png"), width = 9, height = 5.4, units = "in", res = 300, pointsize = 11)
par(mfrow = c(1, 3), oma = c(3, 15.5, 0, 0), mar = c(4, 0.8, 2, 0.8), las = 1, bty = "l", tcl = -0.3,
    mgp = c(2.4, 0.6, 0), cex = 0.9, cex.main = 1, font.main = 1)
for (p in panels) {
  t <- sensitivity[sensitivity$leaching == p$l, ]
  x <- t[[p$v]]
  plot(NA, xlim = limits, ylim = c(0.6, max(rows$y) + 0.4), yaxt = "n", ylab = "", xlab = "Change (%)")
  abline(h = rows$y, col = "grey92")
  abline(v = 0, col = "grey50")
  y <- rows$y[match(t$test, rows$test)] + ifelse(t$setting == "ORCHIDEE", 0.17, -0.17)
  decrease <- grepl("^-", t$change)
  points(x, y, pch = ifelse(t$setting == "ORCHIDEE", ifelse(decrease, 1, 16), ifelse(decrease, 2, 17)), col = col_set[t$setting])
  title(p$title, adj = 0)
  if (identical(p, panels[[1]])) {
    axis(2, rows$y, label, tick = FALSE, xpd = NA)
    text(grconvertX(0.01, "ndc"), c(max(rows$y) + 0.9, max(rows$y[rows$origin == "initiative"]) + 0.8),
         c("Requested", "Own initiative"), font = 2, adj = 0, xpd = NA)
  }
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", c("ORCHIDEE setting, increase or single test", "decrease", "CENTURY setting, increase or single test", "decrease"),
       pch = c(16, 1, 17, 2), col = rep(col_set, each = 2), bty = "n", ncol = 2)
invisible(dev.off())
}
cat("\nTables and figures written in", table_dir, "\n")
