# =============================================================================
# CENTURY-Hg : soil carbon (C) and mercury (Hg) model, one 0-20 cm layer
# -----------------------------------------------------------------------------
# Carbon follows the CENTURY pools. Mercury follows carbon, with the emission
# and deposition rules of ORCHIDEE-Hg. Litter, climate and soil come from the
# published ORCHIDEE-Hg simulation (eastern USA, 1901-2022).
#
# Two settings share the same equations:
#   "ORCHIDEE" : rates, respiration and climate functions of ORCHIDEE-Hg
#   "CENTURY"  : values of the public CENTURY 4.5 source code (July 2007)
#
# Units : C in gC m-2, Hg in ug m-2, time in years, fluxes per m2 of PFT.
# Usage : Rscript century_hg.R        (base R only, no package)
#
# Sections : 1. paths and data   2. parameters   3. functions
#            4. simulation       5. figures
# =============================================================================


# =============================================================================
# 1. PATHS AND DATA
# =============================================================================

main_dir <- "/mnt/project-files/century_hg/"      # <- change this on your computer
data_dir <- paste0(main_dir, "donnees_orchidee/")
out_dir  <- paste0(main_dir, "results/")
# Where does the soil water come from ?
#   "orchidee" = soil water, runoff and drainage published by ORCHIDEE-Hg (default)
#   "century"  = computed by the water budget of CENTURY 4.5, file water/century_water.R
# Change it here, or give it after the mode in the terminal : Rscript century_hg.R run century
water_source <- c(commandArgs(trailingOnly = TRUE), NA, NA)[2]
if (is.na(water_source)) water_source <- "orchidee"
if (!water_source %in% c("orchidee", "century")) stop("water_source must be \"orchidee\" or \"century\"")
if (water_source == "century") out_dir <- paste0(main_dir, "results_century_water/")
dir.create(out_dir, showWarnings = FALSE)

read_data <- function(name) read.csv(paste0(data_dir, name))

soil     <- read_data("sol_par_maille.csv")                  # clay, sand, pH...
litter   <- read_data("entrees_annuelles_par_pft.csv")       # litter C and Hg, deposition
wood     <- read_data("part_bois_litiere_annuelle.csv")      # share of wood in litter C
climate  <- read_data("climat_mensuel_par_maille.csv")       # rain, runoff, soil water
air_temp <- read_data("temperature_air_mensuelle_provisoire.csv")     # PROVISIONAL (NOAA nClimGrid)
amplitude <- read_data("amplitude_thermique_mensuelle_provisoire.csv") # PROVISIONAL (NOAA nClimGrid)
reference <- read_data("reference_stocks_0_18cm_par_maille.csv")      # ORCHIDEE-Hg stocks
if (water_source == "orchidee")
  surface_runoff <- read_data("ruissellement_surface_et_dohg_annuel.csv") # surface runoff, dissolved Hg by layer

years    <- 1901:2022
n_months <- 12 * length(years)
month_year   <- rep(years, each = 12)
month_number <- rep(1:12, length(years))
month_days   <- rep(c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31), length(years))

# A "unit" is one PFT in one grid cell. All PFTs of each cell are simulated.
units <- unique(litter[, c("maille_lat", "maille_lon", "pft", "fraction_pft")])
names(units) <- c("lat", "lon", "pft", "fraction")
units <- units[units$fraction > 1e-4, ]
units$cell <- paste(units$lat, units$lon)
soil$cell  <- paste(soil$maille_lat, soil$maille_lon)
n_units <- nrow(units)
unit_soil <- soil[match(units$cell, soil$cell), ]     # soil of each unit
clay <- unit_soil$argile
sand <- unit_soil$sable
pH   <- unit_soil$pH

# Put one annual column in a matrix [unit, month] (value per year, constant in the year)
annual_to_matrix <- function(table, column) {
  key  <- paste(table$maille_lat, table$maille_lon, table$pft, table$annee)
  want <- paste(rep(units$cell, n_months), units$pft, rep(month_year, each = n_units))
  matrix(table[[column]][match(want, key)], n_units, n_months)
}
# Put one monthly column in a matrix [unit, month]
monthly_to_matrix <- function(table, column) {
  key  <- paste(table$maille_lat, table$maille_lon, table$annee, table$mois)
  want <- paste(rep(units$cell, n_months), rep(month_year, each = n_units),
                rep(month_number, each = n_units))
  matrix(table[[column]][match(want, key)], n_units, n_months)
}

C_in_surface  <- annual_to_matrix(litter, "C_litiere_surface_gC_m2_an")
C_in_soil     <- annual_to_matrix(litter, "C_litiere_sol_gC_m2_an")
Hg_in_surface <- annual_to_matrix(litter, "Hg_litiere_surface_ug_m2_an")
Hg_in_soil    <- annual_to_matrix(litter, "Hg_litiere_sol_ug_m2_an")
Hg_deposition <- annual_to_matrix(litter, "Hg_depot_sol_ug_m2_an")
wood_surface  <- annual_to_matrix(wood, "part_bois_litiere_surface")
wood_soil     <- annual_to_matrix(wood, "part_bois_litiere_sol")

temperature <- monthly_to_matrix(air_temp, "T_corrigee_degC")          # degC, also used for the soil
t_amplitude <- monthly_to_matrix(amplitude, "amplitude_thermique_degC") # Tmax - Tmin, degC
rain        <- monthly_to_matrix(climate, "pluie_mm")                   # mm per month

# Outflow (runoff + drainage, mm per month) and soil water in the first 8 layers of ORCHIDEE (kg m-2 = mm)
layer_mm <- c(0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68)     # thickness of layers 1-8
if (water_source == "orchidee") {
  water_out <- monthly_to_matrix(climate, "ruissellement_plus_drainage_mm")
  water <- lapply(1:8, function(l) monthly_to_matrix(climate, sprintf("eau_couche%02d_kg_m2", l)))
} else {
  water_model <- new.env()
  water_model$commandArgs <- function(...) "none"                       # functions only
  sys.source(paste0(main_dir, "water/century_water.R"), envir = water_model)
  budget <- water_model$water_for_units(
    water_model$make_site(soil, climate, air_temp, amplitude, water_model$read_leaf(), reference), units$cell)
  water_out <- budget$runoff + budget$drainage
  water <- budget$water[1:8]
}
depth7 <- sum(layer_mm[1:7])                                            # 185.7 mm
theta_surface <- Reduce(`+`, water[1:4]) / sum(layer_mm[1:4])           # m3 m-3, for surface litter
theta_soil    <- Reduce(`+`, water[1:7]) / depth7                       # m3 m-3, for the soil
water_0_20 <- Reduce(`+`, water[1:7]) + water[[8]] * (200 - depth7) / layer_mm[8]  # mm in 0-20 cm
water_0_30 <- Reduce(`+`, water[1:7]) + water[[8]] * (300 - depth7) / layer_mm[8]  # mm in 0-30 cm

water_0_4.5 <- Reduce(`+`, water[1:5])                                  # mm in layers 1-5 (0-4.5 cm)

# Surface runoff, mm per month (leaching version 4 only). ORCHIDEE-Hg publishes it per year and for
# the forest soil only. Two HYPOTHESES : it is used for all PFTs, and its months follow runoff + drainage.
if (water_source == "orchidee") {
  runoff_key  <- paste(surface_runoff$maille_lat, surface_runoff$maille_lon, surface_runoff$annee)
  runoff_year <- matrix(surface_runoff$ruissellement_surface_foret_mm_an[
                   match(paste(rep(units$cell, n_months), rep(month_year, each = n_units)), runoff_key)], n_units, n_months)
  water_out_year <- t(rowsum(t(water_out), month_year))[, match(month_year, years)]   # mm per year
  surface_out <- runoff_year * water_out / water_out_year                             # mm per month
} else surface_out <- budget$runoff

inputs <- list(surface_out, water_0_4.5, C_in_surface, C_in_soil, Hg_in_surface, Hg_in_soil, Hg_deposition, wood_surface,
               wood_soil, temperature, t_amplitude, rain, water_out, water_0_30)
if (any(sapply(inputs, anyNA))) stop("Missing values in the input data")


# =============================================================================
# 2. PARAMETERS (value, unit, source)
# =============================================================================
# Sources : "Fortran" = ORCHIDEE-Hg v1.0 code (Zenodo 10.5281/zenodo.22811756)
#           "run.def" = run file published with the US_east outputs
#           "C4.5"    = public CENTURY 4.5 source code, July 2007
#           "choice"  = our choice, see the specification

# --- 2.1 Options of a simulation (one list, easy to change) ------------------
default_options <- list(
  setting  = "ORCHIDEE",  # "ORCHIDEE" or "CENTURY" : applies to the five groups below
  climate  = NA,          # group 1 : temperature and moisture functions
  rates    = NA,          # group 2 : decomposition rates
  texture  = NA,          # group 3 : effects of texture and pH on the rates
  quality  = NA,          # group 4 : metabolic share of the litter
  transfers = NA,         # group 5 : respiration, transfers between pools
                          #   NA = same as setting; "ORCHIDEE" or "CENTURY" changes one group alone
  moisture = "volumetric", # soil water given to the ORCHIDEE moisture function :
                          #   "volumetric" = m3 water per m3 soil, as ORCHIDEE-Hg v1.0 (read in hydrol.f90, not confirmed by Laura)
                          #   "relative"   = 0 at wilting point, 1 at field capacity (Fortran shumdiag)
  leaching = 1,           # 1 = Parton 1993, 2 = CENTURY 4.5 coefficients, 3 = dissolved form,
                          #   4 = dissolved form, surface runoff only (PROVISIONAL, not yet approved by Laura)
  phi      = 0.081,       # -, share of outflow that carries dissolved matter (version 3)
                          #   CALIBRATED, not measured : fitted on the mean Hg export of ORCHIDEE-Hg in
                          #   1901-1920 (13 cells, "ORCHIDEE" setting), itself deduced from its Hg budget.
                          #   Fit again if ORCHIDEE-Hg changes (test_ecart_hg/test_hg_gap.R).
                          #   Value before calibration : 0.2, Fortran flux_red_sro
  beta     = if (water_source == "orchidee") "cell" else "vegetation", # -, share of the dissolved matter that surface runoff can take (version 4)
                          #   "cell"       = one value per grid cell, see beta_cell in 2.6
                          #   "vegetation" = needleleaf or broadleaf cells, see beta_vegetation in 2.6
                          #   or one number between 0 and 1
  leach_deposition = FALSE, # versions 3 and 4 : also leach the deposited Hg ? (ORCHIDEE-Hg puts it in DOC); choice
  fd_min   = 0.04,        # -, Hg/C emission factor, soil organic matter; run.def (tunable)
  fd_org   = 0.16,        # -, Hg/C emission factor, litter; Fortran default, used in run.def (tunable)
  priming  = FALSE,       # priming option of ORCHIDEE, off
  steps_per_month = 1     # time steps per month; 1460 is close to 30 minutes
)

# --- 2.2 Pools ----------------------------------------------------------------
pools <- c("struct_surf", "metab_surf", "struct_soil", "metab_soil",
           "active", "slow", "passive", "active_surf")
# "active_surf" (surface microbes) exists only in CENTURY 4.5. It stays empty in "ORCHIDEE".

# --- 2.3 Decomposition rates at optimum (yr-1) ---------------------------------
k_max <- list(
  # Fortran + run.def : residence times 0.245, 0.066, 0.149, 5.48 and 241 yr
  ORCHIDEE = c(1/0.245, 1/0.066, 1/0.245, 1/0.066, 1/0.149, 1/5.48, 1/241, 6.0),
  # (last value : surface active pool, empty in ORCHIDEE, C4.5 value)
  # C4.5 : DEC1, DEC2, DEC3, DEC5, DEC4
  CENTURY  = c(3.9, 14.8, 4.9, 18.5, 8.0, 0.32, 0.0059, 6.0)
)
lignin_effect <- 3        # -, structural rate x exp(-3 x lignin share); Fortran, C4.5
crop_factor <- c("12" = 1.2, "13" = 1.4)  # -, soil rate of C3 and C4 crops; Fortran flux_tot_coeff

# --- 2.4 Litter quality ---------------------------------------------------------
lignin_leaf <- 0.22       # gC gC-1, leaves, fruits, fine roots; run.def LC
lignin_wood <- 0.35       # gC gC-1, wood; run.def LC
litter_CN   <- 40         # gC gN-1; run.def CN. Also used in "CENTURY" (no value by site yet)
metab_max   <- 0.85       # -, metabolic share without lignin; Fortran, C4.5
metab_slope <- c(ORCHIDEE = 0.018,         # -, per unit of lignin/N; Fortran
                 CENTURY  = 0.013 * 2.5)   # -, C4.5 SPL(2); 2.5 g biomass per gC turns C/N into biomass/N
metab_min   <- c(ORCHIDEE = 0, CENTURY = 0.20)  # -, lowest metabolic share; C4.5

# --- 2.5 Respiration and transfers ------------------------------------------------
CUE <- 0.55               # -, carbon use efficiency; run.def
frac_metab       <- 0.45  # -, share of metabolic litter that is not respired; Fortran, C4.5
frac_struct_surf <- 0.55  # -, same, structural without lignin, surface; Fortran, C4.5
frac_struct_soil <- 0.45  # -, same, structural without lignin, soil; Fortran, C4.5
frac_lignin      <- 0.70  # -, same, lignin; Fortran, C4.5
slow_to_passive_orc <- 0.07  # -, rest goes to active; Fortran
# Other CENTURY 4.5 values are written in transfer_table(), with their names.

# --- 2.6 Leaching --------------------------------------------------------------------
# share = min(1, W / critical) x (intercept + slope x sand), W in cm per month
leach_coef <- list(c(intercept = 0.01, slope = 0.04, critical = 18),   # version 1; Parton et al. 1993
                   c(intercept = 0.03, slope = 0.12, critical = 60))   # version 2; C4.5 OMLECH (Stergiadi et al. 2016 use 4.6)
tau_doc_labile <- 1.3     # days, DOC from litter and active pool; Fortran DOC_tau_labile
tau_doc_stable <- 60.4    # days, DOC from slow and passive pools; Fortran DOC_tau_stable
# beta (version 4) : share of the dissolved Hg that the surface runoff can take. In ORCHIDEE-Hg each of
# the layers 1-5 loses  dissolved Hg x runoff / W5 x (water of the layer / W5),  W5 = water of 0-4.5 cm.
# beta_cell puts these layers in one number, from the dissolved Hg and the water that ORCHIDEE-Hg
# publishes for 1901-1920 (Hg of 0-18.6 cm below the line). It is NOT fitted on the soil stocks, but it comes
# from the model to reproduce : a good agreement explains the gap, it is no independent validation.
if (water_source == "orchidee") {
  first_years <- 1901:1920
  in_first <- surface_runoff$annee %in% first_years
  runoff_cell <- paste(surface_runoff$maille_lat, surface_runoff$maille_lon)[in_first]
  layer_Hg <- sapply(1:7, function(l)
    tapply(surface_runoff[in_first, sprintf("DOHg_couche%02d_ug_m2", l)], runoff_cell, mean)[units$cell])     # ug m-2
  layer_water <- sapply(1:5, function(l) rowMeans(water[[l]][, month_year %in% first_years]))                 # mm
  beta_cell <- as.vector(rowSums(layer_Hg[, 1:5] * layer_water) / rowSums(layer_water) / rowSums(layer_Hg))   # -, by unit
  if (anyNA(beta_cell)) stop("Missing dissolved Hg or water for beta")
}   # with the CENTURY water, beta_cell does not exist : the profiles of ORCHIDEE-Hg are not read
# Two values that can be used without ORCHIDEE-Hg profiles : medians of beta_cell over the cells of the
# eastern USA where needleleaf (15 cells) or broadleaf (38 cells) trees dominate
# (test_ecart_hg/test_surface_runoff.R).
beta_vegetation <- c(needleleaf = 0.12, broadleaf = 0.054)   # -
main_pft <- sapply(units$cell, function(x) { here <- units[units$cell == x, ]; here$pft[which.max(here$fraction)] })
main_vegetation <- ifelse(main_pft %in% c(4, 7, 9), "needleleaf", "broadleaf")   # needleleaf PFTs of ORCHIDEE

# --- 2.7 Priming (option, off) ----------------------------------------------------------
priming_c <- c(active = 493.66, slow = 194.03, passive = 136.54)  # run.def; unit NOT confirmed,
                                                                  # used here with gC per g of soil

# --- 2.8 Wilting point and field capacity (m3 m-3) --------------------------------------------
# Fortran mcw_fao and mcf_fao, for the texture class of ORCHIDEE : 1 coarse, 2 medium, 3 fine
wilting_point  <- c(0.0657, 0.0884, 0.1496)[unit_soil$classe_texture]
field_capacity <- c(0.1218, 0.1654, 0.2697)[unit_soil$classe_texture]
if (water_source == "century") {            # same limits as in the water budget (Gupta and Larson 1979)
  wilting_point  <- budget$wilting
  field_capacity <- budget$field
}

# --- 2.9 Spin-up and checks -------------------------------------------------------------------
spinup_years   <- 1901:1920   # cycle repeated until equilibrium (pre-industrial Hg deposition); HYPOTHESIS
max_imbalance  <- 1e-9        # -, relative C and Hg balance error allowed at each step; choice


# =============================================================================
# 3. FUNCTIONS
# =============================================================================

# Note for R : in pmin() and pmax() the matrix must come first, to stay a matrix.

# --- 3.1 Climate effects on decomposition (0-1) ----------------------------------
climate_orchidee <- function(moisture = "volumetric") {
  f_temp  <- pmin(exp(0.69 * (temperature - 30) / 10), 1)
  f_water <- function(m) pmax(pmin(-1.1 * m^2 + 2.4 * m - 0.29, 1), 0.25)
  relative <- function(theta) pmin(pmax((theta - wilting_point) / (field_capacity - wilting_point), 0), 1)
  if (!moisture %in% c("volumetric", "relative")) stop("Unknown moisture option")
  m_surface <- if (moisture == "relative") relative(theta_surface) else theta_surface
  m_soil    <- if (moisture == "relative") relative(theta_soil)    else theta_soil
  list(surface = f_temp * f_water(m_surface), soil = f_temp * f_water(m_soil))
}

# Arctangent curve used by CENTURY for temperature and pH
arctan_curve <- function(x, a, b, c, d) b + (c / pi) * atan(pi * d * (x - a))

# Potential evapotranspiration, cm per month (C4.5 : Hargreaves formula, pevap.f)
potential_evaporation <- function() {
  mid_day <- c(16, 46, 75, 106, 136, 167, 197, 228, 259, 289, 320, 350)[month_number]
  lat  <- units$lat * pi / 180
  decl <- 0.401426 * sin(2 * pi * (mid_day - 77) / 365)
  x    <- -outer(tan(lat), tan(decl))
  hour <- atan2(sqrt(pmax(1 - x^2, 0)), x)
  radiation <- 917 * (hour * outer(sin(lat), sin(decl)) + outer(cos(lat), cos(decl)) * sin(hour))
  pet <- 0.0023 * (temperature + 17.8) * sqrt(t_amplitude) * (radiation / 54) * 30 / 10
  0.8 * pmax(pet, 0.5)
}

climate_century <- function() {
  f_temp <- pmax(arctan_curve(temperature, 15.4, 11.75, 29.7, 0.031) /
                 arctan_curve(30,          15.4, 11.75, 29.7, 0.031), 0.01)
  available <- pmax(water_0_30 - 300 * wilting_point, 0) / 10       # cm in 0-30 cm
  ratio     <- (available + rain / 10) / potential_evaporation()
  f_water   <- ifelse(ratio > 9, 1, 1 / (1 + 30 * exp(-8.5 * ratio)))
  # Not included : snow cover (CENTURY then sets the temperature to 0 degC) and
  # lack of oxygen (factor 1 = well-drained soil)
  list(surface = f_temp * f_water, soil = f_temp * f_water)
}

# --- 3.2 Rates without climate and lignin, matrix [unit, pool] (yr-1) ------------------
base_rates <- function(opt) {
  k <- matrix(k_max[[opt$rates]], n_units, 8, byrow = TRUE, dimnames = list(NULL, pools))
  if (opt$texture == "ORCHIDEE") {
    k[, "active"] <- k[, "active"] * (1 - 0.75 * clay)               # Fortran flux_tot_coeff(3)
    f <- crop_factor[as.character(units$pft)]
    f[is.na(f)] <- 1
    k[, 5:7] <- k[, 5:7] * f
  } else {
    k[, "active"] <- k[, "active"] * (0.25 + 0.75 * sand)            # C4.5 PEFTXA, PEFTXB
    pH_effect <- function(a, c) pmax(0, pmin(1, arctan_curve(pH, a, 0.5, c, 0.7)))   # C4.5
    k[, c(1, 3, 8)] <- k[, c(1, 3, 8)] * pH_effect(4.0, 1.10)        # structural, surface active
    k[, c(2, 4, 5)] <- k[, c(2, 4, 5)] * pH_effect(4.8, 1.14)        # metabolic, active
    k[, 6:7]        <- k[, 6:7]        * pH_effect(3.0, 1.10)        # slow, passive
  }
  k
}

# --- 3.3 Litter quality : metabolic share and lignin share of the structural input -------
litter_quality <- function(wood_share, setting) {
  lignin <- lignin_leaf + (lignin_wood - lignin_leaf) * wood_share
  metab  <- metab_max - metab_slope[[setting]] * lignin * litter_CN
  metab  <- pmax(pmin(metab, 1 - lignin), metab_min[[setting]])
  list(metabolic = metab, lignin = pmin(lignin / (1 - metab), 1))
}

# --- 3.4 Lignin share of the structural pool, month by month -------------------------------
# The structural pool keeps the mean lignin share of what it received.
lignin_share <- function(C_input, quality, k, f_climate) {
  C_struct <- C_input / 12 * (1 - quality$metabolic)      # structural input of each month
  L_struct <- C_struct * quality$lignin                   # its lignin
  C <- L <- rep(0, n_units)
  share <- quality$lignin
  spin  <- rep(which(month_year %in% spinup_years), 30)   # 30 cycles : equilibrium of litter
  for (m in c(spin, 1:n_months)) {
    C <- C + C_struct[, m]
    L <- L + L_struct[, m]
    s <- ifelse(C > 0, L / C, quality$lignin[, m])
    kept <- exp(-k * f_climate[, m] * exp(-lignin_effect * s) / 12)
    C <- C * kept
    L <- L * kept
    share[, m] <- s
  }
  share
}

# --- 3.5 Fate of the decomposed carbon ------------------------------------------------------
# Decomposed matter goes through two steps, as in ORCHIDEE-Hg :
#   step 1 : a share C1 is not respired and becomes dissolved
#   step 2 : a share C2 of it is not respired and goes to the receiving pools
# CENTURY respires only once : C2 = 1.
# H1 and H2 are the same shares for Hg (what is not emitted to the air).
# "to" gives the receiving pools. Each row of "to" sums to 1.
transfer_table <- function(opt, Ls_surf, Ls_soil) {
  one <- matrix(1, n_units, 8, dimnames = list(NULL, pools))
  C1 <- C2 <- H1 <- H2 <- one
  to <- array(0, c(n_units, 8, 8), dimnames = list(NULL, from = pools, to = pools))

  # Litter : same non-respired shares in both settings
  C1[, "metab_surf"]  <- C1[, "metab_soil"] <- frac_metab
  C1[, "struct_surf"] <- frac_struct_surf * (1 - Ls_surf) + frac_lignin * Ls_surf
  C1[, "struct_soil"] <- frac_struct_soil * (1 - Ls_soil) + frac_lignin * Ls_soil

  if (opt$transfers == "ORCHIDEE") {
    C1[, 5:8] <- CUE
    C2[, ]    <- CUE
    to[, "metab_surf", "active"]  <- to[, "metab_soil", "active"] <- 1
    to[, "struct_surf", "slow"]   <- Ls_surf
    to[, "struct_surf", "active"] <- 1 - Ls_surf
    to[, "struct_soil", "slow"]   <- Ls_soil
    to[, "struct_soil", "active"] <- 1 - Ls_soil
    to[, "active", "passive"] <- active_to_passive_orchidee()
    to[, "slow",   "passive"] <- slow_to_passive_orc
    to[, "active_surf", "slow"] <- 1                          # pool not used
  } else {
    C1[, "active"]      <- 1 - (0.17 + 0.68 * sand)           # C4.5 P1CO2A(2), P1CO2B(2)
    C1[, "active_surf"] <- 1 - 0.60                           # C4.5 P1CO2A(1)
    C1[, c("slow", "passive")] <- 1 - 0.55                    # C4.5 P2CO2, P3CO2
    to[, "metab_surf", "active_surf"]  <- to[, "metab_soil", "active"] <- 1
    to[, "struct_surf", "slow"]        <- frac_lignin * Ls_surf / C1[, "struct_surf"]
    to[, "struct_surf", "active_surf"] <- 1 - to[, "struct_surf", "slow"]
    to[, "struct_soil", "slow"]        <- frac_lignin * Ls_soil / C1[, "struct_soil"]
    to[, "struct_soil", "active"]      <- 1 - to[, "struct_soil", "slow"]
    to[, "active_surf", "slow"] <- 1
    to[, "active", "passive"] <- (0.003 + 0.022 * clay) / C1[, "active"]   # C4.5 PS1S3
    to[, "slow",   "passive"] <- (0.003 + 0.009 * clay) / C1[, "slow"]     # C4.5 PS2S3
  }
  to[, "active", "slow"]    <- 1 - to[, "active", "passive"]
  to[, "slow",   "active"]  <- 1 - to[, "slow", "passive"]
  to[, "passive", "active"] <- 1

  # Hg : ORCHIDEE-Hg scheme in both settings
  H1[, 1:4] <- 1 - opt$fd_org * (1 - C1[, 1:4])
  H1[, 5:8] <- 1 - opt$fd_min * (1 - CUE)
  H2[, ]    <- 1 - opt$fd_min * (1 - CUE)
  list(C1 = C1, C2 = C2, H1 = H1, H2 = H2, to = to)
}

active_to_passive_orchidee <- function() 0.004 / (0.15 + 0.68 * clay)      # Fortran

# --- 3.6 Leaching : the only function to change for another scheme ---------------------------
# Input  : options, month, transfer table
# Output : two shares [unit, pool]
#   dissolved : share of the dissolved matter (after step 1) carried away (versions 3, 4)
#   transfer  : share of the transferred matter (after step 2) carried away (versions 1, 2)
# C and Hg use the same shares.
beta_value <- function(opt) {
  if (identical(opt$beta, "cell") && water_source == "century") stop("beta = \"cell\" needs the profiles of ORCHIDEE-Hg")
  if (identical(opt$beta, "cell")) return(beta_cell)
  if (identical(opt$beta, "vegetation")) return(unname(beta_vegetation[main_vegetation]))
  if (!is.numeric(opt$beta)) stop("beta must be \"cell\", \"vegetation\" or a number")
  opt$beta
}
leaching <- function(opt, m, tab) {
  if (!opt$leaching %in% 1:4) stop("leaching must be 1, 2, 3 or 4")
  dissolved <- transfer <- matrix(0, n_units, 8, dimnames = list(NULL, pools))
  if (opt$leaching %in% 1:2) {
    p <- leach_coef[[opt$leaching]]
    # HYPOTHESIS : W is runoff + drainage, because the water that leaves 0-30 cm is not published. That water is
    # the deep drainage + what the roots take below : it can be lower or higher than W.
    # Test : use the water flux between layers of ORCHIDEE (wat_flux) when it is available.
    FL <- pmin(1, water_out[, m] / 10 / p[["critical"]]) * (p[["intercept"]] + p[["slope"]] * sand)
    transfer[, "active"] <- FL / (tab$C1[, "active"] * tab$C2[, "active"])  # taken on the flux to slow
  } else {
    f_temp <- pmin(1, exp(0.69 * (temperature[, m] - 30) / 10))
    # Water renewals per month : all the outflow and 0-20 cm (version 3, same HYPOTHESIS as above),
    # or surface runoff and 0-4.5 cm, as in ORCHIDEE-Hg (version 4)
    export <- if (opt$leaching == 3) opt$phi * water_out[, m] / water_0_20[, m] else
      beta_value(opt) * surface_out[, m] / water_0_4.5[, m]
    labile <- f_temp * month_days[m] / tau_doc_labile        # DOC decay per month
    stable <- f_temp * month_days[m] / tau_doc_stable
    dissolved[, ] <- export / (export + labile)
    dissolved[, c("slow", "passive")] <- export / (export + stable)
  }
  list(dissolved = dissolved, transfer = transfer)
}

# --- 3.7 Exact solution of dS/dt = input - k S during one step ----------------------------------
decay <- function(stock, input, kdt) {
  kept <- exp(-kdt)
  mean_kept <- ifelse(kdt > 1e-12, (1 - kept) / pmax(kdt, 1e-12), 1)
  new  <- stock * kept + input * mean_kept
  list(new = new, lost = stock + input - new)
}

# --- 3.8 One time step, for C or for Hg ------------------------------------------------------------
# S : stocks [unit, pool]   input : inputs of the step [unit, pool]
# keep1, keep2 : shares not lost to the air at steps 1 and 2
one_step <- function(S, input, kdt, keep1, keep2, to, leach) {
  start <- rowSums(S) + rowSums(input)
  air <- air1 <- leached <- matrix(0, n_units, 8, dimnames = list(NULL, pools))
  later <- matrix(0, n_units, 8)                      # received at the end of the step
  # Litter first, then surface active, then soil pools
  for (group in list(1:4, 8, 5:7)) {
    d <- decay(S[, group, drop = FALSE], input[, group, drop = FALSE], kdt[, group, drop = FALSE])
    S[, group] <- d$new
    for (j in seq_along(group)) {
      p <- group[j]
      dissolved  <- d$lost[, j] * keep1[, p]
      lost1      <- dissolved * leach$dissolved[, p]
      transfer   <- (dissolved - lost1) * keep2[, p]
      air1[, p]  <- d$lost[, j] - dissolved                          # lost to the air at step 1
      air[, p]   <- air1[, p] + (dissolved - lost1) * (1 - keep2[, p])  # steps 1 and 2
      lost2      <- transfer * leach$transfer[, p]
      leached[, p] <- lost1 + lost2
      received   <- transfer * to[, p, ]
      if (any(leach$transfer[, p] > 0)) received[, 6] <- received[, 6] - lost2   # taken on active -> slow
      if (p %in% 5:7) later <- later + received else input <- input + received
    }
  }
  S <- S + later
  end <- rowSums(S) + rowSums(air) + rowSums(leached)
  error <- max(abs(end - start) / pmax(abs(start), 1e-6))
  if (error > max_imbalance) stop("Mass balance error: ", error)
  if (any(S < -1e-12)) stop("Negative stock")
  list(S = S, air = air, air1 = air1, leached = leached, error = error)
}

# --- 3.9 Everything that does not depend on the stocks ------------------------------------------------
prepare <- function(opt) {
  for (group in c("climate", "rates", "texture", "quality", "transfers"))
    if (is.na(opt[[group]])) opt[[group]] <- opt$setting
  f  <- if (opt$climate == "ORCHIDEE") climate_orchidee(opt$moisture) else climate_century()
  k0 <- base_rates(opt)
  q_surf <- litter_quality(wood_surface, opt$quality)
  q_soil <- litter_quality(wood_soil,    opt$quality)
  list(opt = opt, f = f, k0 = k0, q_surf = q_surf, q_soil = q_soil,
       Ls_surf = lignin_share(C_in_surface, q_surf, k0[, "struct_surf"], f$surface),
       Ls_soil = lignin_share(C_in_soil,    q_soil, k0[, "struct_soil"], f$soil))
}

# --- 3.10 Run a series of months --------------------------------------------------------------------------
# with_inputs = FALSE is used by the spin-up only.
run_months <- function(prep, C, Hg, months, with_inputs = TRUE, record = FALSE) {
  opt <- prep$opt
  dt  <- 1 / 12 / opt$steps_per_month
  worst <- 0
  if (record) {
    space <- array(0, c(n_units, 8, length(months)), dimnames = list(NULL, pools, NULL))
    out <- list(C = space, Hg = space, CO2 = space, Hg_air = space, Hg_air1 = space, C_leached = space, Hg_leached = space)
    out$Hg_air_deposition <- out$Hg_leached_deposition <- matrix(0, n_units, length(months))
  }
  f_ap <- active_to_passive_orchidee()
  for (i in seq_along(months)) {
    m <- months[i]
    # Rates of the month
    kdt <- prep$k0 * dt
    kdt[, c(1, 2, 8)] <- kdt[, c(1, 2, 8)] * prep$f$surface[, m]
    kdt[, 3:7]        <- kdt[, 3:7]        * prep$f$soil[, m]
    kdt[, 1] <- kdt[, 1] * exp(-lignin_effect * prep$Ls_surf[, m])
    kdt[, 3] <- kdt[, 3] * exp(-lignin_effect * prep$Ls_soil[, m])
    tab   <- transfer_table(opt, prep$Ls_surf[, m], prep$Ls_soil[, m])
    leach <- leaching(opt, m, tab)

    # Inputs of one step
    C_input <- Hg_input <- matrix(0, n_units, 8)
    dep <- dep_air <- dep_leached <- rep(0, n_units)
    if (with_inputs) {
      fs <- prep$q_surf$metabolic[, m]
      fb <- prep$q_soil$metabolic[, m]
      C_input[, 1:4]  <- dt * cbind(C_in_surface[, m] * (1 - fs), C_in_surface[, m] * fs,
                                    C_in_soil[, m] * (1 - fb),    C_in_soil[, m] * fb)
      Hg_input[, 1:4] <- dt * cbind(Hg_in_surface[, m] * (1 - fs), Hg_in_surface[, m] * fs,
                                    Hg_in_soil[, m] * (1 - fb),    Hg_in_soil[, m] * fb)
      # Deposition : half labile, half stable dissolved Hg, as in ORCHIDEE-Hg
      dep    <- dt * Hg_deposition[, m]
      labile <- stable <- dep / 2
      if (opt$leaching %in% 3:4 && opt$leach_deposition) {
        dep_leached <- labile * leach$dissolved[, "active"] + stable * leach$dissolved[, "slow"]
        labile <- labile * (1 - leach$dissolved[, "active"])
        stable <- stable * (1 - leach$dissolved[, "slow"])
      }
      kept    <- 1 - opt$fd_min * (1 - CUE)
      dep_air <- (labile + stable) * (1 - kept)
      # labile returns like active matter (slow, passive), stable like slow matter (active, passive)
      Hg_input[, 5] <- kept * stable * (1 - slow_to_passive_orc)
      Hg_input[, 6] <- kept * labile * (1 - f_ap)
      Hg_input[, 7] <- kept * (labile * f_ap + stable * slow_to_passive_orc)
    }
    if (max(abs(rowSums(Hg_input[, 5:7]) + dep_air + dep_leached - dep)) > 1e-9) stop("Deposition balance")

    for (s in 1:opt$steps_per_month) {
      kdt_now <- kdt
      if (opt$priming) {      # labile matter speeds up soil decomposition (option, off)
        g_soil <- unit_soil$densite_kg_m3 * 1000 * 0.2           # g of soil per m2, 0-20 cm
        fresh  <- rowSums(C[, 1:4]) / g_soil
        kdt_now[, 5] <- kdt[, 5] * (1 - exp(-priming_c[["active"]]  * fresh))
        kdt_now[, 6] <- kdt[, 6] * (1 - exp(-priming_c[["slow"]]    * (fresh + C[, 5] / g_soil)))
        kdt_now[, 7] <- kdt[, 7] * (1 - exp(-priming_c[["passive"]] * (fresh + (C[, 5] + C[, 6]) / g_soil)))
      }
      c_step  <- one_step(C,  C_input,  kdt_now, tab$C1, tab$C2, tab$to, leach)
      hg_step <- one_step(Hg, Hg_input, kdt_now, tab$H1, tab$H2, tab$to, leach)
      C  <- c_step$S
      Hg <- hg_step$S
      worst <- max(worst, c_step$error, hg_step$error)
      if (record) {
        out$CO2[, , i]        <- out$CO2[, , i]        + c_step$air
        out$C_leached[, , i]  <- out$C_leached[, , i]  + c_step$leached
        out$Hg_air[, , i]     <- out$Hg_air[, , i]     + hg_step$air
        out$Hg_air1[, , i]    <- out$Hg_air1[, , i]    + hg_step$air1
        out$Hg_leached[, , i] <- out$Hg_leached[, , i] + hg_step$leached
        out$Hg_air_deposition[, i]     <- out$Hg_air_deposition[, i] + dep_air
        out$Hg_leached_deposition[, i] <- out$Hg_leached_deposition[, i] + dep_leached
      }
    }
    if (record) { out$C[, , i] <- C; out$Hg[, , i] <- Hg }
  }
  if (record) { out$worst <- worst; return(out) }
  list(C = C, Hg = Hg, worst = worst)
}

# --- 3.11 Spin-up --------------------------------------------------------------------------------------------
# Stocks after one cycle = A x (stocks before) + b. A and b are found with 9 short runs,
# then the equilibrium is solved directly : stocks = (I - A)^-1 b.
spinup <- function(prep) {
  months <- which(month_year %in% spinup_years)
  zero   <- matrix(0, n_units, 8)
  if (prep$opt$priming) {                    # not linear : repeat the cycle (slow)
    state <- list(C = zero + 100, Hg = zero + 10)
    for (i in 1:300) state <- run_months(prep, state$C, state$Hg, months)
    return(state)
  }
  b <- run_months(prep, zero, zero, months)
  AC <- AH <- array(0, c(n_units, 8, 8))
  for (p in 1:8) {
    start <- zero
    start[, p] <- 1
    r <- run_months(prep, start, start, months, with_inputs = FALSE)
    AC[, , p] <- r$C
    AH[, , p] <- r$Hg
  }
  C <- Hg <- zero
  for (u in 1:n_units) {
    C[u, ]  <- solve(diag(8) - AC[u, , ], b$C[u, ])
    Hg[u, ] <- solve(diag(8) - AH[u, , ], b$Hg[u, ])
  }
  C[abs(C) < 1e-12] <- 0
  Hg[abs(Hg) < 1e-12] <- 0
  again <- run_months(prep, C, Hg, months)   # check : one more cycle must change nothing
  drift <- max(abs(rowSums(again$C) / rowSums(C) - 1), abs(rowSums(again$Hg) / rowSums(Hg) - 1), na.rm = TRUE)
  if (drift > 1e-8) stop("Spin-up is not at equilibrium: ", drift)
  list(C = C, Hg = Hg, drift = drift)
}

# --- 3.12 Full simulation : spin-up, then 1901-2022 ------------------------------------------------------------
simulate <- function(...) {
  opt <- modifyList(default_options, list(...))
  prep <- prepare(opt)
  start <- spinup(prep)
  out <- run_months(prep, start$C, start$Hg, 1:n_months, record = TRUE)
  out$opt <- prep$opt
  out$prep <- prep
  out$start <- start
  out
}

# --- 3.13 Annual table, one line per unit and per year -------------------------------------------------------------
yearly <- function(x, f = sum) t(rowsum(t(x), month_year)) / (if (identical(f, mean)) 12 else 1)
annual_table <- function(sim) {
  pool_sum <- function(a, p) apply(a[, p, , drop = FALSE], c(1, 3), sum)
  col <- function(x, f = sum) as.vector(yearly(x, f))
  data.frame(setting = sim$opt$setting, leaching = sim$opt$leaching, phi = sim$opt$phi,
    units[rep(1:n_units, length(years)), c("lat", "lon", "pft", "fraction")],
    year = rep(years, each = n_units),
    # mean stocks of the year; "active" includes the surface active pool of CENTURY
    C_litter = col(pool_sum(sim$C, 1:4), mean),   C_active = col(pool_sum(sim$C, c(5, 8)), mean),
    C_slow = col(pool_sum(sim$C, 6), mean),       C_passive = col(pool_sum(sim$C, 7), mean),
    Hg_litter = col(pool_sum(sim$Hg, 1:4), mean), Hg_active = col(pool_sum(sim$Hg, c(5, 8)), mean),
    Hg_slow = col(pool_sum(sim$Hg, 6), mean),     Hg_passive = col(pool_sum(sim$Hg, 7), mean),
    # fluxes of the year
    CO2 = col(pool_sum(sim$CO2, 1:8)), C_leached = col(pool_sum(sim$C_leached, 1:8)),
    # as in ORCHIDEE-Hg, "litter" is step 1 of litter only; step 2 and deposition count as "soil"
    Hg_air_litter = col(pool_sum(sim$Hg_air1, 1:4)),
    Hg_air_soil = col(pool_sum(sim$Hg_air, 1:8) - pool_sum(sim$Hg_air1, 1:4) + sim$Hg_air_deposition),
    Hg_leached = col(pool_sum(sim$Hg_leached, 1:8) + sim$Hg_leached_deposition), row.names = NULL)
}

# --- 3.14 Tests -------------------------------------------------------------------------------------------------------
run_tests <- function() {
  say <- function(name, value, limit) {
    ok <- value <= limit
    cat(sprintf("  %-66s %.2e  %s\n", name, value, if (ok) "OK" else "FAILED"))
    ok
  }
  rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-9))
  ok <- c()
  saved_water <- water_out
  saved_surface <- surface_out
  cycle <- which(month_year %in% spinup_years)
  for (setting in c("ORCHIDEE", "CENTURY")) for (v in 1:4) {
    cat("Setting", setting, "- leaching version", v, "\n")
    sim <- simulate(setting = setting, leaching = v)
    tab <- transfer_table(sim$opt, sim$prep$Ls_surf[, 1], sim$prep$Ls_soil[, 1])
    ok <- c(ok, say("C and Hg balance, worst step", sim$worst, max_imbalance))
    ok <- c(ok, say("Transfers of each pool sum to 1", max(abs(apply(tab$to, 1:2, sum) - 1)), 1e-12))
    ok <- c(ok, say("Transfer shares below zero", -min(tab$to), 0))
    # Balance over the whole simulation, independent of the check made at each step
    total <- function(S, i) rowSums(S[, , i])
    err_C <- rowSums(C_in_surface + C_in_soil) / 12 - apply(sim$CO2 + sim$C_leached, 1, sum) -
             (total(sim$C, n_months) - rowSums(sim$start$C))
    err_H <- rowSums(Hg_in_surface + Hg_in_soil + Hg_deposition) / 12 -
             apply(sim$Hg_air + sim$Hg_leached, 1, sum) -
             rowSums(sim$Hg_air_deposition + sim$Hg_leached_deposition) -
             (total(sim$Hg, n_months) - rowSums(sim$start$Hg))
    ok <- c(ok, say("C balance 1901-2022", max(abs(err_C) / (1e-9 + rowSums(C_in_surface + C_in_soil) / 12)), 1e-9))
    ok <- c(ok, say("Hg balance 1901-2022", max(abs(err_H) / (1e-9 + rowSums(Hg_deposition) / 12)), 1e-9))
    ok <- c(ok, say("Spin-up : drift after one more cycle", sim$start$drift, 1e-8))
    if (v == 1) {
      # No input, no emission, no water : total Hg must stay constant
      water_out[, ] <<- 0
      surface_out[, ] <<- 0
      prep <- prepare(modifyList(sim$opt, list(fd_min = 0, fd_org = 0)))
      r <- run_months(prep, sim$start$C, sim$start$Hg, cycle, with_inputs = FALSE)
      ok <- c(ok, say("Hg constant without input, emission and water", rel(rowSums(r$Hg), rowSums(sim$start$Hg)), 1e-9))
      # Without outflow the four leaching versions must be identical
      r <- lapply(1:4, function(w) run_months(prepare(modifyList(sim$opt, list(leaching = w))),
                                              sim$start$C, sim$start$Hg, cycle))
      ok <- c(ok, say("No outflow : versions 1, 2, 3 and 4 identical",
                      max(sapply(r[2:4], function(x) rel(x$Hg, r[[1]]$Hg))), 1e-12))
      water_out <<- saved_water
      surface_out <<- saved_surface
      # Doubling the Hg inputs must double the Hg stocks
      saved <- list(Hg_in_surface, Hg_in_soil, Hg_deposition)
      Hg_in_surface <<- 2 * Hg_in_surface; Hg_in_soil <<- 2 * Hg_in_soil; Hg_deposition <<- 2 * Hg_deposition
      double <- spinup(sim$prep)
      Hg_in_surface <<- saved[[1]]; Hg_in_soil <<- saved[[2]]; Hg_deposition <<- saved[[3]]
      ok <- c(ok, say("Twice the Hg inputs : twice the Hg stock", rel(rowSums(double$Hg), 2 * rowSums(sim$start$Hg)), 1e-9))
    }
  }
  # Relative moisture option (ORCHIDEE setting) : balance and spin-up, leaching 1 and 3
  for (v in c(1, 3)) {
    sim <- simulate(moisture = "relative", leaching = v)
    cat("Relative moisture - leaching version", v, "\n")
    ok <- c(ok, say("C and Hg balance, worst step", sim$worst, max_imbalance))
    ok <- c(ok, say("Spin-up : drift after one more cycle", sim$start$drift, 1e-8))
  }
  # Time step : equilibrium with 1 step per month against 30, then one year with 30-minute steps
  for (setting in c("ORCHIDEE", "CENTURY")) {
    a <- prepare(modifyList(default_options, list(setting = setting)))
    b <- a
    b$opt$steps_per_month <- 30
    ea <- spinup(a)
    eb <- spinup(b)
    main <- units$fraction > 0.05
    cat(sprintf("Time step, %s : equilibrium stocks, monthly / daily = C %.3f, Hg %.3f (median)\n", setting,
                median((rowSums(ea$C) / rowSums(eb$C))[main]), median((rowSums(ea$Hg) / rowSums(eb$Hg))[main])))
    b$opt$steps_per_month <- 1460
    ya <- run_months(a, eb$C, eb$Hg, 1:12)
    yb <- run_months(b, eb$C, eb$Hg, 1:12)
    cat(sprintf("One year, %s : monthly against 30-minute steps, largest difference = C %.2f %%, Hg %.2f %%\n", setting,
                100 * max(abs(rowSums(ya$C) / rowSums(yb$C) - 1)[main]), 100 * max(abs(rowSums(ya$Hg) / rowSums(yb$Hg) - 1)[main])))
  }
  if (all(ok)) cat("All tests passed\n") else stop("Some tests failed")
}


# =============================================================================
# 4. SIMULATION
# =============================================================================
# From a terminal :  Rscript century_hg.R          simulations and figures (1 minute on 4 cores, 3 on 1 core)
#                    Rscript century_hg.R run century    the same with the water computed by CENTURY
#                    Rscript century_hg.R test     tests only (about 3 minutes)
#                    Rscript century_hg.R none     loads data and functions only
mode <- c(commandArgs(trailingOnly = TRUE), "run")[1]
if (mode == "test") run_tests()

if (mode == "run") {

  # --- 4.1 List of simulations ---------------------------------------------------
  runs <- list(
    "ORCHIDEE, leaching 1" = list(setting = "ORCHIDEE", leaching = 1),
    "ORCHIDEE, leaching 2" = list(setting = "ORCHIDEE", leaching = 2),
    "ORCHIDEE, leaching 3" = list(setting = "ORCHIDEE", leaching = 3),
    "CENTURY, leaching 1"  = list(setting = "CENTURY",  leaching = 1),
    "CENTURY, leaching 2"  = list(setting = "CENTURY",  leaching = 2),
    "CENTURY, leaching 3"  = list(setting = "CENTURY",  leaching = 3),
    # sensitivity of leaching version 3
    "ORCHIDEE, leaching 3, phi 0.2" = list(setting = "ORCHIDEE", leaching = 3, phi = 0.2),   # before calibration
    "CENTURY, leaching 3, phi 0.2"  = list(setting = "CENTURY",  leaching = 3, phi = 0.2),
    "ORCHIDEE, leaching 3, phi 1" = list(setting = "ORCHIDEE", leaching = 3, phi = 1),
    "CENTURY, leaching 3, phi 1"  = list(setting = "CENTURY",  leaching = 3, phi = 1),
    "ORCHIDEE, leaching 3, deposition leached" = list(setting = "ORCHIDEE", leaching = 3, leach_deposition = TRUE),
    # leaching version 4 (provisional) : surface runoff only
    "ORCHIDEE, leaching 4" = list(setting = "ORCHIDEE", leaching = 4),
    "ORCHIDEE, leaching 4, beta by vegetation" = list(setting = "ORCHIDEE", leaching = 4, beta = "vegetation"),
    # relative soil moisture instead of volumetric water content
    "ORCHIDEE, relative moisture, leaching 1" = list(moisture = "relative", leaching = 1),
    "ORCHIDEE, relative moisture, leaching 3" = list(moisture = "relative", leaching = 3),
    # from ORCHIDEE to CENTURY, one group of parameters at a time
    "swap climate"   = list(climate   = "CENTURY"),
    "swap rates"     = list(rates     = "CENTURY"),
    "swap texture"   = list(texture   = "CENTURY"),
    "swap quality"   = list(quality   = "CENTURY"),
    "swap transfers" = list(transfers = "CENTURY"))

  one_run <- function(name) {
    cat("Running", name, "\n")
    sim <- do.call(simulate, runs[[name]])
    # Monthly stocks of the two main simulations, site PFT only
    if (name %in% c("ORCHIDEE, leaching 1", "CENTURY, leaching 1")) {
      keep <- which(units$pft == unit_soil$pft_sites)
      monthly <- data.frame(units[rep(keep, n_months), c("lat", "lon", "pft")],
                            year = rep(month_year, each = length(keep)), month = rep(month_number, each = length(keep)))
      for (p in pools) monthly[[paste0("C_", p)]]  <- as.vector(sim$C[keep, p, ])
      for (p in pools) monthly[[paste0("Hg_", p)]] <- as.vector(sim$Hg[keep, p, ])
      write.csv(format(monthly, digits = 6), paste0(out_dir, "monthly_stocks_", sim$opt$setting, ".csv"),
                row.names = FALSE, quote = FALSE)
    }
    cbind(run = name, annual_table(sim))
  }
  # "parallel" comes with R. On Windows only one core can be used.
  cores  <- if (.Platform$OS.type == "windows") 1 else max(1, parallel::detectCores() - 1)
  tables <- parallel::mclapply(names(runs), one_run, mc.cores = cores, mc.preschedule = FALSE)
  failed <- !sapply(tables, is.data.frame)
  if (any(failed)) stop("Simulation failed: ", paste(names(runs)[failed], collapse = "; "))
  annual <- do.call(rbind, tables)
  main_runs <- annual[grepl("leaching [1-4]$", annual$run), ]   # with the moisture test
  write.csv(format(main_runs, digits = 6), paste0(out_dir, "annual_all_units.csv"), row.names = FALSE, quote = 1)

  # --- 4.2 Cell means, weighted by the PFT fractions, as in ORCHIDEE-Hg profiles ----------
  # Only the cells of the broadleaf (PFT 6) sites
  cells6 <- soil$cell[soil$pft_sites == 6]
  period <- 2010:2019
  annual$cell <- paste(annual$lat, annual$lon)
  numbers <- c("C_litter", "C_active", "C_slow", "C_passive", "Hg_litter", "Hg_active", "Hg_slow", "Hg_passive",
               "CO2", "C_leached", "Hg_air_litter", "Hg_air_soil", "Hg_leached")
  a <- annual[annual$cell %in% cells6, ]
  cell_mean <- aggregate(a[, numbers] * a$fraction, a[, c("run", "cell", "year")], sum)

  # Same quantities in ORCHIDEE-Hg
  ref <- litter
  ref$cell <- paste(ref$maille_lat, ref$maille_lon)
  ref <- ref[ref$cell %in% cells6 & ref$fraction_pft > 1e-4, ]
  w <- ref$fraction_pft
  deep <- with(ref, aggregate(w * data.frame(
    C_active = ref_C_active_gC_m2_0_38m, C_slow = ref_C_slow_gC_m2_0_38m, C_passive = ref_C_passive_gC_m2_0_38m,
    Hg_active = ref_Hg_active_ug_m2_0_38m, Hg_slow = ref_Hg_slow_ug_m2_0_38m, Hg_passive = ref_Hg_passive_ug_m2_0_38m,
    CO2 = ref_resp_hetero_gC_m2_an, Hg_air_litter = ref_Hg_emis_litiere_ug_m2_an,
    Hg_air_soil = ref_Hg_emis_sol_ug_m2_an), list(cell = cell, year = annee), sum))
  r <- reference
  r$cell <- paste(r$maille_lat, r$maille_lon)
  r <- r[r$cell %in% cells6, ]
  top <- with(r, data.frame(cell, year = annee,
    C_active = C_actif_gC_m2_0_18.6cm, C_slow = C_lent_gC_m2_0_18.6cm, C_passive = C_passif_gC_m2_0_18.6cm,
    Hg_active = Hg_actif_ug_m2_0_18.6cm, Hg_slow = Hg_lent_ug_m2_0_18.6cm, Hg_passive = Hg_passif_ug_m2_0_18.6cm))

  # --- 4.3 Comparison table : mean of the cells, 2010-2019 -------------------------------------
  average <- function(t, run) {
    t <- t[t$year %in% period, ]
    x <- setNames(rep(NA, length(numbers)), numbers)
    n <- intersect(numbers, names(t))
    x[n] <- colMeans(t[, n])
    data.frame(run = run, t(x))
  }
  comparison <- rbind(average(top, "ORCHIDEE-Hg, 0-18.6 cm"), average(deep, "ORCHIDEE-Hg, 0-38 m"),
                      do.call(rbind, lapply(names(runs), function(n) average(cell_mean[cell_mean$run == n, ], n))))
  comparison$C_soil  <- comparison$C_active  + comparison$C_slow  + comparison$C_passive
  comparison$Hg_soil <- comparison$Hg_active + comparison$Hg_slow + comparison$Hg_passive
  comparison$Hg_to_C <- comparison$Hg_soil / comparison$C_soil            # ug Hg per g C
  # change of soil Hg since the first decade (%)
  change <- function(t) {
    t$Hg_soil <- t$Hg_active + t$Hg_slow + t$Hg_passive
    100 * (mean(t$Hg_soil[t$year %in% period]) / mean(t$Hg_soil[t$year %in% 1901:1910]) - 1)
  }
  comparison$Hg_change_since_1901_1910_pct <-
    c(change(top), change(deep), sapply(names(runs), function(n) change(cell_mean[cell_mean$run == n, ])))
  write.csv(cbind(run = paste0('"', comparison$run, '"'), signif(comparison[, -1], 4)),
            paste0(out_dir, "comparison_2010_2019.csv"), row.names = FALSE, quote = FALSE)
  print(cbind(run = comparison$run, signif(comparison[, -1], 3)), width = 200)


# =============================================================================
# 5. FIGURES
# =============================================================================
  open_png <- function(name, width, height) {
    png(paste0(out_dir, name), width = width, height = height, units = "in", res = 300, pointsize = 10)
    par(las = 1, bty = "l", tcl = -0.3, mgp = c(2.6, 0.6, 0), cex.main = 1, font.main = 1)
  }
  col_set <- c(ORCHIDEE = "#0072B2", CENTURY = "#D55E00")

  # --- 5.1 Stocks cell by cell : CENTURY-Hg against ORCHIDEE-Hg --------------------------------
  open_png("fig1_stocks_by_cell.png", 7.2, 4)
  par(mfrow = c(1, 2), mar = c(4, 4.2, 2, 0.8), oma = c(1.6, 0, 0, 0))
  for (element in c("C", "Hg")) {
    v <- paste0(element, c("_active", "_slow", "_passive"))
    scale <- 1000                                           # gC to kgC, ug to mg
    get <- function(t) { t <- t[t$year %in% period, ]; tapply(rowSums(t[, v]), t$cell, mean)[cells6] / scale }
    x <- get(top)
    y <- lapply(names(col_set), function(s) get(cell_mean[cell_mean$run == paste0(s, ", leaching 1"), ]))
    lim <- c(0, max(x, unlist(y)) * 1.08)
    unit <- if (element == "C") "Soil C (kg m-2)" else "Soil Hg (mg m-2)"
    plot(NA, xlim = lim, ylim = lim, xlab = paste("ORCHIDEE-Hg, 0-18.6 cm :", unit), ylab = "CENTURY-Hg, 0-20 cm")
    title(if (element == "C") "Carbon" else "Mercury", adj = 0)
    abline(0, 1, col = "grey60", lty = 2)
    points(x, y[[1]], pch = 16, col = col_set[1])
    points(x, y[[2]], pch = 17, col = col_set[2])
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c("ORCHIDEE setting", "CENTURY setting", "1:1 line"), pch = c(16, 17, NA), lty = c(NA, NA, 2),
         col = c(col_set, "grey60"), bty = "n", horiz = TRUE)
  dev.off()

  # --- 5.2 Mean stocks by pool, setting and leaching version ------------------------------------------
  shown <- c("ORCHIDEE-Hg, 0-18.6 cm", "ORCHIDEE-Hg, 0-38 m", paste0("ORCHIDEE, leaching ", 1:3),
             paste0("CENTURY, leaching ", 1:3))
  open_png("fig2_stocks_by_pool.png", 7.2, 4)
  layout(matrix(1:2, 1), widths = c(1.75, 1))
  for (element in c("C", "Hg")) {
    v <- paste0(element, c("_active", "_slow", "_passive"))
    h <- t(as.matrix(comparison[match(shown, comparison$run), v])) / 1000
    par(mar = c(5.6, if (element == "C") 14 else 1.2, 2, 1))
    label <- sub("^(ORCHIDEE|CENTURY),", "\\1 setting,", shown)
    barplot(h[, 8:1], horiz = TRUE, col = c("#E69F00", "#56B4E9", "#08306B"), border = NA,
            names.arg = if (element == "C") rev(label) else rep("", 8), xlim = c(0, max(colSums(h)) * 1.05),
            xlab = if (element == "C") "Soil C (kg m-2)" else "Soil Hg (mg m-2)", space = 0.35)
    title(if (element == "C") "Carbon" else "Mercury", adj = 0)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c("Active", "Slow", "Passive"), fill = c("#E69F00", "#56B4E9", "#08306B"), border = NA,
         bty = "n", horiz = TRUE)
  dev.off()

  # --- 5.3 Which group of parameters makes the difference between the settings ? ---------------------------
  shown <- c("ORCHIDEE, leaching 1", "swap climate", "swap rates", "swap texture", "swap quality", "swap transfers",
             "CENTURY, leaching 1")
  label <- c("ORCHIDEE setting", "+ CENTURY climate functions", "+ CENTURY rates", "+ CENTURY texture and pH",
             "+ CENTURY litter quality", "+ CENTURY respiration, transfers", "CENTURY setting (all five)")
  d <- comparison[match(shown, comparison$run), ]
  open_png("fig3_setting_differences.png", 7.2, 3.6)
  par(mfrow = c(1, 2), oma = c(0, 13, 0, 0), mar = c(4, 0.8, 2, 1))
  for (element in c("C", "Hg")) {
    x <- d[[paste0(element, "_soil")]] / 1000
    plot(x, 7:1, xlim = c(0, max(x) * 1.08), ylim = c(0.6, 7.4), yaxt = "n", ylab = "", type = "n",
         xlab = if (element == "C") "Soil C (kg m-2)" else "Soil Hg (mg m-2)")
    abline(h = 1:7, col = "grey92")
    abline(v = x[1], col = "grey60", lty = 2)
    points(x, 7:1, pch = c(16, rep(1, 5), 17), col = c(col_set[1], rep("black", 5), col_set[2]), cex = 1.3)
    title(if (element == "C") "Carbon" else "Mercury", adj = 0)
    if (element == "C") axis(2, 7:1, label, tick = FALSE, outer = FALSE, xpd = NA)
  }
  dev.off()

  # --- 5.4 Soil Hg since 1901 -------------------------------------------------------------------------------------
  open_png("fig4_soil_Hg_time.png", 6, 4)
  par(mar = c(4, 4.2, 2, 8.5))
  series <- function(t) tapply(t$Hg_active + t$Hg_slow + t$Hg_passive, t$year, mean)
  lines3 <- list(series(top), series(cell_mean[cell_mean$run == "ORCHIDEE, leaching 1", ]),
                 series(cell_mean[cell_mean$run == "CENTURY, leaching 1", ]))
  lines3 <- lapply(lines3, function(z) 100 * (z / mean(z[as.character(1901:1910)]) - 1))
  matplot(years, do.call(cbind, lines3), type = "l", lty = c(1, 2, 1), lwd = 2, col = c("black", col_set),
          xlab = "Year", ylab = "Change of soil Hg since 1901-1910 (%)")
  title("Soil Hg, mean of the 13 grid cells", adj = 0)
  text(2024, sapply(lines3, function(z) z["2022"]), c("ORCHIDEE-Hg", "ORCHIDEE setting", "CENTURY setting"),
       col = c("black", col_set), adj = 0, xpd = NA)
  dev.off()

  # --- 5.5 Volumetric or relative soil moisture in the ORCHIDEE setting ------------------------------------------
  shown <- c("ORCHIDEE-Hg, 0-18.6 cm", "ORCHIDEE, leaching 1", "ORCHIDEE, relative moisture, leaching 1",
             "ORCHIDEE, leaching 3", "ORCHIDEE, relative moisture, leaching 3")
  label <- c("ORCHIDEE-Hg, 0-18.6 cm", "Leaching 1, volumetric water", "Leaching 1, relative moisture",
             "Leaching 3, volumetric water", "Leaching 3, relative moisture")
  open_png("fig5_moisture_test.png", 7.2, 3.2)
  layout(matrix(1:2, 1), widths = c(1.75, 1))
  for (element in c("C", "Hg")) {
    v <- paste0(element, c("_active", "_slow", "_passive"))
    h <- t(as.matrix(comparison[match(shown, comparison$run), v])) / 1000
    par(mar = c(5.6, if (element == "C") 14 else 1.2, 2, 1))
    barplot(h[, 5:1], horiz = TRUE, col = c("#E69F00", "#56B4E9", "#08306B"), border = NA,
            names.arg = if (element == "C") rev(label) else rep("", 5), xlim = c(0, max(colSums(h)) * 1.05),
            xlab = if (element == "C") "Soil C (kg m-2)" else "Soil Hg (mg m-2)", space = 0.35)
    title(if (element == "C") "Carbon" else "Mercury", adj = 0)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c("Active", "Slow", "Passive"), fill = c("#E69F00", "#56B4E9", "#08306B"), border = NA,
         bty = "n", horiz = TRUE)
  dev.off()
  cat("Results written in", out_dir, "\n")
}
