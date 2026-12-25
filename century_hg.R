# =============================================================================
# CENTURY-Hg : soil carbon (C) and mercury (Hg) model, one program with options
# -----------------------------------------------------------------------------
# Carbon follows the CENTURY pools. Mercury follows carbon, with the emission and
# deposition rules of ORCHIDEE-Hg. Litter, climate and soil come from the published
# ORCHIDEE-Hg simulation (eastern USA, 1901-2022).
#
# Two soil structures (option soil_structure) :
#   "1_layer"   : one 0-20 cm layer, no dissolved stock. What is leached is a share of the
#                 matter that decomposes (option leaching, 1 to 4).
#   "11_layers" : 11 layers, 0 to 2 m, with stocks of dissolved organic carbon (DOC) and
#                 dissolved Hg (DOHg), as in ORCHIDEE-Hg v1.0 :
#      litter  --(decomposition)-->  7 dissolved pools  --(decomposition)-->  active, slow, passive
#      active, slow, passive  --(decomposition)-->  dissolved pools
#      rain and throughfall (DOC), Hg deposition  -->  dissolved pools of layer 1
#      dissolved pools  -->  adsorbed part; surface runoff (layers 1-5); drainage (layer 11)
#
# This program replaces century_hg_v1.R ("1_layer") and century_hg_v2.R ("11_layers").
# It gives the same results (test : test_deux_versions/test_single_code.R, analysis scripts).
# The tests and analyses named in the comments are not in the repository of the model.
#
# Units : C in gC m-2, Hg in ug m-2, time in years, fluxes per m2 of PFT.
#
# Usage (base R only, no package). In RStudio : change the four choices of section 1.1, then "Source".
# In a terminal :
#   Rscript century_hg.R                                 1 layer : simulations, tables and figures
#   Rscript century_hg.R run structure=11_layers         11 layers : the same
#   Rscript century_hg.R test                            tests only (add structure=11_layers for the 11 layers)
#   Rscript century_hg.R none                            loads data and functions only
#   other choices, to add at the end : water=century   cells=usa
#
# Sections : 1. paths and data   2. parameters   3. functions
#            4. simulation       5. figures
# =============================================================================


# =============================================================================
# 1. PATHS AND DATA
# =============================================================================

main_dir <- "/mnt/project-files/century_hg_unique/"      # <- change this on your computer

# --- 1.1 The four choices ---------------------------------------------------------
# What to do ?          "run", "test" or "none" (data and functions only)
mode <- "run"
# Soil structure ?      "1_layer" or "11_layers", see above
soil_structure <- "1_layer"
# Where does the soil water come from ?
#   "orchidee" = soil water, runoff and drainage published by ORCHIDEE-Hg
#   "century"  = computed by the water budget of CENTURY 4.5, file water/century_water.R
water_source <- "orchidee"
# Which grid cells ?    "sites" = 15 cells of the litterfall sites (1 layer only),
#                       "usa" = 53 cells of the eastern USA,
#                       "default" = "sites" with 1 layer, "usa" with 11 layers
cell_set <- "default"

# The words of the terminal, if any, replace these choices
for (word in commandArgs(trailingOnly = TRUE)) {
  value <- sub("^[a-z]+=", "", word)
  if      (word %in% c("run", "test", "none")) mode <- word
  else if (grepl("^structure=", word)) soil_structure <- value
  else if (grepl("^water=", word))     water_source <- value
  else if (grepl("^cells=", word))     cell_set <- value
  else stop("Unknown word in the command : ", word, ". See Usage at the top of the file.")
}
if (!mode %in% c("run", "test", "none")) stop("mode must be \"run\", \"test\" or \"none\"")
if (!soil_structure %in% c("1_layer", "11_layers")) stop("soil_structure must be \"1_layer\" or \"11_layers\"")
if (!water_source %in% c("orchidee", "century")) stop("water_source must be \"orchidee\" or \"century\"")
default_cells <- if (soil_structure == "1_layer") "sites" else "usa"
if (cell_set == "default") cell_set <- default_cells
if (!cell_set %in% c("sites", "usa")) stop("cell_set must be \"sites\", \"usa\" or \"default\"")
if (soil_structure == "11_layers" && cell_set == "sites")
  stop("11 layers need cells = \"usa\" : the DOC of throughfall and the profiles are not extracted for the cell 43 -81 of the sites")

# --- 1.2 Folders ------------------------------------------------------------------
data_dir <- paste0(main_dir, if (cell_set == "sites") "donnees_orchidee/" else "donnees_orchidee_grille/")
out_dir  <- paste0(main_dir, "results/", soil_structure, if (water_source == "century") "_century_water",
                   if (cell_set != default_cells) paste0("_", cell_set), "/")

# --- 1.3 Tables ---------------------------------------------------------------------
read_data <- function(name) read.csv(paste0(data_dir, name))

soil     <- read_data("sol_par_maille.csv")                  # clay, sand, pH, bulk density...
litter   <- read_data("entrees_annuelles_par_pft.csv")       # litter C and Hg, deposition
wood     <- read_data("part_bois_litiere_annuelle.csv")      # share of wood in litter C
climate  <- read_data("climat_mensuel_par_maille.csv")       # rain, runoff, soil water
air_temp <- read_data("temperature_air_mensuelle_provisoire.csv")     # PROVISIONAL (NOAA nClimGrid)
amplitude <- if (cell_set == "sites") read_data("amplitude_thermique_mensuelle_provisoire.csv") else
  read.csv(paste0(main_dir, "water/data/temperature_range_by_cell.csv"))   # Tmax - Tmin, PROVISIONAL (NOAA nClimGrid)
reference <- read_data("reference_stocks_0_18cm_par_maille.csv")      # ORCHIDEE-Hg stocks, every year
if (water_source == "orchidee")
  surface_runoff <- read_data("ruissellement_surface_et_dohg_annuel.csv") # surface runoff, dissolved Hg by layer
if (cell_set == "usa") {                                     # used with 11 layers only
  throughfall <- read_data("doc_throughfall_by_pft.csv")      # DOC in rain and throughfall
  names(throughfall)[1:4] <- c("maille_lat", "maille_lon", "pft", "annee")
  profiles    <- read_data("reference_profiles_by_cell.csv")  # ORCHIDEE-Hg stocks by layer
}

# --- 1.4 Time and units ----------------------------------------------------------------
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
bulk_density <- unit_soil$densite_kg_m3               # kg m-3

# --- 1.5 Layers of ORCHIDEE (m) ------------------------------------------------------------
thickness <- c(0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68, 375.4, 750.7, 500.5) / 1000
n_layers <- 11
# ORCHIDEE-Hg does not use these limits to share litter and runoff between layers. It uses the depths
# "diaglev", close to the middle of each layer (Fortran vertical_soil.f90; checked with the restart files).
bottom <- c(0.489, 1.955, 5.865, 13.69, 29.33, 60.61, 123.2, 248.3, 498.5, 999.0, 1749.7) / 1000
top    <- c(0, bottom[-n_layers])
step   <- bottom - top
# With 11 layers, a "row" is one unit in one layer : all units of layer 1, then all units of layer 2...
n_rows    <- n_units * n_layers
row_unit  <- rep(1:n_units, n_layers)
row_layer <- rep(1:n_layers, each = n_units)
by_layer  <- function(x) matrix(x, n_units, n_layers)       # vector of rows -> [unit, layer]

# --- 1.6 Forcing, matrices [unit, month] -------------------------------------------------------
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
if (cell_set == "usa") C_throughfall <- annual_to_matrix(throughfall, "DOC_throughfall_gC_m2_yr")

temperature <- monthly_to_matrix(air_temp, "T_corrigee_degC")          # degC, also used for the soil
t_amplitude <- monthly_to_matrix(amplitude, "amplitude_thermique_degC") # Tmax - Tmin, degC
rain        <- monthly_to_matrix(climate, "pluie_mm")                   # mm per month

# Water : content of the 11 layers (mm); surface runoff, drainage and their sum water_out (mm per month)
if (water_source == "orchidee") {
  water_out <- monthly_to_matrix(climate, "ruissellement_plus_drainage_mm")
  water <- lapply(1:n_layers, function(l) monthly_to_matrix(climate, sprintf("eau_couche%02d_kg_m2", l)))
  # ORCHIDEE-Hg publishes the surface runoff per year and for the forest soil only. HYPOTHESES : it is used for all
  # PFTs, its months follow runoff + drainage, and drainage is the rest of this outflow (it is not published alone).
  runoff_key  <- paste(surface_runoff$maille_lat, surface_runoff$maille_lon, surface_runoff$annee)
  runoff_year <- matrix(surface_runoff$ruissellement_surface_foret_mm_an[
                   match(paste(rep(units$cell, n_months), rep(month_year, each = n_units)), runoff_key)], n_units, n_months)
  water_out_year <- t(rowsum(t(water_out), month_year))[, match(month_year, years)]   # mm per year
  runoff_share <- ifelse(water_out_year > 0, pmin(runoff_year / water_out_year, 1), 0)
  runoff   <- water_out * runoff_share
  drainage <- water_out - runoff
} else {
  water_model <- new.env()
  water_model$commandArgs <- function(...) "none"                       # functions only
  sys.source(paste0(main_dir, "water/century_water.R"), envir = water_model)
  budget <- water_model$water_for_units(
    water_model$make_site(soil, climate, air_temp, amplitude, water_model$read_leaf(), reference), units$cell)
  runoff    <- budget$runoff
  drainage  <- budget$drainage
  water_out <- runoff + drainage
  water     <- budget$water
}

# Water used with 1 layer
layer_mm <- 1000 * thickness                                            # mm
depth7 <- sum(layer_mm[1:7])                                            # 185.7 mm
theta_surface <- Reduce(`+`, water[1:4]) / sum(layer_mm[1:4])           # m3 m-3, for surface litter
theta_soil    <- Reduce(`+`, water[1:7]) / depth7                       # m3 m-3, for the soil
water_0_20 <- Reduce(`+`, water[1:7]) + water[[8]] * (200 - depth7) / layer_mm[8]  # mm in 0-20 cm
water_0_30 <- Reduce(`+`, water[1:7]) + water[[8]] * (300 - depth7) / layer_mm[8]  # mm in 0-30 cm
water_0_4.5 <- Reduce(`+`, water[1:5])                                  # mm in layers 1-5 (0-4.5 cm)

inputs <- c(list(C_in_surface, C_in_soil, Hg_in_surface, Hg_in_soil, Hg_deposition, wood_surface, wood_soil,
                 temperature, t_amplitude, rain, runoff, drainage, clay, sand, pH, bulk_density), water)
if (cell_set == "usa") inputs <- c(inputs, list(C_throughfall))
if (any(sapply(inputs, anyNA))) stop("Missing values in the input data")


# =============================================================================
# 2. PARAMETERS (value, unit, source)
# =============================================================================
# Sources : "Fortran" = ORCHIDEE-Hg v1.0 code (Zenodo 10.5281/zenodo.22811756)
#           "run.def" = run file published with the US_east outputs (10.5281/zenodo.22811729)
#           "C4.5"    = public CENTURY 4.5 source code, July 2007
#           "choice"  = our choice, see the specification

# --- 2.1 Options of a simulation ------------------------------------------------
# Change them here, or for one simulation only : simulate(leaching = 3, phi = 0.2)
# Options for both structures
common_options <- list(
  structure = soil_structure, # "1_layer" or "11_layers", chosen in section 1.1
  setting  = "ORCHIDEE",  # "ORCHIDEE" : rates, respiration and climate functions of ORCHIDEE-Hg
                          # "CENTURY"  : values of the public CENTURY 4.5 source code (July 2007), 1 layer only
  moisture = "volumetric", # soil water given to the ORCHIDEE moisture function :
                          #   "volumetric" = m3 water per m3 soil, as ORCHIDEE-Hg v1.0 (read in hydrol.f90, not confirmed by Laura)
                          #   "relative"   = 0 at wilting point, 1 at field capacity (Fortran shumdiag)
  fd_min   = 0.04,        # -, Hg/C emission factor, soil and dissolved matter; run.def (tunable)
  fd_org   = 0.16,        # -, Hg/C emission factor, litter; Fortran default, used in run.def (tunable)
  steps_per_month = 1     # time steps per month; 1460 is close to 30 minutes, the step of ORCHIDEE-Hg
)
# Options for 1 layer only
options_1_layer <- list(
  climate  = NA,          # group 1 : temperature and moisture functions
  rates    = NA,          # group 2 : decomposition rates
  texture  = NA,          # group 3 : effects of texture and pH on the rates
  quality  = NA,          # group 4 : metabolic share of the litter
  transfers = NA,         # group 5 : respiration, transfers between pools
                          #   NA = same as setting; "ORCHIDEE" or "CENTURY" changes one group alone
  leaching = 1,           # 1 = Parton 1993, 2 = CENTURY 4.5 coefficients, 3 = dissolved form,
                          #   4 = dissolved form, surface runoff only (PROVISIONAL, not yet approved by Laura)
  phi      = 0.081,       # -, share of outflow that carries dissolved matter (leaching 3)
                          #   CALIBRATED, not measured : fitted on the mean Hg export of ORCHIDEE-Hg in
                          #   1901-1920 (13 cells, "ORCHIDEE" setting), itself deduced from its Hg budget.
                          #   Fit again if ORCHIDEE-Hg changes (test_ecart_hg/test_hg_gap.R).
                          #   Value before calibration : 0.2, Fortran flux_red_sro
  beta     = if (water_source == "orchidee") "cell" else "vegetation", # -, share of the dissolved matter that surface runoff can take (leaching 4)
                          #   "cell"       = one value per grid cell, see beta_cell in 2.6
                          #   "vegetation" = needleleaf or broadleaf cells, see beta_vegetation in 2.6
                          #   or one number between 0 and 1
  leach_deposition = FALSE, # leaching 3 and 4 : also leach the deposited Hg ? (ORCHIDEE-Hg puts it in DOC); choice
  priming  = FALSE        # priming option of ORCHIDEE, off
)
# Options for 11 layers only
options_11_layers <- list(
  runoff_law = "code",        # layers 1-5 lose  dissolved x runoff / W5 x f ,  W5 = water of layers 1-5
                              #   "code"   : f = water of the layer / W5, as in the Fortran
                              #   "simple" : f = 1
  drainage_law_Hg = "code",   # "code" : dissolved Hg x drainage / theta x thickness, as in the Fortran
                              #   "as_C" : divided by the thickness, as the Fortran does for DOC
  deposition_layers = 1,      # number of layers that receive the Hg deposition. The ORCHIDEE-Hg outputs show 1;
                              #   (run v1005, May 2026); the published Fortran uses 5, by thickness (stomate_Hg.f90 l. 2805-2840)
  deposition_index = FALSE,   # TRUE : the share of layer 1 goes to layer 6, as the published Fortran does (probable
                              #   index error, read in the code and seen in the run v1809, September 2026). Needs 5 layers.
                              #   To follow v1809 : deposition_layers = 5, deposition_index = TRUE, and fd_min of its
                              #   run.def (0.053 is deduced from its outputs, not read)
  dissolved_input = TRUE      # DOC brought by rain and throughfall (TF_DOC = y in run.def)
)

# --- 2.2 Pools ----------------------------------------------------------------
# 1 layer
pools <- c("struct_surf", "metab_surf", "struct_soil", "metab_soil",
           "active", "slow", "passive", "active_surf")
# "active_surf" (surface microbes) exists only in CENTURY 4.5. It stays empty in "ORCHIDEE".
# 11 layers. Dissolved pools have the name of their source, as in ORCHIDEE-Hg
litter_pools <- c("structural", "metabolic")                # above the ground, and in each layer
soil_pools   <- c("active", "slow", "passive")
diss_pools   <- c("metab_above", "metab_below", "struct_above", "struct_below", "active", "slow", "passive")

# --- 2.3 Decomposition at optimum -----------------------------------------------
tau_litter <- c(structural = 0.245, metabolic = 0.066)               # yr; Fortran
tau_soil   <- c(active = 0.149, slow = 5.48, passive = 241)          # yr; run.def
k_max <- list(                                                       # yr-1, order of "pools", 1 layer
  ORCHIDEE = c(1 / tau_litter, 1 / tau_litter, 1 / tau_soil, 6.0),
  # (last value : surface active pool, empty in ORCHIDEE, C4.5 value)
  # C4.5 : DEC1, DEC2, DEC3, DEC5, DEC4
  CENTURY  = c(3.9, 14.8, 4.9, 18.5, 8.0, 0.32, 0.0059, 6.0)
)
lignin_effect <- 3        # -, structural rate x exp(-3 x lignin share); Fortran, C4.5
clay_effect   <- 0.75     # -, active rate x (1 - 0.75 x clay); run.def FLUX_TOT_COEFF
crop_factor <- c("12" = 1.2, "13" = 1.4)  # -, soil rate of C3 and C4 crops; run.def FLUX_TOT_COEFF

# --- 2.4 Litter quality and depth ------------------------------------------------------
lignin_leaf <- 0.22       # gC gC-1, leaves, fruits, fine roots; run.def LC
lignin_wood <- 0.35       # gC gC-1, wood; run.def LC
litter_CN   <- 40         # gC gN-1; run.def CN. Also used in "CENTURY" (no value by site yet)
metab_max   <- 0.85       # -, metabolic share without lignin; run.def METABOLIC_REF_FRAC, C4.5
metab_slope <- c(ORCHIDEE = 0.018,         # -, per unit of lignin/N; run.def METABOLIC_LN_RATIO
                 CENTURY  = 0.013 * 2.5)   # -, C4.5 SPL(2); 2.5 g biomass per gC turns C/N into biomass/N
metab_min   <- c(ORCHIDEE = 0, CENTURY = 0.20)  # -, lowest metabolic share; C4.5
# 11 layers : root litter decreases with depth as exp(-humcste x depth); m-1; run.def HYDROL_HUMCSTE, PFT 1 to 15
humcste <- c(5, 0.8, 0.8, 1, 0.8, 0.8, 1, 1, 0.8, 4, 4, 4, 4, 4, 10)
surface_layers <- 1:5     # layers that receive the decomposed surface litter; Fortran sro_bottom

# --- 2.5 Respiration and transfers ------------------------------------------------
CUE <- 0.55               # -, carbon use efficiency, soil and dissolved matter; run.def
frac_metab       <- 0.45  # -, share of metabolic litter that is not respired; run.def FRAC_SOIL_METAB_AA, AB; C4.5
frac_struct_surf <- 0.55  # -, same, structural without lignin, surface; run.def FRAC_SOIL_STRUCT_AA; C4.5
frac_struct_soil <- 0.45  # -, same, structural without lignin, soil; run.def FRAC_SOIL_STRUCT_AB; C4.5
frac_lignin      <- 0.70  # -, same, lignin; run.def FRAC_SOIL_STRUCT_SA, SB; C4.5
active_to_passive <- 0.004 / (0.15 + 0.68 * clay)   # -, by unit, the rest goes to slow; Fortran
slow_to_passive   <- 0.07 # -, rest goes to active; Fortran
# Other CENTURY 4.5 values are written in transfer_table(), with their names.

# --- 2.6 Dissolved matter and leaching ------------------------------------------------
tau_doc_labile <- 1.3     # days, DOC from litter and active pool; run.def, Fortran DOC_tau_labile
tau_doc_stable <- 60.4    # days, DOC from slow and passive pools; run.def, Fortran DOC_tau_stable
#
# 1 layer, leaching 1 and 2 : share = min(1, W / critical) x (intercept + slope x sand), W in cm per month
leach_coef <- list(c(intercept = 0.01, slope = 0.04, critical = 18),   # leaching 1; Parton et al. 1993
                   c(intercept = 0.03, slope = 0.12, critical = 60))   # leaching 2; C4.5 OMLECH (Stergiadi et al. 2016 use 4.6)
#
# 1 layer, leaching 4 : beta = share of the dissolved Hg that the surface runoff can take. In ORCHIDEE-Hg each of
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
#
# 11 layers, adsorption : at each step, adsorbed / free = Kd x bulk density. Only the free part decomposes or leaves.
Kd_Hg <- 10^-5.3                          # m3 kg-1; Fortran stomate_Hg.f90
Kd_doc <- function() {                    # m3 kg-1, by row; Fortran stomate_soilcarbon.f90
  depth <- (top + bottom) / 2             # m
  depth[1] <- bottom[1] * 100 / 2         # the Fortran uses cm in layer 1 only (no effect : lower limit)
  Kd <- 10^(-3.1 + 0.2 * log10(100 * clay[row_unit]) + log10(depth[row_layer]))
  pmin(pmax(Kd, 10^-3.2), 10^-1.5)
}
# No movement between layers. The Fortran can carry DOC (not DOHg) with the water that goes from layer to
# layer, but this flux is computed only if CHECK_CWRR = TRUE (hydrol.f90 l. 6349). The run files of the end of the
# spin-up say FALSE; those of 1901-2022 are not published, but the outputs agree (v2/tests/test_vertical_transport.R).
# Laura (2026-12-25) : FALSE was a mistake. This has to change when ORCHIDEE-Hg is run again.
# Bioturbation is off too (run.def : cryoturbate_doc_POC = n, Hg_cryoturb = n).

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
# 3A = both structures, 3B = 1 layer, 3C = 11 layers, 3D = simulation and tests.
# Note for R : in pmin() and pmax() the matrix must come first, to stay a matrix.

# ------------------------------- 3A. BOTH STRUCTURES -------------------------------

# --- 3.1 Options of one simulation ------------------------------------------------
# Default values, changed by what is asked. Stops if a choice does not exist or has no meaning.
make_options <- function(...) {
  asked <- list(...)
  if (length(asked) > 0 && (is.null(names(asked)) || any(names(asked) == ""))) stop("Give the name of each option, for example leaching = 3")
  opt <- modifyList(common_options, asked[names(asked) %in% names(common_options)])
  if (!opt$structure %in% c("1_layer", "11_layers")) stop("structure must be \"1_layer\" or \"11_layers\"")
  one <- opt$structure == "1_layer"
  own   <- if (one) options_1_layer else options_11_layers
  other <- if (one) options_11_layers else options_1_layer
  for (name in setdiff(names(asked), c(names(common_options), names(own)))) {
    if (name %in% names(other)) stop("The option ", name, " does not exist with structure = \"", opt$structure, "\", only with \"",
                                     if (one) "11_layers" else "1_layer", "\"")
    stop("Unknown option : ", name)
  }
  opt <- c(opt, modifyList(own, asked[names(asked) %in% names(own)]))

  one_of <- function(name, values) if (length(opt[[name]]) != 1 || !opt[[name]] %in% values)
    stop("The option ", name, " must be one of : ", paste(values, collapse = ", "))
  one_of("setting", c("ORCHIDEE", "CENTURY"))
  one_of("moisture", c("volumetric", "relative"))
  if (opt$steps_per_month < 1) stop("steps_per_month must be 1 or more")

  if (one) {
    for (group in c("climate", "rates", "texture", "quality", "transfers")) {
      if (is.na(opt[[group]])) opt[[group]] <- opt$setting
      one_of(group, c("ORCHIDEE", "CENTURY"))
    }
    one_of("leaching", 1:4)
    if (opt$moisture == "relative" && opt$climate == "CENTURY")
      stop("moisture = \"relative\" has no effect with the climate functions of CENTURY : use climate = \"ORCHIDEE\"")
    # An option asked for another leaching version would do nothing
    if ("phi" %in% names(asked) && opt$leaching != 3)  stop("phi is used by leaching = 3 only")
    if ("beta" %in% names(asked) && opt$leaching != 4) stop("beta is used by leaching = 4 only")
    if (opt$leach_deposition && !opt$leaching %in% 3:4) stop("leach_deposition = TRUE needs leaching = 3 or 4")
    if (opt$leaching == 4 && identical(opt$beta, "cell") && water_source == "century")
      stop("beta = \"cell\" needs the profiles of ORCHIDEE-Hg : use beta = \"vegetation\" or a number with the CENTURY water")
  } else {
    if (opt$setting == "CENTURY")
      stop("setting = \"CENTURY\" exists with 1 layer only : CENTURY 4.5 has no value for the dissolved pools and the 11 layers")
    if (cell_set == "sites")
      stop("11 layers need cells = \"usa\" : the DOC of throughfall and the profiles are not extracted for the cell 43 -81 of the sites")
    one_of("runoff_law", c("code", "simple"))
    one_of("drainage_law_Hg", c("code", "as_C"))
    one_of("deposition_layers", 1:n_layers)
    one_of("deposition_index", c(TRUE, FALSE))
    if (opt$deposition_index && opt$deposition_layers != 5) stop("deposition_index = TRUE needs deposition_layers = 5, as in the Fortran")
  }
  opt
}

# --- 3.2 Climate functions of ORCHIDEE (0-1) ------------------------------------------
temperature_effect <- function(temp) pmin(exp(0.69 * (temp - 30) / 10), 1)      # temp in degC; also the DOC effect
moisture_effect <- function(theta, moisture) {                                 # theta in m3 m-3, [unit, month]
  m <- theta
  if (moisture == "relative") m <- pmin(pmax((theta - wilting_point) / (field_capacity - wilting_point), 0), 1)
  pmax(pmin(-1.1 * m^2 + 2.4 * m - 0.29, 1), 0.25)
}

# --- 3.3 Litter quality : metabolic share and lignin share of the structural input -------
litter_quality <- function(wood_share, setting) {
  lignin <- lignin_leaf + (lignin_wood - lignin_leaf) * wood_share
  metab  <- metab_max - metab_slope[[setting]] * lignin * litter_CN
  metab  <- pmax(pmin(metab, 1 - lignin), metab_min[[setting]])
  list(metabolic = metab, lignin = pmin(lignin / (1 - metab), 1))
}

# --- 3.4 Lignin share of the structural pool, month by month -------------------------------
# The structural pool keeps the mean lignin share of what it received. The root profile does not
# matter here, because it changes structural C and lignin in the same way.
# k : structural rate without lignin and climate (yr-1). Lines of the matrices : units, or rows with 11 layers.
lignin_share <- function(C_input, quality, k, f_climate) {
  C_struct <- C_input / 12 * (1 - quality$metabolic)      # structural input of each month
  L_struct <- C_struct * quality$lignin                   # its lignin
  C <- L <- rep(0, nrow(C_input))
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

# --- 3.5 Exact solution of dS/dt = input - k S during one step ----------------------------------
decay <- function(stock, input, kdt) {
  kept <- exp(-kdt)
  mean_kept <- ifelse(kdt > 1e-12, (1 - kept) / pmax(kdt, 1e-12), 1)
  new  <- stock * kept + input * mean_kept
  list(new = new, lost = stock + input - new)
}

# --- 3.6 Conservation of C and Hg, checked at each step --------------------------------------------
# start : stocks + inputs   end : new stocks + losses   lowest : lowest new stock
check_balance <- function(start, end, lowest) {
  error <- max(abs(end - start) / pmax(abs(start), 1e-6))
  if (error > max_imbalance) stop("Mass balance error : ", error)
  if (lowest < -1e-12) stop("Negative stock")
  error
}


# ------------------------------- 3B. ONE LAYER, 0-20 cm -------------------------------

# --- 3.7 Climate effects on decomposition (0-1) ----------------------------------
climate_orchidee <- function(moisture) {
  f_temp <- temperature_effect(temperature)
  list(surface = f_temp * moisture_effect(theta_surface, moisture), soil = f_temp * moisture_effect(theta_soil, moisture))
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

# --- 3.8 Rates without climate and lignin, matrix [unit, pool] (yr-1) ------------------
base_rates <- function(opt) {
  k <- matrix(k_max[[opt$rates]], n_units, 8, byrow = TRUE, dimnames = list(NULL, pools))
  if (opt$texture == "ORCHIDEE") {
    k[, "active"] <- k[, "active"] * (1 - clay_effect * clay)        # Fortran flux_tot_coeff(3)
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

# --- 3.9 Fate of the decomposed carbon ------------------------------------------------------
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
    to[, "active", "passive"] <- active_to_passive
    to[, "slow",   "passive"] <- slow_to_passive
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

# --- 3.10 Leaching : the only function to change for another scheme ---------------------------
# Input  : options, month, transfer table
# Output : two shares [unit, pool]
#   dissolved : share of the dissolved matter (after step 1) carried away (leaching 3, 4)
#   transfer  : share of the transferred matter (after step 2) carried away (leaching 1, 2)
# C and Hg use the same shares.
beta_value <- function(opt) {
  if (identical(opt$beta, "cell")) return(beta_cell)
  if (identical(opt$beta, "vegetation")) return(unname(beta_vegetation[main_vegetation]))
  if (!is.numeric(opt$beta)) stop("beta must be \"cell\", \"vegetation\" or a number")
  opt$beta
}
leaching <- function(opt, m, tab) {
  dissolved <- transfer <- matrix(0, n_units, 8, dimnames = list(NULL, pools))
  if (opt$leaching %in% 1:2) {
    p <- leach_coef[[opt$leaching]]
    # HYPOTHESIS : W is runoff + drainage, because the water that leaves 0-30 cm is not published. That water is
    # the deep drainage + what the roots take below : it can be lower or higher than W.
    # Test : use the water flux between layers of ORCHIDEE (wat_flux) when it is available.
    FL <- pmin(1, water_out[, m] / 10 / p[["critical"]]) * (p[["intercept"]] + p[["slope"]] * sand)
    transfer[, "active"] <- FL / (tab$C1[, "active"] * tab$C2[, "active"])  # taken on the flux to slow
  } else {
    f_temp <- temperature_effect(temperature[, m])
    # Water renewals per month : all the outflow and 0-20 cm (leaching 3, same HYPOTHESIS as above),
    # or surface runoff and 0-4.5 cm, as in ORCHIDEE-Hg (leaching 4)
    export <- if (opt$leaching == 3) opt$phi * water_out[, m] / water_0_20[, m] else
      beta_value(opt) * runoff[, m] / water_0_4.5[, m]
    labile <- f_temp * month_days[m] / tau_doc_labile        # DOC decay per month
    stable <- f_temp * month_days[m] / tau_doc_stable
    dissolved[, ] <- export / (export + labile)
    dissolved[, c("slow", "passive")] <- export / (export + stable)
  }
  list(dissolved = dissolved, transfer = transfer)
}

# --- 3.11 One time step, for C or for Hg ------------------------------------------------------------
# S : stocks [unit, pool]   input : inputs of the step [unit, pool]
# keep1, keep2 : shares not lost to the air at steps 1 and 2
one_step_1_layer <- function(S, input, kdt, keep1, keep2, to, leach) {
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
  error <- check_balance(start, rowSums(S) + rowSums(air) + rowSums(leached), min(S))
  list(S = S, air = air, air1 = air1, leached = leached, error = error)
}

# --- 3.12 Everything that does not depend on the stocks ------------------------------------------------
prepare_1_layer <- function(opt) {
  f  <- if (opt$climate == "ORCHIDEE") climate_orchidee(opt$moisture) else climate_century()
  k0 <- base_rates(opt)
  q_surf <- litter_quality(wood_surface, opt$quality)
  q_soil <- litter_quality(wood_soil,    opt$quality)
  list(opt = opt, f = f, k0 = k0, q_surf = q_surf, q_soil = q_soil,
       Ls_surf = lignin_share(C_in_surface, q_surf, k0[, "struct_surf"], f$surface),
       Ls_soil = lignin_share(C_in_soil,    q_soil, k0[, "struct_soil"], f$soil))
}

# --- 3.13 Run a series of months --------------------------------------------------------------------------
# with_inputs = FALSE is used by the spin-up only.
run_months_1_layer <- function(prep, C, Hg, months, with_inputs = TRUE, record = FALSE) {
  opt <- prep$opt
  dt  <- 1 / 12 / opt$steps_per_month
  worst <- 0
  if (record) {
    space <- array(0, c(n_units, 8, length(months)), dimnames = list(NULL, pools, NULL))
    out <- list(C = space, Hg = space, CO2 = space, Hg_air = space, Hg_air1 = space, C_leached = space, Hg_leached = space)
    out$Hg_air_deposition <- out$Hg_leached_deposition <- matrix(0, n_units, length(months))
  }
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
      Hg_input[, 5] <- kept * stable * (1 - slow_to_passive)
      Hg_input[, 6] <- kept * labile * (1 - active_to_passive)
      Hg_input[, 7] <- kept * (labile * active_to_passive + stable * slow_to_passive)
    }
    if (max(abs(rowSums(Hg_input[, 5:7]) + dep_air + dep_leached - dep)) > 1e-9) stop("Deposition balance")

    for (s in 1:opt$steps_per_month) {
      kdt_now <- kdt
      if (opt$priming) {      # labile matter speeds up soil decomposition (option, off)
        g_soil <- bulk_density * 1000 * 0.2           # g of soil per m2, 0-20 cm
        fresh  <- rowSums(C[, 1:4]) / g_soil
        kdt_now[, 5] <- kdt[, 5] * (1 - exp(-priming_c[["active"]]  * fresh))
        kdt_now[, 6] <- kdt[, 6] * (1 - exp(-priming_c[["slow"]]    * (fresh + C[, 5] / g_soil)))
        kdt_now[, 7] <- kdt[, 7] * (1 - exp(-priming_c[["passive"]] * (fresh + (C[, 5] + C[, 6]) / g_soil)))
      }
      c_step  <- one_step_1_layer(C,  C_input,  kdt_now, tab$C1, tab$C2, tab$to, leach)
      hg_step <- one_step_1_layer(Hg, Hg_input, kdt_now, tab$H1, tab$H2, tab$to, leach)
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

# --- 3.14 Spin-up --------------------------------------------------------------------------------------------
# Stocks after one cycle = A x (stocks before) + b. A and b are found with 9 short runs,
# then the equilibrium is solved directly : stocks = (I - A)^-1 b.
spinup_1_layer <- function(prep) {
  months <- which(month_year %in% spinup_years)
  zero   <- matrix(0, n_units, 8)
  if (prep$opt$priming) {                    # not linear : repeat the cycle (slow)
    state <- list(C = zero + 100, Hg = zero + 10)
    for (i in 1:300) state <- run_months_1_layer(prep, state$C, state$Hg, months)
    return(state)
  }
  b <- run_months_1_layer(prep, zero, zero, months)
  AC <- AH <- array(0, c(n_units, 8, 8))
  for (p in 1:8) {
    start <- zero
    start[, p] <- 1
    r <- run_months_1_layer(prep, start, start, months, with_inputs = FALSE)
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
  again <- run_months_1_layer(prep, C, Hg, months)   # check : one more cycle must change nothing
  drift <- max(abs(rowSums(again$C) / rowSums(C) - 1), abs(rowSums(again$Hg) / rowSums(Hg) - 1), na.rm = TRUE)
  if (drift > 1e-8) stop("Spin-up is not at equilibrium: ", drift)
  list(C = C, Hg = Hg, drift = drift)
}

# --- 3.15 Annual table, one line per unit and per year -------------------------------------------------------------
yearly <- function(x, f = sum) t(rowsum(t(x), month_year)) / (if (identical(f, mean)) 12 else 1)
annual_table_1_layer <- function(sim) {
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


# ------------------------------- 3C. ELEVEN LAYERS, 0-2 m -------------------------------

# --- 3.16 Everything that does not depend on the stocks -------------------------------------
prepare_11_layers <- function(opt) {
  p <- list(opt = opt, f_temp = temperature_effect(temperature))                             # f_temp : [unit, month]
  # Climate factors : surface litter uses the water of layers 1-4, as in ORCHIDEE
  theta_surface <- Reduce(`+`, lapply(1:4, function(l) water[[l]] / (1000 * thickness[l]) * step[l])) / bottom[4]
  p$f_surface <- p$f_temp * moisture_effect(theta_surface, opt$moisture)                     # [unit, month]
  p$f_soil <- do.call(rbind, lapply(1:n_layers, function(l)
    p$f_temp * moisture_effect(water[[l]] / (1000 * thickness[l]), opt$moisture)))           # [row, month]
  # Litter quality
  p$q_above <- litter_quality(wood_surface, "ORCHIDEE")
  p$q_below <- litter_quality(wood_soil, "ORCHIDEE")
  p$lignin_above <- lignin_share(C_in_surface, p$q_above, 1 / tau_litter[["structural"]], p$f_surface)                # [unit, month]
  all_rows <- lapply(p$q_below, function(x) x[row_unit, ])
  p$lignin_below <- lignin_share(C_in_soil[row_unit, ], all_rows, 1 / tau_litter[["structural"]], p$f_soil)              # [row, month]
  # Rates of the soil pools without climate (yr-1), [row, pool]
  crop <- crop_factor[as.character(units$pft)]
  crop[is.na(crop)] <- 1
  k <- matrix(1 / tau_soil, n_rows, 3, byrow = TRUE) * crop[row_unit]
  k[, 1] <- k[, 1] * (1 - clay_effect * clay[row_unit])
  p$k_soil <- k
  # Share of each layer in root litter, in decomposed surface litter and in Hg deposition
  h <- humcste[units$pft][row_unit]
  p$root_share <- (exp(-h * top[row_layer]) - exp(-h * bottom[row_layer])) / (1 - exp(-h * bottom[n_layers]))
  spread <- function(layers) ifelse(row_layer %in% layers, step[row_layer] / sum(step[layers]), 0)
  p$surface_share    <- spread(surface_layers)
  p$deposition_share <- spread(1:opt$deposition_layers)
  if (opt$deposition_index) p$deposition_share[row_layer == 6] <- p$deposition_share[row_layer == 1]
  if (opt$deposition_index) p$deposition_share[row_layer == 1] <- 0
  # Free share of the dissolved matter
  p$free_C  <- 1 / (1 + Kd_doc() * bulk_density[row_unit])
  p$free_Hg <- 1 / (1 + Kd_Hg * bulk_density[row_unit])
  p
}

# --- 3.17 Export rates of the free dissolved matter, per month, by row ------------------------
export_rates <- function(opt, m) {
  W <- sapply(1:n_layers, function(l) water[[l]][, m] / thickness[l] * step[l])   # mm between two depths, [unit, layer]
  W5 <- rowSums(W[, surface_layers])
  by_runoff <- by_drainage_C <- by_drainage_Hg <- matrix(0, n_units, n_layers)
  factor <- if (opt$runoff_law == "code") W[, surface_layers] / W5 else 1
  by_runoff[, surface_layers] <- runoff[, m] / W5 * factor
  by_drainage_C[, n_layers]  <- drainage[, m] / W[, n_layers]
  # "code" : the Fortran multiplies by the thickness (m) instead of dividing by it
  by_drainage_Hg[, n_layers] <- by_drainage_C[, n_layers] *
    (if (opt$drainage_law_Hg == "code") step[n_layers]^2 else 1)
  list(runoff = as.vector(by_runoff), drainage_C = as.vector(by_drainage_C), drainage_Hg = as.vector(by_drainage_Hg))
}

# --- 3.18 One time step, for C or for Hg --------------------------------------------------------------
# S    : stocks : above [unit, 2], below [row, 2], soil [row, 3], diss [row, 7] (free + adsorbed)
# input: litter above and below, dissolved input (half active, half slow)
# k    : loss rates x time step
# keep : shares that are not lost to the air
one_step_11_layers <- function(S, input, k, keep, lignin_above, lignin_below, surface_share) {
  total <- function(S) rowSums(S$above) + rowSums(by_layer(rowSums(S$below) + rowSums(S$soil) + rowSums(S$diss)))
  start <- total(S) + rowSums(input$above) + rowSums(by_layer(rowSums(input$below) + input$dissolved))

  # 1. Litter and soil pools decompose. What is not lost to the air becomes dissolved.
  above <- decay(S$above, input$above, k$above)
  below <- decay(S$below, input$below, k$below)
  solid <- decay(S$soil, 0, k$soil)
  from_above <- (above$lost * keep$above)[row_unit, ] * surface_share
  from_below <- below$lost * keep$below
  to_diss <- cbind(from_above[, 2], from_below[, 2], from_above[, 1], from_below[, 1], solid$lost * keep$soil)
  to_diss[, 5:6] <- to_diss[, 5:6] + input$dissolved / 2

  # 2. Dissolved pools : decomposition, runoff and drainage act together
  k_all <- k$diss + k$runoff + k$drainage                    # vectors k$runoff, k$drainage : same for all pools
  diss  <- decay(S$diss, to_diss, k_all)
  part  <- function(k_one) ifelse(k_all > 0, diss$lost * k_one / k_all, 0)
  decomposed <- part(k$diss)
  by_runoff   <- rowSums(part(k$runoff))
  by_drainage <- rowSums(part(k$drainage))

  # 3. What is decomposed and not lost to the air goes back to the soil pools
  back <- decomposed * keep$soil
  f_ap <- active_to_passive[row_unit]
  Ls_above <- lignin_above[row_unit]
  active  <- back[, 1] + back[, 2] + back[, 3] * (1 - Ls_above) + back[, 4] * (1 - lignin_below) +
             back[, 6] * (1 - slow_to_passive) + back[, 7]
  slow    <- back[, 3] * Ls_above + back[, 4] * lignin_below + back[, 5] * (1 - f_ap)
  passive <- back[, 5] * f_ap + back[, 6] * slow_to_passive

  new <- list(above = above$new, below = below$new, soil = solid$new + cbind(active, slow, passive), diss = diss$new)
  flux <- list(
    air_litter = rowSums(above$lost * (1 - keep$above)) + rowSums(by_layer(rowSums(below$lost * (1 - keep$below)))),
    air_soil   = rowSums(by_layer((rowSums(solid$lost) + rowSums(decomposed)) * (1 - keep$soil))),
    runoff     = rowSums(by_layer(by_runoff)),
    drainage   = rowSums(by_layer(by_drainage)))
  error <- check_balance(start, total(new) + Reduce(`+`, flux), min(sapply(new, min)))
  list(S = new, flux = flux, error = error)
}

# --- 3.19 Run a series of months ---------------------------------------------------------------------------
empty_stocks <- function() list(above = matrix(0, n_units, 2), below = matrix(0, n_rows, 2),
                                soil = matrix(0, n_rows, 3), diss = matrix(0, n_rows, 7))
flux_names <- c("air_litter", "air_soil", "runoff", "drainage")

run_months_11_layers <- function(p, C, Hg, months, with_inputs = TRUE, record = FALSE) {
  opt <- p$opt
  n_steps <- opt$steps_per_month
  dt <- 1 / 12 / n_steps
  worst <- 0
  if (record) {                          # annual means of the stocks, annual sums of the fluxes
    n_years <- length(months) / 12
    one <- list(soil = array(0, c(n_rows, 3, n_years)), diss = array(0, c(n_rows, 7, n_years)),
                litter = matrix(0, n_units, n_years), flux = array(0, c(n_units, 4, n_years), list(NULL, flux_names, NULL)))
    out <- list(C = one, Hg = one)
  }
  # Dissolved pools, rates without climate (yr-1), order of diss_pools
  k_dissolved <- matrix(365 / c(rep(tau_doc_labile, 5), rep(tau_doc_stable, 2)), n_rows, 7, byrow = TRUE)
  for (i in seq_along(months)) {
    m <- months[i]
    # Rates x time step
    Ls_above <- p$lignin_above[, m]
    Ls_below <- p$lignin_below[, m]
    f_soil <- p$f_soil[, m]
    f_doc  <- p$f_temp[row_unit, m]                     # no moisture effect on dissolved matter; Fortran
    k <- list(above = dt * p$f_surface[, m] * cbind(exp(-lignin_effect * Ls_above) / tau_litter[[1]], 1 / tau_litter[[2]]),
              below = dt * f_soil * cbind(exp(-lignin_effect * Ls_below) / tau_litter[[1]], 1 / tau_litter[[2]]),
              soil  = dt * f_soil * p$k_soil)
    e <- export_rates(opt, m)
    k_doc <- dt * k_dissolved * f_doc
    k_C  <- c(k, list(diss = k_doc * p$free_C,  runoff = e$runoff * p$free_C / n_steps,  drainage = e$drainage_C * p$free_C / n_steps))
    k_Hg <- c(k, list(diss = k_doc * p$free_Hg, runoff = e$runoff * p$free_Hg / n_steps, drainage = e$drainage_Hg * p$free_Hg / n_steps))

    # Shares not lost to the air, structural then metabolic. Hg : a share fd of the respired share is emitted.
    keep_C <- list(above = cbind(frac_struct_surf * (1 - Ls_above) + frac_lignin * Ls_above, frac_metab),
                   below = cbind(frac_struct_soil * (1 - Ls_below) + frac_lignin * Ls_below, frac_metab), soil = CUE)
    keep_Hg <- list(above = 1 - opt$fd_org * (1 - keep_C$above), below = 1 - opt$fd_org * (1 - keep_C$below),
                    soil = 1 - opt$fd_min * (1 - CUE))

    # Inputs of one step
    split_litter <- function(surface, below, dissolved, share) {
      fa <- p$q_above$metabolic[, m]
      fb <- p$q_below$metabolic[, m]
      list(above = with_inputs * dt * surface[, m] * cbind(1 - fa, fa),
           below = with_inputs * dt * (below[, m] * cbind(1 - fb, fb))[row_unit, ] * p$root_share,
           dissolved = with_inputs * dt * dissolved[row_unit, m] * share)
    }
    layer1 <- as.numeric(row_layer == 1)                     # DOC of rain and throughfall enters layer 1; Fortran
    in_C  <- split_litter(C_in_surface, C_in_soil, C_throughfall, layer1 * opt$dissolved_input)
    in_Hg <- split_litter(Hg_in_surface, Hg_in_soil, Hg_deposition, p$deposition_share)

    for (s in 1:n_steps) {
      c_step  <- one_step_11_layers(C,  in_C,  k_C,  keep_C,  Ls_above, Ls_below, p$surface_share)
      hg_step <- one_step_11_layers(Hg, in_Hg, k_Hg, keep_Hg, Ls_above, Ls_below, p$surface_share)
      C  <- c_step$S
      Hg <- hg_step$S
      worst <- max(worst, c_step$error, hg_step$error)
      if (record) {
        y <- ceiling(i / 12)
        w <- 1 / 12 / n_steps
        for (x in c("C", "Hg")) {
          st <- if (x == "C") c_step else hg_step
          out[[x]]$soil[, , y] <- out[[x]]$soil[, , y] + w * st$S$soil
          out[[x]]$diss[, , y] <- out[[x]]$diss[, , y] + w * st$S$diss
          out[[x]]$litter[, y] <- out[[x]]$litter[, y] + w * (rowSums(st$S$above) + rowSums(by_layer(rowSums(st$S$below))))
          out[[x]]$flux[, , y] <- out[[x]]$flux[, , y] + do.call(cbind, st$flux)
        }
      }
    }
  }
  end <- list(C = C, Hg = Hg, worst = worst)
  if (record) end$out <- out
  end
}

# --- 3.20 Spin-up -----------------------------------------------------------------------------------------------
# The model is linear : stocks after one cycle = A x (stocks before) + b. Litter receives nothing from the other
# pools, so it is solved first, pool by pool. Then A (10 x 10 in each row) is found with 10 short runs, and
# the equilibrium is solved directly : stocks = (I - A)^-1 b.
spinup_11_layers <- function(p) {
  months <- which(month_year %in% spinup_years)
  zero <- empty_stocks()
  C <- Hg <- zero
  ones <- zero
  ones$above[] <- 1
  ones$below[] <- 1
  b <- run_months_11_layers(p, zero, zero, months)
  a <- run_months_11_layers(p, ones, ones, months, with_inputs = FALSE)
  for (x in c("above", "below")) {
    C[[x]]  <- b$C[[x]]  / (1 - a$C[[x]])
    Hg[[x]] <- b$Hg[[x]] / (1 - a$Hg[[x]])
  }
  b <- run_months_11_layers(p, C, Hg, months)
  AC <- AH <- array(0, c(10, 10, n_rows))
  for (j in 1:10) {
    start <- zero
    if (j <= 3) start$soil[, j] <- 1 else start$diss[, j - 3] <- 1
    r <- run_months_11_layers(p, start, start, months, with_inputs = FALSE)
    AC[, j, ] <- t(cbind(r$C$soil,  r$C$diss))
    AH[, j, ] <- t(cbind(r$Hg$soil, r$Hg$diss))
  }
  solve_rows <- function(A, end) {
    b <- t(cbind(end$soil, end$diss))
    x <- sapply(1:n_rows, function(i) solve(diag(10) - A[, , i], b[, i]))
    x[abs(x) < 1e-12] <- 0
    t(x)
  }
  x <- solve_rows(AC, b$C);  C$soil  <- x[, 1:3]; C$diss  <- x[, 4:10]
  x <- solve_rows(AH, b$Hg); Hg$soil <- x[, 1:3]; Hg$diss <- x[, 4:10]
  again <- run_months_11_layers(p, C, Hg, months)                    # check : one more cycle must change nothing
  size  <- function(S) sum(sapply(S, sum))
  drift <- max(abs(again$C$soil - C$soil) / max(C$soil), abs(again$Hg$soil - Hg$soil) / max(Hg$soil),
               abs(size(again$C) / size(C) - 1), abs(size(again$Hg) / size(Hg) - 1))
  if (drift > 1e-8) stop("Spin-up is not at equilibrium : ", drift)
  list(C = C, Hg = Hg, drift = drift)
}

# --- 3.21 Tables : means of the grid cells -------------------------------------------------------------------------------
cell_names <- sort(unique(units$cell))
cell_sum <- function(x) rowsum(x * units$fraction, units$cell)[cell_names, , drop = FALSE]     # [unit, ...] -> [cell, ...]

# One line per cell, layer and period
profile_table <- function(sim) {
  periods <- list("1901-1920" = 1901:1920, "2010-2019" = 2010:2019)
  do.call(rbind, lapply(names(periods), function(name) {
    y <- years %in% periods[[name]]
    column <- function(x) as.vector(cell_sum(by_layer(x)))                  # all cells of layer 1, then layer 2...
    average <- function(a) apply(a[, , y], 1:2, mean)
    C <- average(sim$out$C$soil); Hg <- average(sim$out$Hg$soil)
    DOC <- rowSums(average(sim$out$C$diss)); DOHg <- rowSums(average(sim$out$Hg$diss))
    data.frame(cell = rep(cell_names, n_layers), period = name, layer = rep(1:n_layers, each = length(cell_names)),
               C_active = column(C[, 1]), C_slow = column(C[, 2]), C_passive = column(C[, 3]),
               Hg_active = column(Hg[, 1]), Hg_slow = column(Hg[, 2]), Hg_passive = column(Hg[, 3]),
               DOC_free = column(DOC * sim$p$free_C), DOC_adsorbed = column(DOC * (1 - sim$p$free_C)), DOHg = column(DOHg))
  }))
}
# One line per cell and year
annual_table_11_layers <- function(sim) {
  upper <- row_layer <= 7                                                    # 0-18.6 cm
  soil_sum <- function(a) apply(a * upper, c(1, 3), sum)
  total <- function(x) as.vector(cell_sum(rowsum(x, row_unit)))
  flux  <- function(x, f) as.vector(cell_sum(sim$out[[x]]$flux[, f, ]))
  data.frame(cell = rep(cell_names, length(years)), year = rep(years, each = length(cell_names)),
             C_soil_0_18cm = total(soil_sum(sim$out$C$soil)), Hg_soil_0_18cm = total(soil_sum(sim$out$Hg$soil)),
             DOC_0_2m = total(apply(sim$out$C$diss, c(1, 3), sum)), DOHg_0_2m = total(apply(sim$out$Hg$diss, c(1, 3), sum)),
             C_litter = as.vector(cell_sum(sim$out$C$litter)), Hg_litter = as.vector(cell_sum(sim$out$Hg$litter)),
             CO2_litter = flux("C", "air_litter"), CO2_soil = flux("C", "air_soil"),
             DOC_runoff = flux("C", "runoff"), DOC_drainage = flux("C", "drainage"),
             Hg_air_litter = flux("Hg", "air_litter"), Hg_air_soil = flux("Hg", "air_soil"),
             DOHg_runoff = flux("Hg", "runoff"), DOHg_drainage = flux("Hg", "drainage"))
}


# ------------------------------- 3D. SIMULATION AND TESTS -------------------------------

# --- 3.22 Same call for the two structures ----------------------------------------------------------------
is_one_layer <- function(opt) opt$structure == "1_layer"
prepare    <- function(opt) if (is_one_layer(opt)) prepare_1_layer(opt) else prepare_11_layers(opt)
spinup     <- function(p)   if (is_one_layer(p$opt)) spinup_1_layer(p) else spinup_11_layers(p)
run_months <- function(p, ...) if (is_one_layer(p$opt)) run_months_1_layer(p, ...) else run_months_11_layers(p, ...)
annual_table <- function(sim) if (is_one_layer(sim$opt)) annual_table_1_layer(sim) else annual_table_11_layers(sim)

# --- 3.23 Full simulation : spin-up, then 1901-2022 ------------------------------------------------------------
# Example : simulate(structure = "1_layer", setting = "CENTURY", leaching = 3)
simulate <- function(...) {
  p <- prepare(make_options(...))
  start <- spinup(p)
  r <- run_months(p, start$C, start$Hg, 1:n_months, record = TRUE)
  if (is_one_layer(p$opt)) sim <- r                                      # monthly stocks and fluxes [unit, pool, month]
  else sim <- list(end = r[c("C", "Hg")], out = r$out, worst = r$worst)  # last stocks, annual means and sums
  c(sim, list(opt = p$opt, p = p, start = start))
}

# "parallel" comes with R. On Windows only one core can be used.
cores <- if (.Platform$OS.type == "windows") 1 else max(1, parallel::detectCores() - 1)

# --- 3.24 Tests -------------------------------------------------------------------------------------------------------
say <- function(name, value, limit) {
  ok <- is.finite(value) && value <= limit
  cat(sprintf("  %-70s %.2e  %s\n", name, value, if (ok) "OK" else "FAILED"))
  ok
}
rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-9))

test_1_layer <- function(...) {
  sim <- simulate(structure = "1_layer", ...)
  tab <- transfer_table(sim$opt, sim$p$Ls_surf[, 1], sim$p$Ls_soil[, 1])
  # Balance over the whole simulation, independent of the check made at each step
  total <- function(S, i) rowSums(S[, , i])
  err_C <- rowSums(C_in_surface + C_in_soil) / 12 - apply(sim$CO2 + sim$C_leached, 1, sum) -
           (total(sim$C, n_months) - rowSums(sim$start$C))
  err_H <- rowSums(Hg_in_surface + Hg_in_soil + Hg_deposition) / 12 -
           apply(sim$Hg_air + sim$Hg_leached, 1, sum) -
           rowSums(sim$Hg_air_deposition + sim$Hg_leached_deposition) -
           (total(sim$Hg, n_months) - rowSums(sim$start$Hg))
  ok <- c(say("C and Hg balance, worst step", sim$worst, max_imbalance),
          say("Transfers of each pool sum to 1", max(abs(apply(tab$to, 1:2, sum) - 1)), 1e-12),
          say("Transfer shares below zero", -min(tab$to), 0),
          say("C balance 1901-2022", max(abs(err_C) / (1e-9 + rowSums(C_in_surface + C_in_soil) / 12)), 1e-9),
          say("Hg balance 1901-2022", max(abs(err_H) / (1e-9 + rowSums(Hg_deposition) / 12)), 1e-9),
          say("Spin-up : drift after one more cycle", sim$start$drift, 1e-8))
  if (sim$opt$leaching == 1 && sim$opt$moisture == "volumetric") {
    cycle <- which(month_year %in% spinup_years)
    # No input, no emission, no water : total Hg must stay constant
    saved <- list(water_out, runoff)
    water_out[, ] <<- 0
    runoff[, ] <<- 0
    r <- run_months(prepare(modifyList(sim$opt, list(fd_min = 0, fd_org = 0))), sim$start$C, sim$start$Hg, cycle, with_inputs = FALSE)
    ok <- c(ok, say("Hg constant without input, emission and water", rel(rowSums(r$Hg), rowSums(sim$start$Hg)), 1e-9))
    # Without outflow the four leaching versions must be identical
    r <- lapply(1:4, function(w) run_months(prepare(modifyList(sim$opt, list(leaching = w))),
                                            sim$start$C, sim$start$Hg, cycle))
    ok <- c(ok, say("No outflow : leaching 1, 2, 3 and 4 identical",
                    max(sapply(r[2:4], function(x) rel(x$Hg, r[[1]]$Hg))), 1e-12))
    water_out <<- saved[[1]]
    runoff <<- saved[[2]]
    # Doubling the Hg inputs must double the Hg stocks
    saved <- list(Hg_in_surface, Hg_in_soil, Hg_deposition)
    Hg_in_surface <<- 2 * Hg_in_surface; Hg_in_soil <<- 2 * Hg_in_soil; Hg_deposition <<- 2 * Hg_deposition
    double <- spinup(sim$p)
    Hg_in_surface <<- saved[[1]]; Hg_in_soil <<- saved[[2]]; Hg_deposition <<- saved[[3]]
    ok <- c(ok, say("Twice the Hg inputs : twice the Hg stock", rel(rowSums(double$Hg), 2 * rowSums(sim$start$Hg)), 1e-9))
  }
  all(ok)
}

# Time step, 1 layer : equilibrium with 1 step per month against 30, then one year with 30-minute steps. For information.
test_time_step <- function(setting) {
  a <- prepare(make_options(structure = "1_layer", setting = setting))
  b <- a
  b$opt$steps_per_month <- 30
  ea <- spinup(a)
  eb <- spinup(b)
  main <- units$fraction > 0.05
  cat(sprintf("  Equilibrium stocks, monthly / daily = C %.3f, Hg %.3f (median)\n",
              median((rowSums(ea$C) / rowSums(eb$C))[main]), median((rowSums(ea$Hg) / rowSums(eb$Hg))[main])))
  b$opt$steps_per_month <- 1460
  ya <- run_months(a, eb$C, eb$Hg, 1:12)
  yb <- run_months(b, eb$C, eb$Hg, 1:12)
  cat(sprintf("  One year, monthly against 30-minute steps, largest difference = C %.2f %%, Hg %.2f %%\n",
              100 * max(abs(rowSums(ya$C) / rowSums(yb$C) - 1)[main]), 100 * max(abs(rowSums(ya$Hg) / rowSums(yb$Hg) - 1)[main])))
  TRUE
}

test_11_layers <- function(...) {
  sim <- simulate(structure = "11_layers", ...)
  p <- sim$p
  stock <- function(S) rowSums(S$above) + rowSums(by_layer(rowSums(S$below) + rowSums(S$soil) + rowSums(S$diss)))
  in_C  <- rowSums(C_in_surface + C_in_soil + p$opt$dissolved_input * C_throughfall) / 12
  in_Hg <- rowSums(Hg_in_surface + Hg_in_soil + Hg_deposition) / 12
  balance <- function(x, input) max(abs(input - rowSums(sim$out[[x]]$flux) - (stock(sim$end[[x]]) - stock(sim$start[[x]]))) /
                                      pmax(input, 0.001))     # some PFTs have no litter
  ok <- c(say("C and Hg balance, worst step", sim$worst, max_imbalance),
          say("C balance 1901-2022, from stocks and fluxes", balance("C", in_C), 1e-9),
          say("Hg balance 1901-2022, from stocks and fluxes", balance("Hg", in_Hg), 1e-9),
          say("Spin-up : drift after one more cycle", sim$start$drift, 1e-8),
          say("Layer shares of root litter, surface litter, deposition sum to 1",
              max(abs(sapply(p[c("root_share", "surface_share", "deposition_share")], function(s) rowSums(by_layer(s))) - 1)), 1e-12))
  if (length(list(...)) == 0) {                                # default options
    closed <- modifyList(p, list(opt = modifyList(p$opt, list(fd_min = 0, fd_org = 0))))
    saved <- list(runoff, drainage)
    runoff[] <<- 0; drainage[] <<- 0
    r <- run_months(closed, sim$start$C, sim$start$Hg, 1:240, with_inputs = FALSE)
    runoff <<- saved[[1]]; drainage <<- saved[[2]]
    ok <- c(ok, say("Hg constant without input, emission and export", max(abs(stock(r$Hg) / stock(sim$start$Hg) - 1)), 1e-9))
  }
  all(ok)
}

# Combinations that do not exist must stop with a message, and are printed
test_refused_options <- function() {
  one <- function(...) list(structure = "1_layer", ...)
  eleven <- function(...) list(structure = "11_layers", ...)
  cases <- list(list(structure = "3_layers"), one(leching = 3), one(leaching = 5), one(runoff_law = "simple"), one(phi = 0.2),
                one(leaching = 3, beta = 0.1), one(leach_deposition = TRUE), one(setting = "CENTURY", moisture = "relative"),
                eleven(leaching = 3), eleven(climate = "CENTURY"), eleven(setting = "CENTURY"), eleven(deposition_layers = 12), eleven(deposition_index = TRUE))
  if (water_source == "century") cases <- c(cases, list(one(leaching = 4, beta = "cell")))
  refused <- sapply(cases, function(x) {
    message <- tryCatch({ do.call(make_options, x); NA }, error = conditionMessage)
    cat("  ", paste(names(x), unlist(x), sep = " = ", collapse = ", "), "\n      ->", message, "\n")
    !is.na(message)
  })
  all(refused)
}

run_tests <- function() {
  job <- function(name, f, ...) list(name = name, f = f, options = list(...))
  jobs <- list(job("Refused options", test_refused_options))
  if (soil_structure == "1_layer") {
    for (setting in c("ORCHIDEE", "CENTURY")) {
      for (v in 1:4) jobs <- c(jobs, list(job(paste0("1 layer, setting ", setting, ", leaching ", v), test_1_layer, setting = setting, leaching = v)))
      jobs <- c(jobs, list(job(paste("Time step, setting", setting), test_time_step, setting)))
    }
    for (v in c(1, 3)) jobs <- c(jobs, list(job(paste("1 layer, relative moisture, leaching", v), test_1_layer, moisture = "relative", leaching = v)))
  } else jobs <- c(jobs, list(
    job("11 layers, default options", test_11_layers),
    job("11 layers, runoff without the second water factor", test_11_layers, runoff_law = "simple"),
    job("11 layers, Hg drainage as DOC", test_11_layers, drainage_law_Hg = "as_C"),
    job("11 layers, Hg deposition in 5 layers", test_11_layers, deposition_layers = 5),
    job("11 layers, options of the run v1809", test_11_layers, deposition_layers = 5, deposition_index = TRUE, fd_min = 0.053),
    job("11 layers, relative moisture", test_11_layers, moisture = "relative"),
    job("11 layers, no DOC in rain and throughfall", test_11_layers, dissolved_input = FALSE)))
  results <- parallel::mclapply(jobs, function(x) {
    text <- capture.output(ok <- do.call(x$f, x$options))
    list(text = c(x$name, text), ok = ok)
  }, mc.cores = cores, mc.preschedule = FALSE)
  for (i in seq_along(jobs)) if (is.list(results[[i]])) cat(results[[i]]$text, sep = "\n") else cat(jobs[[i]]$name, ": FAILED\n", results[[i]], "\n")
  if (!all(sapply(results, function(x) is.list(x) && x$ok))) stop("Some tests failed")
  cat("All tests passed\n")
}


# =============================================================================
# 4. SIMULATION
# =============================================================================
# Usage : see the top of the file. Time on 4 cores : 1 to 2 minutes for "run", 2 to 3 minutes for "test".
if (mode == "run") dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (mode == "test") run_tests()


if (mode == "run" && soil_structure == "1_layer") {

  # --- 4.1 One layer : list of simulations ---------------------------------------------------
  runs <- list(
    "ORCHIDEE, leaching 1" = list(setting = "ORCHIDEE", leaching = 1),
    "ORCHIDEE, leaching 2" = list(setting = "ORCHIDEE", leaching = 2),
    "ORCHIDEE, leaching 3" = list(setting = "ORCHIDEE", leaching = 3),
    "CENTURY, leaching 1"  = list(setting = "CENTURY",  leaching = 1),
    "CENTURY, leaching 2"  = list(setting = "CENTURY",  leaching = 2),
    "CENTURY, leaching 3"  = list(setting = "CENTURY",  leaching = 3),
    # sensitivity of leaching 3
    "ORCHIDEE, leaching 3, phi 0.2" = list(setting = "ORCHIDEE", leaching = 3, phi = 0.2),   # before calibration
    "CENTURY, leaching 3, phi 0.2"  = list(setting = "CENTURY",  leaching = 3, phi = 0.2),
    "ORCHIDEE, leaching 3, phi 1" = list(setting = "ORCHIDEE", leaching = 3, phi = 1),
    "CENTURY, leaching 3, phi 1"  = list(setting = "CENTURY",  leaching = 3, phi = 1),
    "ORCHIDEE, leaching 3, deposition leached" = list(setting = "ORCHIDEE", leaching = 3, leach_deposition = TRUE),
    # leaching 4 (provisional) : surface runoff only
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
    if (cell_set == "sites" && name %in% c("ORCHIDEE, leaching 1", "CENTURY, leaching 1")) {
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
  tables <- parallel::mclapply(names(runs), one_run, mc.cores = cores, mc.preschedule = FALSE)
  failed <- !sapply(tables, is.data.frame)
  if (any(failed)) stop("Simulation failed: ", paste(names(runs)[failed], collapse = "; "))
  annual <- do.call(rbind, tables)
  main_runs <- annual[grepl("leaching [1-4]$", annual$run), ]   # with the moisture test
  write.csv(format(main_runs, digits = 6), paste0(out_dir, "annual_all_units.csv"), row.names = FALSE, quote = 1)

  # --- 4.2 One layer : cell means, weighted by the PFT fractions, as in ORCHIDEE-Hg profiles ----------
  # With the sites, only the cells of the broadleaf (PFT 6) sites
  cells6 <- if (cell_set == "sites") soil$cell[soil$pft_sites == 6] else soil$cell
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

  # --- 4.3 One layer : comparison table : mean of the cells, 2010-2019 -------------------------------------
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
}

if (mode == "run" && soil_structure == "11_layers") {

  # --- 4.4 Eleven layers : simulations and tables ----------------------------------------
  runs <- list("11 layers, default" = list(), "Runoff without the second water factor" = list(runoff_law = "simple"),
               "Hg deposition in 5 layers" = list(deposition_layers = 5), "Relative moisture" = list(moisture = "relative"))
  results <- parallel::mclapply(names(runs), function(name) {
    sim <- do.call(simulate, runs[[name]])
    list(profile = cbind(run = name, profile_table(sim)), annual = cbind(run = name, annual_table(sim)), worst = sim$worst)
  }, mc.cores = cores)
  if (!all(sapply(results, is.list))) stop(results[!sapply(results, is.list)][[1]])
  profile <- do.call(rbind, lapply(results, `[[`, "profile"))
  annual  <- do.call(rbind, lapply(results, `[[`, "annual"))
  cat("Largest C or Hg balance error of a step :", max(sapply(results, `[[`, "worst")), "\n")
  save_table <- function(x, name) {
    number <- sapply(x, is.numeric)
    x[number] <- lapply(x[number], signif, 6)
    write.csv(x, paste0(out_dir, name), row.names = FALSE)
  }
  save_table(profile, "profiles_by_cell.csv")
  save_table(annual, "annual_by_cell.csv")

  # --- 4.5 Stocks of 0-18.6 cm by cell, against ORCHIDEE-Hg. The structure with 1 layer is run too, on the same cells ---
  profiles$cell <- paste(profiles$lat, profiles$lon)
  soil_0_18 <- function(x) {
    x <- x[x$layer <= 7, ]
    aggregate(data.frame(C_soil = x$C_active + x$C_slow + x$C_passive, Hg_soil = x$Hg_active + x$Hg_slow + x$Hg_passive),
              x[intersect(c("run", "cell", "period"), names(x))], sum)
  }
  one_layer <- function(name) {
    a <- annual_table(do.call(simulate, c(structure = "1_layer", runs_1[[name]])))
    a$cell <- paste(a$lat, a$lon)
    do.call(rbind, lapply(list(1901:1920, 2010:2019), function(y) {
      t <- a[a$year %in% y, ]
      x <- rowsum(with(t, cbind(C_active + C_slow + C_passive, Hg_active + Hg_slow + Hg_passive) * fraction), t$cell) / length(y)
      data.frame(run = name, cell = rownames(x), period = paste(range(y), collapse = "-"), C_soil = x[, 1], Hg_soil = x[, 2], row.names = NULL)
    }))
  }
  leaching4 <- if (water_source == "orchidee") "1 layer, leaching 4 (beta by cell)" else "1 layer, leaching 4 (beta by vegetation)"
  runs_1 <- setNames(list(list(leaching = 3), list(leaching = 4)), c("1 layer, leaching 3 (phi = 0.081)", leaching4))
  stocks <- rbind(soil_0_18(profile), do.call(rbind, parallel::mclapply(names(runs_1), one_layer, mc.cores = min(2, cores))))
  target <- soil_0_18(profiles)
  stocks <- merge(stocks, target, by = c("cell", "period"), suffixes = c("", "_orchidee"))
  save_table(stocks, "stocks_0_18cm_by_cell.csv")
  scores <- do.call(rbind, lapply(split(stocks, list(stocks$run, stocks$period)), function(x) {
    ratio_C <- x$C_soil / x$C_soil_orchidee
    ratio_Hg <- x$Hg_soil / x$Hg_soil_orchidee
    data.frame(run = x$run[1], period = x$period[1], cells = nrow(x),
      Hg_mg_m2 = mean(x$Hg_soil) / 1000, Hg_orchidee = mean(x$Hg_soil_orchidee) / 1000, Hg_median_ratio = median(ratio_Hg),
      Hg_within_25pct = sum(abs(ratio_Hg - 1) <= 0.25), Hg_within_factor_2 = sum(abs(log2(ratio_Hg)) <= 1),
      Hg_rank_cor = cor(x$Hg_soil, x$Hg_soil_orchidee, method = "spearman"),
      C_kg_m2 = mean(x$C_soil) / 1000, C_orchidee = mean(x$C_soil_orchidee) / 1000, C_median_ratio = median(ratio_C),
      C_within_25pct = sum(abs(ratio_C - 1) <= 0.25), C_rank_cor = cor(x$C_soil, x$C_soil_orchidee, method = "spearman"))
  }))
  save_table(scores[order(scores$period, scores$run), ], "scores.csv")
  options(width = 250)
  print(cbind(scores[1:3], signif(scores[-(1:3)], 3)), row.names = FALSE)
}


# =============================================================================
# 5. FIGURES
# =============================================================================
if (mode == "run" && soil_structure == "1_layer") {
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

  # --- 5.2 Mean stocks by pool, setting and leaching ------------------------------------------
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
  title(paste("Soil Hg, mean of the", length(cells6), "grid cells"), adj = 0)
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


if (mode == "run" && soil_structure == "11_layers") {
  open_png <- function(name, width, height) png(paste0(out_dir, name), width = width, height = height, units = "in", res = 200)
  blue <- "#0072B2"; orange <- "#D55E00"

  # --- 5.6 Soil Hg and C by grid cell, 11 layers and 1 layer against ORCHIDEE-Hg ---------------------
  open_png("fig1_stocks_by_cell.png", 7.6, 4.3)
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1), oma = c(1.6, 0, 0, 0))
  s <- stocks[stocks$period == "2010-2019", ]
  eleven <- s[s$run == "11 layers, default", ]
  one <- s[s$run == leaching4, ]
  for (x in c("Hg", "C")) {
    a <- paste0(x, "_soil"); b <- paste0(a, "_orchidee")
    unit <- if (x == "Hg") "(mg m-2)" else "(kg m-2)"
    limits <- range(eleven[c(a, b)], one[c(a, b)]) / 1000
    plot(limits, limits, type = "n", log = "xy", xlab = paste("ORCHIDEE-Hg", unit), ylab = paste("CENTURY-Hg", unit))
    abline(0, 1); abline(log10(2), 1, lty = 3); abline(-log10(2), 1, lty = 3)
    points(one[[b]] / 1000, one[[a]] / 1000, col = orange)
    points(eleven[[b]] / 1000, eleven[[a]] / 1000, pch = 16, col = blue)
    title(if (x == "Hg") "Soil Hg, 0-18.6 cm" else "Soil C, 0-18.6 cm", adj = 0)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c("11 layers", "1 layer, leaching 4", "1:1", "factor 2"), pch = c(16, 1, NA, NA), lty = c(NA, NA, 1, 3),
         col = c(blue, orange, "black", "black"), bty = "n", ncol = 4, cex = 0.8, text.width = c(0.12, 0.22, 0.07, 0.1))
  dev.off()

  # --- 5.7 Mean stock of each layer ------------------------------------------------------------------------
  layer_mean <- function(x) {
    x <- x[x$period == "2010-2019", ]
    cbind("Soil Hg (mg m-2)" = tapply(x$Hg_active + x$Hg_slow + x$Hg_passive, x$layer, mean) / 1000,
          "DOHg (ug m-2)" = tapply(x$DOHg, x$layer, mean),
          "Soil C (kg m-2)" = tapply(x$C_active + x$C_slow + x$C_passive, x$layer, mean) / 1000,
          "DOC, free and adsorbed (gC m-2)" = tapply(x$DOC_free + x$DOC_adsorbed, x$layer, mean))
  }
  model  <- layer_mean(profile[profile$run == "11 layers, default", ])
  orchid <- layer_mean(profiles)
  open_png("fig2_stocks_by_layer.png", 7.6, 6)
  par(mfrow = c(2, 2), mar = c(4, 4.6, 1, 1), oma = c(1.6, 0, 0, 0))
  limits_mm <- c(0, cumsum(thickness)) * 100
  for (x in colnames(model)) {
    plot(orchid[, x], 1:11, type = "b", xlim = c(0, max(model[, x], orchid[, x])), ylim = c(11, 1), yaxt = "n", ylab = "", xlab = x)
    lines(model[, x], 1:11, type = "b", pch = 16, col = blue)
    axis(2, 1:11, sprintf("%.3g", limits_mm[-1]), las = 1, cex.axis = 0.8)
    mtext("Bottom of the layer (cm)", 2, 3.3, cex = 0.7)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c("ORCHIDEE-Hg", "CENTURY-Hg, 11 layers"), pch = c(1, 16), lty = 1, col = c("black", blue), bty = "n", horiz = TRUE, cex = 0.85)
  dev.off()

  # --- 5.8 Soil Hg and C since 1901, mean of the cells --------------------------------------------------------
  open_png("fig3_time.png", 7.6, 3.6)
  par(mfrow = c(1, 2), mar = c(4, 4.2, 2, 1))
  now <- annual[annual$run == "11 layers, default", ]
  for (x in c("Hg", "C")) {
    columns <- grep(paste0("^", x, "_(actif|lent|passif)"), names(reference))
    orc <- tapply(rowSums(reference[columns]), reference$annee, mean) / 1000
    cen <- tapply(now[[paste0(x, "_soil_0_18cm")]], now$year, mean) / 1000
    plot(years, orc, type = "l", lwd = 2, ylim = c(0, max(orc, cen) * 1.1), xlab = "Year", ylab = if (x == "Hg") "Soil Hg (mg m-2)" else "Soil C (kg m-2)")
    lines(years, cen, lwd = 2, col = blue, lty = 2)
    title(paste0("Soil ", x, ", 0-18.6 cm"), adj = 0)
    legend("bottomright", c("ORCHIDEE-Hg", "CENTURY-Hg, 11 layers"), lwd = 2, lty = 1:2, col = c("black", blue), bty = "n", cex = 0.8)
  }
  dev.off()
  cat("Results written in", out_dir, "\n")
}
