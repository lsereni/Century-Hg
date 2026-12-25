# =============================================================================
# CENTURY-Hg version 2 : dissolved organic carbon (DOC) and dissolved Hg (DOHg)
# -----------------------------------------------------------------------------
# Version 1 (../century_hg.R) has one soil layer and no dissolved stock. Here DOC
# and DOHg are real stocks, with the pools, layers, exchanges and exports of
# ORCHIDEE-Hg v1.0 :
#
#   litter  --(decomposition)-->  7 dissolved pools  --(decomposition)-->  active, slow, passive
#   active, slow, passive  --(decomposition)-->  dissolved pools
#   rain and throughfall (DOC), Hg deposition  -->  dissolved pools of layer 1
#   dissolved pools  -->  adsorbed part; surface runoff (layers 1-5); drainage (layer 11)
#
# 11 layers, 0 to 2 m. As in the published ORCHIDEE-Hg run, nothing moves from one
# layer to the next one (see 2.6). Mercury follows carbon : same rates, other losses.
#
# Differences with ORCHIDEE-Hg, by choice or for lack of data :
#   - one step per month (ORCHIDEE-Hg : 30 minutes), see option steps_per_month
#   - HYPOTHESIS : air temperature (PROVISIONAL, NOAA) in all layers (soil temperature is not published)
#   - HYPOTHESIS : soil water is the mean of the grid cell; surface runoff of the forest soil is used for all PFTs
#   (size of these effects : tests/test_assumptions.R)
#   - no flooded area, no land use change, no layer below 2 m
#
# Units : C in gC m-2, Hg in ug m-2, time in years, fluxes per m2 of PFT.
# Usage : Rscript century_hg_v2.R        simulation, tables and figures (base R only)
#         Rscript century_hg_v2.R test   conservation tests
#         add "century" to use the water computed by CENTURY : Rscript century_hg_v2.R run century
#
# Sections : 1. paths and data   2. parameters   3. functions
#            4. simulation       5. figures
# =============================================================================


# =============================================================================
# 1. PATHS AND DATA
# =============================================================================

main_dir <- "/mnt/project-files/century_hg/"         # <- change this on your computer
data_dir <- paste0(main_dir, "donnees_orchidee_grille/")   # 53 grid cells, eastern USA
new_dir  <- paste0(main_dir, "v2/data/")                   # data used by version 2 only
out_dir  <- paste0(main_dir, "v2/results/")
# Where does the soil water come from ?
#   "orchidee" = soil water, runoff and drainage published by ORCHIDEE-Hg (default)
#   "century"  = computed by the water budget of CENTURY 4.5, file water/century_water.R
# Change it here, or give it after the mode in the terminal : Rscript century_hg_v2.R run century
water_source <- c(commandArgs(trailingOnly = TRUE), NA, NA)[2]
if (is.na(water_source)) water_source <- "orchidee"
if (!water_source %in% c("orchidee", "century")) stop("water_source must be \"orchidee\" or \"century\"")
if (water_source == "century") out_dir <- paste0(main_dir, "v2/results_century_water/")
dir.create(out_dir, showWarnings = FALSE)

read_data <- function(name) read.csv(paste0(data_dir, name))
soil     <- read_data("sol_par_maille.csv")                  # clay, sand, bulk density
litter   <- read_data("entrees_annuelles_par_pft.csv")       # litter C and Hg, Hg deposition
wood     <- read_data("part_bois_litiere_annuelle.csv")      # share of wood in litter C
climate  <- read_data("climat_mensuel_par_maille.csv")       # runoff + drainage, soil water
air_temp <- read_data("temperature_air_mensuelle_provisoire.csv")       # PROVISIONAL (NOAA nClimGrid)
if (water_source == "orchidee")
  surface_runoff <- read_data("ruissellement_surface_et_dohg_annuel.csv") # surface runoff
reference  <- read_data("reference_stocks_0_18cm_par_maille.csv")       # ORCHIDEE-Hg stocks, every year
throughfall <- read.csv(paste0(new_dir, "doc_throughfall_by_pft.csv"))       # DOC in rain and throughfall
profiles    <- read.csv(paste0(new_dir, "reference_profiles_by_cell.csv"))   # ORCHIDEE-Hg stocks by layer

years    <- 1901:2022
n_months <- 12 * length(years)
month_year   <- rep(years, each = 12)
month_number <- rep(1:12, length(years))

# A "unit" is one PFT in one grid cell
units <- unique(litter[, c("maille_lat", "maille_lon", "pft", "fraction_pft")])
names(units) <- c("lat", "lon", "pft", "fraction")
units <- units[units$fraction > 1e-4, ]
units$cell <- paste(units$lat, units$lon)
n_units <- nrow(units)
unit_soil <- soil[match(units$cell, paste(soil$maille_lat, soil$maille_lon)), ]
clay <- unit_soil$argile
bulk_density <- unit_soil$densite_kg_m3                                 # kg m-3

# Layers of ORCHIDEE (m)
thickness <- c(0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68, 375.4, 750.7, 500.5) / 1000
n_layers <- 11
# ORCHIDEE-Hg does not use these limits to share litter and runoff between layers. It uses the depths
# "diaglev", close to the middle of each layer (Fortran vertical_soil.f90; checked with the restart files).
bottom <- c(0.489, 1.955, 5.865, 13.69, 29.33, 60.61, 123.2, 248.3, 498.5, 999.0, 1749.7) / 1000
top    <- c(0, bottom[-n_layers])
step   <- bottom - top
# A "row" is one unit in one layer : all units of layer 1, then all units of layer 2...
n_rows    <- n_units * n_layers
row_unit  <- rep(1:n_units, n_layers)
row_layer <- rep(1:n_layers, each = n_units)
by_layer  <- function(x) matrix(x, n_units, n_layers)       # vector of rows -> [unit, layer]

# Annual column -> matrix [unit, month] (per year). Monthly column -> matrix [unit, month].
annual_to_matrix <- function(table, column) {
  key  <- paste(table[[1]], table[[2]], table[[3]], table[[4]])          # lat, lon, pft, year
  want <- paste(rep(units$cell, n_months), units$pft, rep(month_year, each = n_units))
  matrix(table[[column]][match(want, key)], n_units, n_months)
}
monthly_to_matrix <- function(table, column) {
  key  <- paste(table$maille_lat, table$maille_lon, table$annee, table$mois)
  want <- paste(rep(units$cell, n_months), rep(month_year, each = n_units), rep(month_number, each = n_units))
  matrix(table[[column]][match(want, key)], n_units, n_months)
}
litter   <- litter[, c("maille_lat", "maille_lon", "pft", "annee", setdiff(names(litter), c("maille_lat", "maille_lon", "pft", "annee")))]
C_in_surface  <- annual_to_matrix(litter, "C_litiere_surface_gC_m2_an")
C_in_soil     <- annual_to_matrix(litter, "C_litiere_sol_gC_m2_an")
Hg_in_surface <- annual_to_matrix(litter, "Hg_litiere_surface_ug_m2_an")
Hg_in_soil    <- annual_to_matrix(litter, "Hg_litiere_sol_ug_m2_an")
Hg_deposition <- annual_to_matrix(litter, "Hg_depot_sol_ug_m2_an")
wood_surface  <- annual_to_matrix(wood, "part_bois_litiere_surface")
wood_soil     <- annual_to_matrix(wood, "part_bois_litiere_sol")
C_throughfall <- annual_to_matrix(throughfall, "DOC_throughfall_gC_m2_yr")

temperature <- monthly_to_matrix(air_temp, "T_corrigee_degC")                    # degC

# Outflow, surface runoff and drainage (mm per month), water of the 11 layers (mm)
if (water_source == "orchidee") {
  water_out   <- monthly_to_matrix(climate, "ruissellement_plus_drainage_mm")      # mm per month
  water <- lapply(1:n_layers, function(l) monthly_to_matrix(climate, sprintf("eau_couche%02d_kg_m2", l)))  # mm

  # Surface runoff is published per year, for the forest soil only. HYPOTHESES : its months follow runoff + drainage
  # (published per month), and drainage is the rest of this outflow (drainage alone is not published).
  runoff_key  <- paste(surface_runoff$maille_lat, surface_runoff$maille_lon, surface_runoff$annee)
  runoff_year <- matrix(surface_runoff$ruissellement_surface_foret_mm_an[
    match(paste(rep(units$cell, n_months), rep(month_year, each = n_units)), runoff_key)], n_units, n_months)
  water_out_year <- t(rowsum(t(water_out), month_year))[, match(month_year, years)]
  runoff_share   <- ifelse(water_out_year > 0, pmin(runoff_year / water_out_year, 1), 0)
  runoff   <- water_out * runoff_share                                             # mm per month
  drainage <- water_out - runoff                                                   # mm per month
} else {
  water_model <- new.env()
  water_model$commandArgs <- function(...) "none"                       # functions only
  sys.source(paste0(main_dir, "water/century_water.R"), envir = water_model)
  t_range <- read.csv(paste0(main_dir, "water/data/temperature_range_by_cell.csv"))   # Tmax - Tmin, PROVISIONAL (NOAA nClimGrid)
  budget <- water_model$water_for_units(
    water_model$make_site(soil, climate, air_temp, t_range, water_model$read_leaf(), reference), units$cell)
  runoff    <- budget$runoff
  drainage  <- budget$drainage
  water_out <- runoff + drainage
  water     <- budget$water
}

inputs <- c(list(C_in_surface, C_in_soil, Hg_in_surface, Hg_in_soil, Hg_deposition, wood_surface, wood_soil,
                 C_throughfall, temperature, runoff, drainage, clay, bulk_density), water)
if (any(sapply(inputs, anyNA))) stop("Missing values in the input data")


# =============================================================================
# 2. PARAMETERS (value, unit, source)
# =============================================================================
# Sources : "Fortran" = ORCHIDEE-Hg v1.0 code (Zenodo 10.5281/zenodo.22811756)
#           "run.def" = run file published with the US_east outputs (10.5281/zenodo.22811729)
#           "choice"  = our choice

# --- 2.1 Options of a simulation ------------------------------------------------
default_options <- list(
  moisture = "volumetric",    # water given to the moisture function : "volumetric" (as ORCHIDEE-Hg v1.0) or
                              #   "relative" (0 at wilting point, 1 at field capacity)
  runoff_law = "code",        # layers 1-5 lose  dissolved x runoff / W5 x f ,  W5 = water of layers 1-5
                              #   "code"   : f = water of the layer / W5, as in the Fortran
                              #   "simple" : f = 1
  drainage_law_Hg = "code",   # "code" : dissolved Hg x drainage / theta x thickness, as in the Fortran
                              #   "as_C" : divided by the thickness, as the Fortran does for DOC
  deposition_layers = 1,      # number of layers that receive the Hg deposition. The ORCHIDEE-Hg outputs show 1;
                              #   the published Fortran uses 5, by thickness (read in stomate_Hg.f90 l. 2809-2822, not run)
  fd_min  = 0.04,             # -, Hg/C emission factor, soil and dissolved matter; run.def
  fd_org  = 0.16,             # -, Hg/C emission factor, litter; run.def
  dissolved_input = TRUE,     # DOC brought by rain and throughfall (TF_DOC = y in run.def)
  steps_per_month = 1         # time steps per month
)

# --- 2.2 Pools --------------------------------------------------------------------
litter_pools <- c("structural", "metabolic")                # above the ground, and in each layer
soil_pools   <- c("active", "slow", "passive")
# Dissolved pools have the name of their source, as in ORCHIDEE-Hg
diss_pools   <- c("metab_above", "metab_below", "struct_above", "struct_below", "active", "slow", "passive")

# --- 2.3 Residence times at optimum -------------------------------------------------
tau_litter <- c(structural = 0.245, metabolic = 0.066)               # yr; Fortran
tau_soil   <- c(active = 0.149, slow = 5.48, passive = 241)          # yr; run.def
tau_doc    <- c(1.3, 1.3, 1.3, 1.3, 1.3, 60.4, 60.4) / 365           # yr; run.def (1.3 and 60.4 days)
lignin_effect <- 3                        # -, structural rate x exp(-3 x lignin share); Fortran
clay_effect   <- 0.75                     # -, active rate x (1 - 0.75 x clay); run.def FLUX_TOT_COEFF
crop_factor   <- c("12" = 1.2, "13" = 1.4)   # -, soil rate of C3 and C4 crops; run.def FLUX_TOT_COEFF

# --- 2.4 Litter quality and depth ------------------------------------------------------
lignin_leaf <- 0.22                       # gC gC-1, leaves, fruits, fine roots; run.def LC
lignin_wood <- 0.35                       # gC gC-1, wood; run.def LC
litter_CN   <- 40                         # gC gN-1; run.def CN
metab_max   <- 0.85                       # -; run.def METABOLIC_REF_FRAC
metab_slope <- 0.018                      # -, per unit of lignin/N; run.def METABOLIC_LN_RATIO
# Root litter decreases with depth as exp(-humcste x depth); m-1; run.def HYDROL_HUMCSTE, PFT 1 to 15
humcste <- c(5, 0.8, 0.8, 1, 0.8, 0.8, 1, 1, 0.8, 4, 4, 4, 4, 4, 10)
surface_layers <- 1:5                     # layers that receive the decomposed surface litter; Fortran sro_bottom

# --- 2.5 Shares that are not respired, transfers -----------------------------------------
CUE <- 0.55                               # -, soil and dissolved matter; run.def
frac_metab        <- 0.45                 # -, metabolic litter; run.def FRAC_SOIL_METAB_AA, AB
frac_struct_above <- 0.55                 # -, structural litter without lignin, surface; run.def FRAC_SOIL_STRUCT_AA
frac_struct_below <- 0.45                 # -, same, in the soil; run.def FRAC_SOIL_STRUCT_AB
frac_lignin       <- 0.70                 # -, lignin; run.def FRAC_SOIL_STRUCT_SA, SB
active_to_passive <- 0.004 / (0.15 + 0.68 * clay)   # -, the rest goes to slow; Fortran
slow_to_passive   <- 0.07                 # -, the rest goes to active; Fortran

# --- 2.6 Dissolved matter --------------------------------------------------------------------
# Adsorption : at each step, adsorbed / free = Kd x bulk density. Only the free part decomposes or leaves.
Kd_Hg <- 10^-5.3                          # m3 kg-1; Fortran stomate_Hg.f90
Kd_doc <- function() {                    # m3 kg-1, by row; Fortran stomate_soilcarbon.f90
  depth <- (top + bottom) / 2             # m
  depth[1] <- bottom[1] * 100 / 2         # the Fortran uses cm in layer 1 only (no effect : lower limit)
  Kd <- 10^(-3.1 + 0.2 * log10(100 * clay[row_unit]) + log10(depth[row_layer]))
  pmin(pmax(Kd, 10^-3.2), 10^-1.5)
}
# No movement between layers. The Fortran can carry DOC (not DOHg) with the water that goes from layer to
# layer, but this flux is computed only if CHECK_CWRR = TRUE (hydrol.f90 l. 6349). The run files of the end of the
# spin-up say FALSE; those of 1901-2022 are not published, but the outputs agree (tests/test_vertical_transport.R).
# Laura (2026-12-25) : FALSE was a mistake. This has to change when ORCHIDEE-Hg is run again.
# Bioturbation is off too (run.def : cryoturbate_doc_POC = n, Hg_cryoturb = n).

# --- 2.7 Wilting point and field capacity (m3 m-3), option moisture = "relative" -------------------
# Fortran mcw_fao and mcf_fao, texture class of ORCHIDEE : 1 coarse, 2 medium, 3 fine
wilting_point  <- c(0.0657, 0.0884, 0.1496)[unit_soil$classe_texture]
field_capacity <- c(0.1218, 0.1654, 0.2697)[unit_soil$classe_texture]
if (water_source == "century") {            # same limits as in the water budget (Gupta and Larson 1979)
  wilting_point  <- budget$wilting
  field_capacity <- budget$field
}

# --- 2.8 Spin-up and checks --------------------------------------------------------------------------
spinup_years  <- 1901:1920                # cycle repeated until equilibrium; HYPOTHESIS
max_imbalance <- 1e-9                     # -, relative C and Hg balance error allowed at each step; choice


# =============================================================================
# 3. FUNCTIONS
# =============================================================================

# --- 3.1 Climate effects ----------------------------------------------------------
f_temperature <- pmin(exp(0.69 * (temperature - 30) / 10), 1)     # [unit, month]; also the DOC effect
f_moisture <- function(theta, moisture) {                         # theta in m3 m-3, [unit, month]
  if (!moisture %in% c("volumetric", "relative")) stop("Unknown moisture option")
  m <- theta
  if (moisture == "relative") m <- pmin(pmax((theta - wilting_point) / (field_capacity - wilting_point), 0), 1)
  pmax(pmin(-1.1 * m^2 + 2.4 * m - 0.29, 1), 0.25)
}

# --- 3.2 Litter quality : metabolic share and lignin share of the structural input -----
litter_quality <- function(wood_share) {
  lignin <- lignin_leaf + (lignin_wood - lignin_leaf) * wood_share
  metab  <- pmax(pmin(metab_max - metab_slope * lignin * litter_CN, 1 - lignin), 0)
  list(metabolic = metab, lignin = pmin(lignin / (1 - metab), 1))
}

# --- 3.3 Lignin share of the structural litter, month by month ----------------------------
# The pool keeps the mean lignin share of what it received. The root profile does not
# matter here, because it changes structural C and lignin in the same way.
lignin_share <- function(C_input, quality, f_climate) {
  C_struct <- C_input / 12 * (1 - quality$metabolic)
  L_struct <- C_struct * quality$lignin
  C <- L <- rep(0, nrow(C_input))
  share <- quality$lignin
  spin  <- rep(which(month_year %in% spinup_years), 30)            # 30 cycles : equilibrium of litter
  for (m in c(spin, 1:n_months)) {
    C <- C + C_struct[, m]
    L <- L + L_struct[, m]
    s <- ifelse(C > 0, L / C, quality$lignin[, m])
    kept <- exp(-f_climate[, m] / tau_litter[["structural"]] * exp(-lignin_effect * s) / 12)
    C <- C * kept
    L <- L * kept
    share[, m] <- s
  }
  share
}

# --- 3.4 Everything that does not depend on the stocks -------------------------------------
prepare <- function(opt) {
  if (!opt$runoff_law %in% c("code", "simple")) stop("Unknown runoff_law")
  if (!opt$drainage_law_Hg %in% c("code", "as_C")) stop("Unknown drainage_law_Hg")
  p <- list(opt = opt)
  # Climate factors : surface litter uses the water of layers 1-4, as in ORCHIDEE
  theta_surface <- Reduce(`+`, lapply(1:4, function(l) water[[l]] / (1000 * thickness[l]) * step[l])) / bottom[4]
  p$f_surface <- f_temperature * f_moisture(theta_surface, opt$moisture)                     # [unit, month]
  p$f_soil <- do.call(rbind, lapply(1:n_layers, function(l)
    f_temperature * f_moisture(water[[l]] / (1000 * thickness[l]), opt$moisture)))           # [row, month]
  # Litter quality
  p$q_above <- litter_quality(wood_surface)
  p$q_below <- litter_quality(wood_soil)
  p$lignin_above <- lignin_share(C_in_surface, p$q_above, p$f_surface)                       # [unit, month]
  all_rows <- lapply(p$q_below, function(x) x[row_unit, ])
  p$lignin_below <- lignin_share(C_in_soil[row_unit, ], all_rows, p$f_soil)                  # [row, month]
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
  # Free share of the dissolved matter
  p$free_C  <- 1 / (1 + Kd_doc() * bulk_density[row_unit])
  p$free_Hg <- 1 / (1 + Kd_Hg * bulk_density[row_unit])
  p
}

# --- 3.5 Export rates of the free dissolved matter, per month, by row ------------------------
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

# --- 3.6 Exact solution of dS/dt = input - k S during one step ----------------------------------
decay <- function(stock, input, kdt) {
  kept <- exp(-kdt)
  mean_kept <- ifelse(kdt > 1e-12, (1 - kept) / pmax(kdt, 1e-12), 1)
  new  <- stock * kept + input * mean_kept
  list(new = new, lost = stock + input - new)
}

# --- 3.7 One time step, for C or for Hg --------------------------------------------------------------
# S    : stocks : above [unit, 2], below [row, 2], soil [row, 3], diss [row, 7] (free + adsorbed)
# input: litter above and below, dissolved input (half active, half slow)
# k    : loss rates x time step
# keep : shares that are not lost to the air
one_step <- function(S, input, k, keep, lignin_above, lignin_below, surface_share) {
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
  error <- max(abs(total(new) + Reduce(`+`, flux) - start) / pmax(start, 1e-6))
  if (error > max_imbalance) stop("Mass balance error : ", error)
  if (min(sapply(new, min)) < -1e-12) stop("Negative stock")
  list(S = new, flux = flux, error = error)
}

# --- 3.8 Run a series of months ---------------------------------------------------------------------------
empty_stocks <- function() list(above = matrix(0, n_units, 2), below = matrix(0, n_rows, 2),
                                soil = matrix(0, n_rows, 3), diss = matrix(0, n_rows, 7))
flux_names <- c("air_litter", "air_soil", "runoff", "drainage")

run_months <- function(p, C, Hg, months, with_inputs = TRUE, record = FALSE) {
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
  for (i in seq_along(months)) {
    m <- months[i]
    # Rates x time step
    Ls_above <- p$lignin_above[, m]
    Ls_below <- p$lignin_below[, m]
    f_soil <- p$f_soil[, m]
    f_doc  <- f_temperature[row_unit, m]                     # no moisture effect on dissolved matter; Fortran
    k <- list(above = dt * p$f_surface[, m] * cbind(exp(-lignin_effect * Ls_above) / tau_litter[[1]], 1 / tau_litter[[2]]),
              below = dt * f_soil * cbind(exp(-lignin_effect * Ls_below) / tau_litter[[1]], 1 / tau_litter[[2]]),
              soil  = dt * f_soil * p$k_soil)
    e <- export_rates(opt, m)
    k_doc <- dt * matrix(1 / tau_doc, n_rows, 7, byrow = TRUE) * f_doc
    k_C  <- c(k, list(diss = k_doc * p$free_C,  runoff = e$runoff * p$free_C / n_steps,  drainage = e$drainage_C * p$free_C / n_steps))
    k_Hg <- c(k, list(diss = k_doc * p$free_Hg, runoff = e$runoff * p$free_Hg / n_steps, drainage = e$drainage_Hg * p$free_Hg / n_steps))

    # Shares not lost to the air, structural then metabolic. Hg : a share fd of the respired share is emitted.
    keep_C <- list(above = cbind(frac_struct_above * (1 - Ls_above) + frac_lignin * Ls_above, frac_metab),
                   below = cbind(frac_struct_below * (1 - Ls_below) + frac_lignin * Ls_below, frac_metab), soil = CUE)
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
      c_step  <- one_step(C,  in_C,  k_C,  keep_C,  Ls_above, Ls_below, p$surface_share)
      hg_step <- one_step(Hg, in_Hg, k_Hg, keep_Hg, Ls_above, Ls_below, p$surface_share)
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

# --- 3.9 Spin-up -----------------------------------------------------------------------------------------------
# The model is linear : stocks after one cycle = A x (stocks before) + b. Litter receives nothing from the other
# pools, so it is solved first, pool by pool. Then A (10 x 10 in each row) is found with 10 short runs, and
# the equilibrium is solved directly : stocks = (I - A)^-1 b.
spinup <- function(p) {
  months <- which(month_year %in% spinup_years)
  zero <- empty_stocks()
  C <- Hg <- zero
  ones <- zero
  ones$above[] <- 1
  ones$below[] <- 1
  b <- run_months(p, zero, zero, months)
  a <- run_months(p, ones, ones, months, with_inputs = FALSE)
  for (x in c("above", "below")) {
    C[[x]]  <- b$C[[x]]  / (1 - a$C[[x]])
    Hg[[x]] <- b$Hg[[x]] / (1 - a$Hg[[x]])
  }
  b <- run_months(p, C, Hg, months)
  AC <- AH <- array(0, c(10, 10, n_rows))
  for (j in 1:10) {
    start <- zero
    if (j <= 3) start$soil[, j] <- 1 else start$diss[, j - 3] <- 1
    r <- run_months(p, start, start, months, with_inputs = FALSE)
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
  again <- run_months(p, C, Hg, months)                    # check : one more cycle must change nothing
  size  <- function(S) sum(sapply(S, sum))
  drift <- max(abs(again$C$soil - C$soil) / max(C$soil), abs(again$Hg$soil - Hg$soil) / max(Hg$soil),
               abs(size(again$C) / size(C) - 1), abs(size(again$Hg) / size(Hg) - 1))
  if (drift > 1e-8) stop("Spin-up is not at equilibrium : ", drift)
  list(C = C, Hg = Hg, drift = drift)
}

# --- 3.10 Full simulation : spin-up, then 1901-2022 ---------------------------------------------------------------
simulate <- function(...) {
  p <- prepare(modifyList(default_options, list(...)))
  start <- spinup(p)
  r <- run_months(p, start$C, start$Hg, 1:n_months, record = TRUE)
  list(p = p, start = start, end = r, out = r$out, worst = r$worst)
}

# --- 3.11 Tables : means of the grid cells -------------------------------------------------------------------------------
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
annual_table <- function(sim) {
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

# --- 3.12 Tests ------------------------------------------------------------------------------------------------------------
say <- function(name, value, limit) {
  ok <- is.finite(value) && value <= limit
  cat(sprintf("  %-70s %.2e  %s\n", name, value, if (ok) "OK" else "FAILED"))
  ok
}
stock <- function(S) rowSums(S$above) + rowSums(by_layer(rowSums(S$below) + rowSums(S$soil) + rowSums(S$diss)))
test_options <- function(name, ...) {
  sim <- simulate(...)
  cat(name, "\n")
  p <- sim$p
  in_C  <- rowSums(C_in_surface + C_in_soil + p$opt$dissolved_input * C_throughfall) / 12
  in_Hg <- rowSums(Hg_in_surface + Hg_in_soil + Hg_deposition) / 12
  budget <- function(x, input) max(abs(input - rowSums(sim$out[[x]]$flux) - (stock(sim$end[[x]]) - stock(sim$start[[x]]))) /
                                     pmax(input, 0.001))     # some PFTs have no litter
  ok <- c(say("Balance of C and Hg, worst step", sim$worst, max_imbalance),
          say("C balance 1901-2022, from stocks and fluxes", budget("C", in_C), 1e-9),
          say("Hg balance 1901-2022, from stocks and fluxes", budget("Hg", in_Hg), 1e-9),
          say("Spin-up : drift after one more cycle", sim$start$drift, 1e-8),
          say("Layer shares of root litter, surface litter, deposition sum to 1",
              max(abs(sapply(p[c("root_share", "surface_share", "deposition_share")], function(s) rowSums(by_layer(s))) - 1)), 1e-12))
  if (name == "Default options") {
    closed <- modifyList(p, list(opt = modifyList(p$opt, list(fd_min = 0, fd_org = 0))))
    old <- list(runoff, drainage)
    runoff[] <<- 0; drainage[] <<- 0
    r <- run_months(closed, sim$start$C, sim$start$Hg, 1:240, with_inputs = FALSE)
    runoff <<- old[[1]]; drainage <<- old[[2]]
    ok <- c(ok, say("Hg constant without input, emission and export", max(abs(stock(r$Hg) / stock(sim$start$Hg) - 1)), 1e-9))
  }
  all(ok)
}


# =============================================================================
# 4. SIMULATION
# =============================================================================
mode <- commandArgs(trailingOnly = TRUE)
mode <- if (length(mode) == 0) "run" else mode[1]          # "run", "test" or "none" (functions only)

if (mode == "test") {
  cases <- list(list("Default options"), list("Runoff without the second water factor", runoff_law = "simple"),
                list("Hg drainage as DOC", drainage_law_Hg = "as_C"), list("Hg deposition in 5 layers", deposition_layers = 5),
                list("Relative moisture", moisture = "relative"), list("No DOC in rain and throughfall", dissolved_input = FALSE))
  printed <- parallel::mclapply(cases, function(case) {
    text <- capture.output(ok <- do.call(test_options, case))
    list(text = text, ok = ok)
  }, mc.cores = 4, mc.preschedule = FALSE)
  for (x in printed) if (is.list(x)) cat(x$text, sep = "\n") else print(x)
  passed <- all(sapply(printed, function(x) is.list(x) && x$ok))
  cat(if (passed) "ALL TESTS PASSED\n" else "SOME TESTS FAILED\n")
  if (!passed) quit(status = 1)
}

if (mode == "run") {
  runs <- list("Version 2, default" = list(), "Runoff without the second water factor" = list(runoff_law = "simple"),
               "Hg deposition in 5 layers" = list(deposition_layers = 5), "Relative moisture" = list(moisture = "relative"))
  results <- parallel::mclapply(names(runs), function(name) {
    sim <- do.call(simulate, runs[[name]])
    list(profile = cbind(run = name, profile_table(sim)), annual = cbind(run = name, annual_table(sim)), worst = sim$worst)
  }, mc.cores = 4)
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

  # Stocks of 0-18.6 cm by cell : version 2 (and version 1) against ORCHIDEE-Hg
  profiles$cell <- paste(profiles$lat, profiles$lon)
  soil_0_18 <- function(x) {
    x <- x[x$layer <= 7, ]
    aggregate(data.frame(C_soil = x$C_active + x$C_slow + x$C_passive, Hg_soil = x$Hg_active + x$Hg_slow + x$Hg_passive),
              x[intersect(c("run", "cell", "period"), names(x))], sum)
  }
  stocks <- soil_0_18(profile)
  v1_file <- paste0(main_dir, "test_ecart_hg/surface_runoff_by_cell.csv")      # version 1, already computed
  if (file.exists(v1_file)) {
    v1 <- read.csv(v1_file, strip.white = TRUE)
    names_v1 <- c("total outflow, phi fitted" = "Version 1, leaching 3 (phi = 0.081)",
                  "surface runoff, beta profile" = "Version 1, leaching 4 (beta by cell)")
    v1 <- v1[v1$run %in% names(names_v1), c("run", "cell", "period", "C_soil", "Hg_soil")]
    v1$run <- names_v1[v1$run]
    stocks <- rbind(stocks, v1)
  }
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


  # =============================================================================
  # 5. FIGURES
  # =============================================================================
  open_png <- function(name, width, height) png(paste0(out_dir, name), width = width, height = height, units = "in", res = 200)
  blue <- "#0072B2"; orange <- "#D55E00"

  # --- 5.1 Soil Hg and C by grid cell, version 2 and version 1 against ORCHIDEE-Hg ---------------------
  open_png("fig1_stocks_by_cell.png", 7.6, 4.3)
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1), oma = c(1.6, 0, 0, 0))
  s <- stocks[stocks$period == "2010-2019", ]
  v2 <- s[s$run == "Version 2, default", ]
  old <- s[s$run == "Version 1, leaching 4 (beta by cell)", ]
  for (x in c("Hg", "C")) {
    a <- paste0(x, "_soil"); b <- paste0(a, "_orchidee")
    unit <- if (x == "Hg") "(mg m-2)" else "(kg m-2)"
    limits <- range(v2[c(a, b)], old[c(a, b)]) / 1000
    plot(limits, limits, type = "n", log = "xy", xlab = paste("ORCHIDEE-Hg", unit), ylab = paste("CENTURY-Hg", unit))
    abline(0, 1); abline(log10(2), 1, lty = 3); abline(-log10(2), 1, lty = 3)
    points(old[[b]] / 1000, old[[a]] / 1000, col = orange)
    points(v2[[b]] / 1000, v2[[a]] / 1000, pch = 16, col = blue)
    title(if (x == "Hg") "Soil Hg, 0-18.6 cm" else "Soil C, 0-18.6 cm", adj = 0)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c("Version 2", "Version 1, leaching 4", "1:1", "factor 2"), pch = c(16, 1, NA, NA), lty = c(NA, NA, 1, 3),
         col = c(blue, orange, "black", "black"), bty = "n", ncol = 4, cex = 0.8, text.width = c(0.12, 0.22, 0.07, 0.1))
  dev.off()

  # --- 5.2 Mean stock of each layer ------------------------------------------------------------------------
  layer_mean <- function(x) {
    x <- x[x$period == "2010-2019", ]
    cbind("Soil Hg (mg m-2)" = tapply(x$Hg_active + x$Hg_slow + x$Hg_passive, x$layer, mean) / 1000,
          "DOHg (ug m-2)" = tapply(x$DOHg, x$layer, mean),
          "Soil C (kg m-2)" = tapply(x$C_active + x$C_slow + x$C_passive, x$layer, mean) / 1000,
          "DOC, free and adsorbed (gC m-2)" = tapply(x$DOC_free + x$DOC_adsorbed, x$layer, mean))
  }
  model  <- layer_mean(profile[profile$run == "Version 2, default", ])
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
  legend("bottom", c("ORCHIDEE-Hg", "CENTURY-Hg version 2"), pch = c(1, 16), lty = 1, col = c("black", blue), bty = "n", horiz = TRUE, cex = 0.85)
  dev.off()

  # --- 5.3 Soil Hg and C since 1901, mean of the cells --------------------------------------------------------
  open_png("fig3_time.png", 7.6, 3.6)
  par(mfrow = c(1, 2), mar = c(4, 4.2, 2, 1))
  now <- annual[annual$run == "Version 2, default", ]
  for (x in c("Hg", "C")) {
    columns <- grep(paste0("^", x, "_(actif|lent|passif)"), names(reference))
    orc <- tapply(rowSums(reference[columns]), reference$annee, mean) / 1000
    cen <- tapply(now[[paste0(x, "_soil_0_18cm")]], now$year, mean) / 1000
    plot(years, orc, type = "l", lwd = 2, ylim = c(0, max(orc, cen) * 1.1), xlab = "Year", ylab = if (x == "Hg") "Soil Hg (mg m-2)" else "Soil C (kg m-2)")
    lines(years, cen, lwd = 2, col = blue, lty = 2)
    title(paste0("Soil ", x, ", 0-18.6 cm"), adj = 0)
    legend("bottomright", c("ORCHIDEE-Hg", "CENTURY-Hg version 2"), lwd = 2, lty = 1:2, col = c("black", blue), bty = "n", cex = 0.8)
  }
  dev.off()
  cat("Results written in", out_dir, "\n")
}
