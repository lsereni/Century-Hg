# =============================================================================
# CENTURY water budget : soil water, runoff and drainage without ORCHIDEE
# -----------------------------------------------------------------------------
# Monthly water submodel of the public CENTURY 4.5 source code (July 2007) :
# h2olos.f (budget), snowcent.f (snow), pevap.f and shwave.f (potential
# evapotranspiration), prelim.f (field capacity, wilting point).
# Repository : github.com/lapig-ufg/jackknife-scripts
#
#   rain + melted snow --> surface runoff --> interception, soil evaporation
#     --> transpiration --> layer 1 --> layer 2 ... --> layer 9 --> drainage
#   A layer keeps water up to its field capacity; the rest goes down.
#
# Inputs needed for a new site : monthly rain, mean temperature and Tmax - Tmin; latitude;
# sand, clay, bulk density, organic matter; leaf and surface litter biomass.
#
# century_hg.R uses this file when its option water_source is "century".
# Units : cm of water and months inside the function, mm in the outputs.
# Load this file from century_hg.R or source it to use the functions separately.
# The ORCHIDEE-Hg comparison is in the analysis repository.
#
# Sections : 1. paths and data   2. parameters   3. functions
# =============================================================================

mode <- c(commandArgs(trailingOnly = TRUE), "run")[1]

# =============================================================================
# 1. PATHS AND DATA
# =============================================================================

main_dir   <- paste0(normalizePath(Sys.getenv("CENTURY_HG_DIR", unset = getwd()), mustWork = TRUE), "/")
grid_dir   <- paste0(main_dir, "forcing_usa/") # 53 grid cells, eastern USA
water_dir  <- paste0(main_dir, "water/")

years <- 1901:2022
month_year   <- rep(years, each = 12)
month_number <- rep(1:12, length(years))

# Put the tables of the project in the form that century_water() needs. Water columns of ORCHIDEE-Hg are not used.
# leaf : table with leaf_C_gC_m2 and surface_litter_C_gC_m2. stocks : soil C of 0-18.6 cm, for the organic matter.
# HYPOTHESIS : leaves, litter and organic matter come from ORCHIDEE-Hg here. They must be measured for a new site.
make_site <- function(soil, climate, temp, range, leaf, stocks) {
  cells <- paste(soil$cell_lat, soil$cell_lon)
  to_matrix <- function(table, column) {                                                # [cell, month]
    key  <- paste(table$cell_lat, table$cell_lon, table$year, table$month)
    want <- paste(rep(cells, length(month_year)), rep(month_year, each = length(cells)), rep(month_number, each = length(cells)))
    matrix(table[[column]][match(want, key)], length(cells), length(month_year))
  }
  # Organic carbon of 0-18.6 cm (ORCHIDEE-Hg, 1901), % of the soil mass, times 1.724 = organic matter (prelim.f)
  first <- stocks[stocks$year == 1901, ]
  first <- first[match(cells, paste(first$cell_lat, first$cell_lon)), ]
  carbon <- rowSums(first[, grep("^C_", names(first))])                                 # gC m-2
  list(
    cells = cells, lat = soil$cell_lat, sand = soil$sand, clay = soil$clay,
    bulk_density = soil$bulk_density_kg_m3 / 1000, texture_class = soil$texture_class,
    organic_matter = 100 * 1.724 * carbon / (0.186 * soil$bulk_density_kg_m3 * 1000),        # %
    rain   = (to_matrix(climate, "rain_mm") + to_matrix(climate, "snow_mm")) / 10,    # cm per month, rain + snow
    temperature = to_matrix(temp, "T_corrected_degC"),
    t_range     = to_matrix(range, "temperature_range_degC"),
    leaf_biomass   = 2.5 * to_matrix(leaf, "leaf_C_gC_m2"),                             # g m-2; 2.5 g per gC, potprod.f
    litter_biomass = 2.0 * to_matrix(leaf, "surface_litter_C_gC_m2"))                   # g m-2; 2.0 g per gC, potprod.f (forest)
}
read_leaf <- function() read.csv(paste0(water_dir, "data/leaf_by_cell.csv"))            # ORCHIDEE-Hg leaves and litter

# =============================================================================
# 2. PARAMETERS (value, unit, source)
# =============================================================================
# Sources : "C4.5" = CENTURY 4.5 code and the fix.100, eq_site.100, tree.100 files in the same folder
#           "Fortran" = ORCHIDEE-Hg v1.0 code (10.5281/zenodo.22811756)

water_options <- list(
  soil = "gupta_larson",  # field capacity (-0.33 bar) and wilting point (-15 bar) :
                          #   "gupta_larson" = from texture (C4.5 prelim.f, swflag 1; Gupta & Larson 1979)
                          #   "orchidee"     = values of ORCHIDEE for its 3 texture classes
  root_layers = 5,        # layers that trees can dry, 5 = 0-90 cm; C4.5 tree.100, Coweeta deciduous forest (TLAYPG)
  runoff_threshold = 8,   # cm per month; C4.5 eq_site.100 PRECRO, h2olos.f (Probert et al. 1995)
  runoff_share = 0.15,    # -, share of the water above the threshold that runs off; C4.5 eq_site.100 FRACRO
  pet_factor = 0.8,       # -, correction of the potential evapotranspiration; C4.5 fix.100 FWLOSS(4)
  co2_effect = 1,         # -, effect of CO2 on transpiration; 1 = off, as in C4.5 when CO2SYS = 0
  melt_with_snow = "soil" # melted water that leaves the snow pack while some snow remains :
                          #   "soil" = enters the soil (our correction, conserves water)
                          #   "code" = is lost, as in h2olos.f (add stays 0 when snow > 0)
)
layer_cm    <- c(15, 15, 15, 15, 30, 30, 30, 30, 20)             # cm, total 2 m; C4.5 fix.100 ADEP
root_weight <- c(0.8, 0.6, 0.4, 0.3, 0.2, 0.2, 0.2, 0.2, 0)      # -, weight of transpiration; C4.5 fix.100 AWTL
interception_factor <- 0.8        # -; C4.5 fix.100 FWLOSS(1)
evaporation_factor  <- 0.8        # -; C4.5 fix.100 FWLOSS(2)
melt_temperature    <- 0          # degC; C4.5 fix.100 TMELT(1)
melt_slope          <- 0.002      # cm degC-1 per unit of radiation; C4.5 fix.100 TMELT(2)
# Fortran mcw_fao and mcf_fao (m3 m-3), texture class 1 coarse, 2 medium, 3 fine
orchidee_wilting <- c(0.0657, 0.0884, 0.1496)
orchidee_field   <- c(0.1218, 0.1654, 0.2697)
# Layers of ORCHIDEE (mm), to give the water to version 1 and version 2
orchidee_mm <- c(0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68, 375.4, 750.7, 500.5)


# =============================================================================
# 3. FUNCTIONS
# =============================================================================

# --- 3.1 Solar radiation outside the atmosphere, langley per day (shwave.f), [cell, month 1-12] ---
solar_radiation <- function(lat) {
  day  <- c(16, 46, 75, 106, 136, 167, 197, 228, 259, 289, 320, 350)
  phi  <- lat * pi / 180
  decl <- 0.401426 * sin(6.283185 * (day - 77) / 365)
  x    <- -outer(tan(phi), tan(decl))
  hour <- atan2(sqrt(pmax(1 - x^2, 0)), x)
  917 * (hour * outer(sin(phi), sin(decl)) + outer(cos(phi), cos(decl)) * sin(hour))
}

# --- 3.2 Field capacity and wilting point, m3 m-3, [cell, layer] (prelim.f) -------------------------
soil_limits <- function(site, opt) {
  n <- length(site$lat)
  if (opt$soil == "orchidee")
    return(list(field = matrix(orchidee_field[site$texture_class], n, 9), wilting = matrix(orchidee_wilting[site$texture_class], n, 9)))
  if (opt$soil != "gupta_larson") stop("Unknown soil option")
  silt <- 1 - site$sand - site$clay
  om   <- outer(site$organic_matter, 0.85^(0:8))                 # % , decreases with depth as in prelim.f
  list(field   = 0.3075 * site$sand + 0.5886 * silt + 0.8039 * site$clay + 2.208e-3 * om - 0.1434 * site$bulk_density,
       wilting = -0.0059 * site$sand + 0.1142 * silt + 0.5766 * site$clay + 2.228e-3 * om + 0.02671 * site$bulk_density)
}

# --- 3.3 Water budget, all cells together, month after month -------------------------------------------
# site : list with lat, sand, clay, bulk_density (g cm-3), organic_matter (%), and the matrices [cell, month]
#        rain (cm, rain + snow), temperature, t_range (degC), leaf_biomass, litter_biomass (g m-2)
# spinup_months : months repeated before the simulation, to forget the initial water
century_water <- function(site, ..., spinup_months = 1:240) {
  opt <- modifyList(water_options, list(...))
  n <- length(site$lat)
  n_months <- ncol(site$rain)
  series <- site[c("rain", "temperature", "t_range", "leaf_biomass", "litter_biomass")]
  if (any(sapply(series, anyNA)) || any(!sapply(series, function(x) identical(dim(x), c(n, n_months))))) stop("Check the site data")
  if (!opt$melt_with_snow %in% c("soil", "code")) stop("Unknown melt_with_snow option")
  sun <- solar_radiation(site$lat)
  s <- soil_limits(site, opt)
  depth   <- matrix(layer_cm, n, 9, byrow = TRUE)
  field   <- s$field * depth                                     # cm
  wilting <- s$wilting * depth
  if (any(field <= wilting)) stop("Field capacity must be above the wilting point")

  water <- field                                                 # cm, start at field capacity
  snow <- liquid <- rep(0, n)                                    # cm, snow pack and its liquid water
  names_out <- c("runoff", "drainage", "percolation_30cm", "evaporation", "transpiration", "snow", "pet")
  out <- lapply(setNames(names_out, names_out), function(x) matrix(0, n, n_months))
  out$water <- array(0, c(n, 9, n_months))
  worst <- 0
  lost_melt <- 0
  months <- c(spinup_months, 1:n_months)
  for (i in seq_along(months)) {
    m <- months[i]
    calendar <- (m - 1) %% 12 + 1
    T <- site$temperature[, m]
    before <- rowSums(water) + snow + liquid

    # Potential evapotranspiration, cm per month (pevap.f, Hargreaves)
    pet  <- pmax(0.0023 * (T + 17.8) * sqrt(site$t_range[, m]) * sun[, calendar] / 54 * 30 / 10, 0.5) * opt$pet_factor
    left <- pet                                                  # part of pet not used yet

    # Snow (snowcent.f)
    input <- site$rain[, m]
    cold  <- T <= 0
    snow  <- snow + ifelse(cold, input, 0)
    input <- ifelse(cold, 0, input)
    has_snow <- snow > 0
    liquid <- liquid + ifelse(has_snow, input, 0)                # rain on snow
    input  <- ifelse(has_snow, 0, input)
    pack   <- snow + liquid
    sublimation <- ifelse(has_snow, pmin(left * 0.87, pack), 0)
    keep   <- ifelse(pack > 0, 1 - sublimation / pmax(pack, 1e-30), 0)
    snow   <- snow * keep
    liquid <- liquid * keep
    left   <- pmax(left - sublimation / 0.87, 0)
    warm   <- snow > 0 & T >= melt_temperature
    melt   <- ifelse(warm, pmin(pmax(melt_slope * (T - melt_temperature) * sun[, calendar], 0), snow), 0)
    snow   <- snow - melt
    liquid <- liquid + melt
    drip   <- ifelse(warm, pmax(liquid - 0.5 * snow, 0), 0)      # the pack keeps at most 50 % of liquid water
    liquid <- liquid - drip
    input  <- input + drip
    evaporation <- sublimation

    # Surface runoff
    runoff <- pmax(0, opt$runoff_share * (input - opt$runoff_threshold))
    input  <- input - runoff

    # Interception and evaporation from the surface, only without snow
    free   <- snow == 0
    leaves <- pmin(site$leaf_biomass[, m], 800)
    litter <- pmin(site$litter_biomass[, m], 400)
    interception <- (0.0003 * litter + 0.0006 * leaves) * interception_factor
    bare   <- ifelse(free, 0.5 * exp(-0.002 * litter - 0.004 * leaves) * evaporation_factor, 0)
    evl    <- ifelse(free, pmin((bare + interception) * input, 0.4 * left), 0)
    evaporation <- evaporation + evl
    add    <- input - evl
    lost   <- rep(0, n)
    if (opt$melt_with_snow == "code") {
      lost <- ifelse(free, 0, add)
      add  <- ifelse(free, add, 0)
    }

    # Potential transpiration, none below 2 degC. The first part is taken from the water of the month.
    demand <- ifelse(T < 2, 0, left * 0.65 * (1 - exp(-0.020 * site$leaf_biomass[, m])) * opt$co2_effect)
    demand <- pmin(demand, ifelse(free, left - evl, 0.01))
    demand <- ifelse(demand <= 0, 0.01, demand)
    soil_evaporation <- pmax(left - demand - evl, 0)
    transpiration <- pmin(pmax(demand - 0.01, 0), add)           # pmax : no negative value (rounding case in h2olos.f)
    demand <- demand - transpiration
    add    <- add - transpiration

    # Water goes down : each layer keeps at most its field capacity
    for (l in 1:9) {
      water[, l] <- water[, l] + add
      add <- pmax(water[, l] - field[, l], 0)
      water[, l] <- water[, l] - add
      if (l == 2) percolation <- add                             # leaves 0-30 cm : the water that CENTURY uses for leaching
    }
    drainage <- add

    # Transpiration from the layers with roots
    available <- pmax(water - wilting, 0)
    demand <- pmin(demand, rowSums(available))
    weight <- available * rep(root_weight, each = n)
    total  <- rowSums(weight)
    for (l in seq_len(opt$root_layers)) {
      take <- ifelse(total > 0, pmin(demand * weight[, l] / pmax(total, 1e-30), available[, l]), 0)
      water[, l] <- water[, l] - take
      transpiration <- transpiration + take
    }

    # Evaporation from layer 1
    wetness <- (water[, 1] - wilting[, 1]) / (field[, 1] - wilting[, 1])
    take <- pmin(pmax((wetness - 0.25) / 0.75, 0.01) * soil_evaporation * bare * 0.10, pmax(water[, 1] - wilting[, 1], 0))
    water[, 1]  <- water[, 1] - take
    evaporation <- evaporation + take

    # Water balance
    error <- max(abs(before + site$rain[, m] - rowSums(water) - snow - liquid - runoff - drainage - evaporation - transpiration - lost))
    if (error > 1e-9) stop("Water balance error : ", error, " cm")
    worst <- max(worst, error)
    lost_melt <- lost_melt + (i > length(spinup_months)) * lost
    if (i > length(spinup_months)) {
      out$runoff[, m] <- runoff
      out$drainage[, m] <- drainage
      out$percolation_30cm[, m] <- percolation
      out$evaporation[, m] <- evaporation
      out$transpiration[, m] <- transpiration
      out$snow[, m] <- snow + liquid
      out$pet[, m] <- pet
      out$water[, , m] <- water
    }
  }
  out <- lapply(out, function(x) 10 * x)                         # cm -> mm
  out$field <- s$field
  out$wilting <- s$wilting
  out$worst <- worst
  out$lost_melt <- 10 * lost_melt
  out
}

# --- 3.4 Water in the layers of ORCHIDEE, mm : list of 11 matrices [cell, month] ---------------------------------
# HYPOTHESIS : the water content is the same everywhere inside one CENTURY layer (0-15 cm holds layers 1-6 and
# a part of layer 7). Test : compare with the profile of ORCHIDEE-Hg, or with measured surface moisture.
to_orchidee_layers <- function(w) {
  b  <- cumsum(orchidee_mm); a  <- c(0, b[-11])
  b9 <- cumsum(layer_cm * 10); a9 <- c(0, b9[-9])
  b[11] <- 2000                                                  # same total depth (2000.0 mm)
  lapply(1:11, function(l) {
    share <- pmax(pmin(b[l], b9) - pmax(a[l], a9), 0) / (layer_cm * 10)
    Reduce(`+`, lapply(1:9, function(k) w$water[, k, ] * share[k]))
  })
}

# --- 3.5 Water for the units of a CENTURY-Hg model : [unit, month] matrices in mm, limits in m3 m-3 ----------------
water_for_units <- function(site, unit_cells, ...) {
  w <- century_water(site, ...)
  rows <- match(unit_cells, site$cells)
  if (anyNA(rows)) stop("No water inputs for some cells")
  list(water = lapply(to_orchidee_layers(w), function(x) x[rows, , drop = FALSE]),
       runoff = w$runoff[rows, , drop = FALSE], drainage = w$drainage[rows, , drop = FALSE],
       wilting = w$wilting[rows, 1], field = w$field[rows, 1])
}
