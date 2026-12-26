# Forcing for MLN sites

The 17 MLN sites fall in 15 two-degree grid cells. `soil_by_cell.csv` gives the site-to-cell mapping.
Inputs are extracted from ORCHIDEE-Hg US_east outputs (DOI 10.5281/zenodo.22811729) and GEOS-Chem
deposition (DOI 10.5281/zenodo.22810103).

| File | Contents |
| --- | --- |
| `annual_inputs_by_pft.csv` | Annual litter C and Hg, soil deposition and PFT fractions, 1901-2022 |
| `annual_litter_wood_fraction.csv` | Annual wood fractions of surface and soil litter C |
| `monthly_climate_by_cell.csv` | Monthly rain, snow, runoff plus drainage, radiation and water in 11 soil layers |
| `monthly_air_temperature_provisional.csv` | Monthly NOAA nClimGrid air temperature adjusted to ORCHIDEE-Hg annual means; provisional |
| `monthly_temperature_range_provisional.csv` | Monthly NOAA nClimGrid Tmax minus Tmin; provisional |
| `soil_by_cell.csv` | Soil texture, density, pH and site mapping |
| `annual_surface_runoff_by_cell.csv` | Annual forest surface runoff |
| `initial_dissolved_hg_by_layer.csv` | Dissolved Hg for layers 1-7, 1901-1920, used for leaching option 4 |
| `initial_soil_carbon_by_cell.csv` | 1901 soil carbon stocks in 0-18.6 cm, used by CENTURY water |

PFT fluxes are per unit PFT area; soil deposition was divided by the PFT fraction. Air temperature is not
soil temperature and is provisional pending CRU-JRA. NOAA coverage of the PA03/PA30 cell is about 1% and
coverage of MI48 and SC05 is about 27%.

The complete ORCHIDEE-Hg reference series and comparison-only columns are in `Century-Hg-analysis`.
