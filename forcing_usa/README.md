# Forcing for eastern US grid cells

These inputs cover 53 two-degree cells extracted from ORCHIDEE-Hg US_east (DOI 10.5281/zenodo.22811729).
The remaining 23 cells have less than 25% nClimGrid coverage and lack monthly temperature. The 14 cells
shared with `forcing_sites/` use the same extraction formulas.

| File | Contents |
| --- | --- |
| `annual_inputs_by_pft.csv` | Annual litter C and Hg, soil deposition and PFT fractions |
| `annual_litter_wood_fraction.csv` | Annual wood fractions of surface and soil litter C |
| `monthly_climate_by_cell.csv` | Monthly rain, snow, runoff plus drainage, radiation and water in 11 soil layers |
| `monthly_air_temperature_provisional.csv` | Monthly NOAA nClimGrid air temperature adjusted to ORCHIDEE-Hg annual means; provisional |
| `soil_by_cell.csv` | Soil texture, density and pH |
| `doc_throughfall_by_pft.csv` | Dissolved organic C in rainfall and throughfall, used by the 11-layer model |
| `annual_surface_runoff_by_cell.csv` | Annual forest surface runoff |
| `initial_dissolved_hg_by_layer.csv` | Dissolved Hg for layers 1-7, 1901-1920, used for leaching option 4 |
| `initial_soil_carbon_by_cell.csv` | 1901 soil carbon stocks in 0-18.6 cm, used by CENTURY water |

Monthly temperature range is in `water/data/temperature_range_by_cell.csv`. The complete ORCHIDEE-Hg
reference series and comparison-only columns are in `Century-Hg-analysis`.
