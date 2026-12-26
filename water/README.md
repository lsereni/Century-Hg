# CENTURY water budget

`century_water.R` implements the optional CENTURY 4.5 monthly water budget used by both soil structures.
ORCHIDEE-Hg water remains the default.

```sh
Rscript century_hg.R run water=century
Rscript century_hg.R run structure=11_layers water=century
Rscript century_hg.R test water=century
```

With CENTURY water, one-layer leaching option 4 uses a vegetation-specific beta instead of a cell-specific beta.
Comparison with ORCHIDEE-Hg is performed in the analysis repository.

| File | Contents |
| --- | --- |
| `data/temperature_range_by_cell.csv` | Monthly NOAA nClimGrid Tmax minus Tmin; provisional, also used with `cells=usa` |
| `data/leaf_by_cell.csv` | ORCHIDEE-Hg leaf and surface litter C, used by the water budget |

For a new site, the water budget needs monthly rain, temperature and temperature range, latitude, sand, clay,
bulk density, organic matter, leaf biomass and litter biomass. Leaf biomass, litter and organic matter currently
come from ORCHIDEE-Hg.
