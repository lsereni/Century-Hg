# Century-Hg

Soil carbon (C) and mercury (Hg) model based on CENTURY. Carbon follows the CENTURY pools, mercury follows carbon,
with the emission and deposition rules of ORCHIDEE-Hg. The model is forced by litter, climate, soil and Hg deposition
taken from the published ORCHIDEE-Hg simulation (eastern USA, 1901-2022).

This repository holds the model and its forcing data only. Comparisons, observations and analysis scripts are in
the private [Century-Hg-analysis](https://github.com/lsereni/Century-Hg-analysis) repository.

**Status: work in progress, provisional results. Do not cite.**

## How to run

R only, no package. One program: `century_hg.R`.

Run from the root of this repository, or set `CENTURY_HG_DIR` to its absolute path. In RStudio, set the four choices
of section 1.1, then click "Source". Or in a terminal:

```
Rscript century_hg.R                             # 1 layer: simulations and tables
Rscript century_hg.R run structure=11_layers     # 11 layers: simulations and tables
Rscript century_hg.R test                        # conservation and consistency tests, 1 layer
Rscript century_hg.R test structure=11_layers    # the same, 11 layers
```

Each command takes 1 to 5 minutes on 4 cores. Simulation results are written in `results/`. Comparison tables and
figures are produced separately by the analysis repository.

## The four choices

| Choice | Values |
|---|---|
| `mode` | `run`, `test`, or `none` (loads data and functions only) |
| `soil_structure` | `1_layer`: one 0-20 cm layer, no dissolved stock. `11_layers`: 0-2 m, with stocks of dissolved organic C and dissolved Hg as in ORCHIDEE-Hg |
| `water_source` | `orchidee`: water published by ORCHIDEE-Hg (default). `century`: CENTURY 4.5 water budget, outside the current research objectives |
| `cell_set` | `sites`: 15 grid cells of the litterfall sites. `usa`: 53 cells. Default: `sites` with 1 layer, `usa` with 11 layers |

## Options of one simulation

They are listed in section 2.1 of `century_hg.R`, with their meaning and source. Example, after loading with `mode = "none"`:
`sim <- simulate(structure = "1_layer", setting = "CENTURY", leaching = 3)`

| Option | 1 layer | 11 layers |
|---|---|---|
| `moisture`, `fd_min`, `fd_org`, `steps_per_month` | yes | yes |
| `setting = "ORCHIDEE"` | yes | yes |
| `setting = "CENTURY"`, and one group alone (`climate`, `rates`, `texture`, `quality`, `transfers`) | yes | no |
| `leaching` 1 to 4, `phi`, `beta`, `leach_deposition`, `priming` | yes | no |
| `runoff_law`, `drainage_law_Hg`, `deposition_layers`, `deposition_index`, `dissolved_input` | no | yes |
| `cell_set = "sites"` | yes | no (one cell lacks data) |

A combination that does not exist stops with a message.

The default options were checked against the published ORCHIDEE-Hg run (May 2026, v1005). For the run of September 2026
(v1809): `simulate(structure = "11_layers", deposition_layers = 5, deposition_index = TRUE, fd_min = 0.053)`. The value of
`fd_min` is deduced from the outputs of that run and must be confirmed with its `run.def`.

## Data

| Folder | Content |
|---|---|
| `forcing_sites/` | forcing for the 15 cells of the sites |
| `forcing_usa/` | forcing for the 53 cells |
| `water/` | CENTURY water budget and its data; the temperature range is also read with `cell_set = "usa"` |

The initial 1901 soil carbon stocks are used as input to the CENTURY water option. Dissolved Hg in 1901-1920
is used to calculate the cell-specific coefficient of leaching option 4. Full reference series and comparison-only
columns are in the analysis repository. Details are in each data folder's `README.md`.

Sources: ORCHIDEE-Hg outputs and Hg deposition inputs, Sereni and Angot, Zenodo 10.5281/zenodo.22811729 and
10.5281/zenodo.22810103 (CC BY 4.0). Air temperature and temperature range: NOAA nClimGrid, **provisional**, to be replaced by CRU-JRA.

## Limits

- Nothing has been validated independently. `phi` (leaching 3) is calibrated on ORCHIDEE-Hg.
- Leaching 4 is provisional.
- Soil temperature is air temperature, and provisional.
- In the published ORCHIDEE-Hg run used as reference, vertical transport of dissolved organic C was inactive.
- The 11 layers reproduce the soil Hg of ORCHIDEE-Hg without calibration; this checks the port, not the realism of either model.

The two former programs, `century_hg_v1.R` and `century_hg_v2.R`, are in the history of this repository
(folder `previous_versions/`, commit "Keep a trace of the two former CENTURY-Hg programs").

No licence has been chosen yet.
