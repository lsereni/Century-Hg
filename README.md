# Century-Hg

Soil carbon (C) and mercury (Hg) model based on CENTURY. Carbon follows the CENTURY pools, mercury follows carbon,
with the emission and deposition rules of ORCHIDEE-Hg. The model is forced by litter, climate, soil and Hg deposition
taken from the published ORCHIDEE-Hg simulation (eastern USA, 1901-2022).

The goal is to compare soil Hg (1) between CENTURY-Hg forced by ORCHIDEE-Hg litter and ORCHIDEE-Hg, and
(2) between CENTURY-Hg forced by observed litterfall and observed soil Hg.

**Status: work in progress, provisional results. Do not cite.**

## Two versions

| | File | Content |
|---|---|---|
| Version 1 | `century_hg.R` | one 0-20 cm layer, CENTURY pools, settings "ORCHIDEE" and "CENTURY", several leaching options |
| Version 2 | `v2/century_hg_v2.R` | 11 layers (0-2 m), dissolved organic C and dissolved Hg pools as in ORCHIDEE-Hg, "ORCHIDEE" setting only |

## How to run

R only, no package.

1. Set the path of your copy of this repository (keep the final `/`). It is written near the top of the scripts as
   `"/mnt/project-files/century_hg/"`. To find every place: `grep -rn "/mnt/project-files" --include=*.R .`
   `analyse_century_hg.R` and `century_hg.R` must both be changed.
2. Run:

```
Rscript century_hg.R                  # version 1: simulations and figures (about 1 min on 4 cores)
Rscript century_hg.R test             # conservation and consistency tests (about 3 min)
Rscript v2/century_hg_v2.R            # version 2 (about 1 min)
Rscript v2/century_hg_v2.R test       # tests of version 2 (about 2 min)
Rscript analyse_century_hg.R main     # the two comparisons
Rscript analyse_century_hg.R          # comparisons and sensitivity tests (about 7 min)
```

Run `century_hg.R` before `analyse_century_hg.R`. Do not edit a script while `Rscript` is running it.

`water/century_water.R` is the monthly water budget of CENTURY 4.5. It is an option of both versions
(`Rscript century_hg.R run century`), off by default and outside the current research objectives.
Both versions need the `water/` folder only when this option is used.

## Folders

| Folder | Content |
|---|---|
| `donnees_orchidee/` | forcing and reference for version 1 (MLN site grid cells) |
| `donnees_orchidee_grille/` | forcing and reference for 53 grid cells (version 2, tests) |
| `v2/`, `water/` | version 2 and the water budget, with their data and tests |
| `test_deux_versions/`, `test_ecart_hg/` | side tests (version 1 against 2, Hg gap with ORCHIDEE-Hg) |
| `observations/` | observed litterfall and soil Hg (public-domain subset) |
| `results*/`, `v2/results*/`, `water/results/` | figures and tables; the large CSV files are rebuilt by the scripts |

Data files are documented in the `LISEZMOI.md` files (in French).

The Python scripts that rebuild the data (`extract*`, `extraction*`) need numpy, pandas and netCDF4 and the source files
named in their header, which are not in this repository. Some have local paths (`/tmp/...`) to edit.

`water/tests/check_against_fortran.R` also needs the CENTURY 4.5 Fortran source, not included.

## Data sources

- ORCHIDEE-Hg outputs and Hg deposition inputs: Sereni and Angot, Zenodo 10.5281/zenodo.22811729 and 10.5281/zenodo.22810103 (CC BY 4.0).
- Monthly air temperature and temperature range: NOAA nClimGrid. **Provisional**, to be replaced by CRU-JRA.
- Litterfall Hg: USGS data releases 10.5066/F7KH0KHT, 10.5066/F7F18XQM, 10.5066/P908GL5G, and the National Atmospheric
  Deposition Program (NADP) Mercury Litterfall Network (2019-2025). NADP asks that any published use acknowledges it.
- Soil Hg: USGS Data Series 801 (Smith et al., 2013).
- A few site coordinates in `observations/sites_mln.csv` come from the preliminary MFallDa compilation.

## Not in this repository

- Article PDFs and supplements, and the values extracted from papers, reports, theses or manuscripts
  (including the Huntington Forest soil profile, NYSERDA report 20-05, and `table4e_profile_near_NY20.csv`).
- Whiteface soil data (UVM FEMC), the MFallDa database, the list of soil Hg sources, the Olson et al. (2022) maps.
- The raw downloaded files and the two scripts that build `observations_hg.csv`, which contain or need the items above.

As a consequence, section 5.4 of `analyse_century_hg.R` (comparison with the only measured soil Hg stock) is skipped
in this copy.

## Limits

- Nothing has been validated independently. Leaching option 3 of version 1 is calibrated on ORCHIDEE-Hg.
- Comparison with observations: few usable soil data, no measured bulk density at the MLN sites.
- Temperature is air temperature and provisional.
- In the published ORCHIDEE-Hg runs used as reference, vertical transport of dissolved organic C was inactive.
- Version 2 reproduces ORCHIDEE-Hg soil Hg without calibration; this checks the port, not the realism of either model.

No licence has been chosen yet.
