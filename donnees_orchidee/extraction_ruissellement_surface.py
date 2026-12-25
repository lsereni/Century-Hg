#!/usr/bin/env python3
"""Surface runoff and dissolved Hg by layer of ORCHIDEE-Hg, for the cells of sol_par_maille.csv.

Usage : python3 extraction_ruissellement_surface.py <US_east folder> <folder with sol_par_maille.csv>
Input  : USAE2d_stomate_1900_2022.nc (US_east.zip, zenodo.org/records/22811729)
Output : ruissellement_surface_et_dohg_annuel.csv, same columns as in donnees_orchidee_grille/
  ruissellement_surface_foret_mm_an : runoff_forest, surface runoff of the FOREST soil only (kg/m2/day x 365)
  DOHg_coucheXX_ug_m2               : DOHg_32L_pftmean, dissolved Hg of layers 1-11, cell mean (ng -> ug)
"""
import sys
import netCDF4 as nc, numpy as np, pandas as pd

YEARS = np.arange(1901, 2023)
S = nc.Dataset(sys.argv[1] + '/USAE2d_stomate_1900_2022.nc')
lat, lon = np.array(S['lat'][:]), np.array(S['lon'][:])
runoff = np.ma.filled(S['runoff_forest'][:].astype(float), np.nan) * 365
DOHg = np.nan_to_num(np.ma.filled(S['DOHg_32L_pftmean'][:, :11].astype(float), np.nan)) / 1000
out = []
for _, c in pd.read_csv(sys.argv[2] + '/sol_par_maille.csv').iterrows():
    j, i = int(np.where(lat == c.maille_lat)[0][0]), int(np.where(lon == c.maille_lon)[0][0])
    out.append(pd.DataFrame(dict(maille_lat=lat[j], maille_lon=lon[i], annee=YEARS, ruissellement_surface_foret_mm_an=runoff[:, j, i],
                                 **{'DOHg_couche%02d_ug_m2' % (l + 1): DOHg[:, l, j, i] for l in range(11)})))
out = pd.concat(out)
out.to_csv(sys.argv[2] + '/ruissellement_surface_et_dohg_annuel.csv', index=False, float_format='%.6g')
print(out.shape, 'NaN', int(out.isna().sum().sum()))
