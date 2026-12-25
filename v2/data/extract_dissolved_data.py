#!/usr/bin/env python3
"""Extract what century_hg_v2.R needs and the first version did not use.

Usage : python3 extract_dissolved_data.py <US_east folder> <sol_par_maille.csv> <output folder>
Input : zenodo.org/records/22811729 (US_east.zip)
Output:
  doc_throughfall_by_pft.csv       DOC brought to the soil by rain and throughfall, gC per m2 of PFT per year
  reference_profiles_by_cell.csv   ORCHIDEE-Hg stocks by layer (11 layers, 0-2 m), mean of the cell, two periods
"""
import sys
import netCDF4 as nc, numpy as np, pandas as pd

src, soil_file, out = sys.argv[1] + '/', sys.argv[2], sys.argv[3] + '/'
S = nc.Dataset(src + 'USAE2d_stomate_1900_2022.nc')
lat, lon = np.array(S['lat'][:]), np.array(S['lon'][:])
get = lambda n: np.ma.filled(S[n][:].astype(float), np.nan)
cells = pd.read_csv(soil_file)[['maille_lat', 'maille_lon']].values
where = [(int(np.where(lat == a)[0][0]), int(np.where(lon == b)[0][0])) for a, b in cells]
years = np.arange(1901, 2023)

# These two fields are per day and per m2 of cell : x 365 / PFT fraction
veg = get('VEGET_MAX')
doc = (get('DOC_canopy2ground') + get('DOC_precip2ground')) * 365
rows = []
for (a, b), (j, i) in zip(cells, where):
    for p in range(1, 15):
        v = veg[:, p, j, i]
        if np.nanmax(v) > 0:
            with np.errstate(all='ignore'):
                x = np.where(v > 1e-6, doc[:, p, j, i] / v, np.nan)
            rows.append(pd.DataFrame(dict(lat=a, lon=b, pft=p + 1, year=years, DOC_throughfall_gC_m2_yr=x)))
pd.concat(rows).to_csv(out + 'doc_throughfall_by_pft.csv', index=False, float_format='%.6g')

# Layer thickness (m), needed for the adsorbed DOC, published in gC per m3 of soil
dz = np.array([0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68, 375.4, 750.7, 500.5]) / 1000
names = dict(C_active='CARBON_32L_PFTMEAN_A', C_slow='CARBON_32L_PFTMEAN_S', C_passive='CARBON_32L_PFTMEAN_P',
             Hg_active='Hg_32L_PFTMEAN_A', Hg_slow='Hg_32L_PFTMEAN_S', Hg_passive='Hg_32L_PFTMEAN_P',
             DOC_free='FREE_DOC_STOCK', DOC_adsorbed='ADSORBED_DOC', DOHg='DOHg_32L_pftmean')
data = {k: get(v)[:, :11] for k, v in names.items()}
for k in data:
    if 'Hg' in k:
        data[k] = data[k] / 1000                      # ng -> ug m-2
data['DOC_adsorbed'] = data['DOC_adsorbed'] * dz[None, :, None, None]
rows = []
for name, first, last in (('1901-1920', 1901, 1920), ('2010-2019', 2010, 2019)):
    t = (years >= first) & (years <= last)
    for (a, b), (j, i) in zip(cells, where):
        rows.append(pd.DataFrame(dict(lat=a, lon=b, period=name, layer=np.arange(1, 12),
                                      **{k: x[t][:, :, j, i].mean(0) for k, x in data.items()})))
pd.concat(rows).to_csv(out + 'reference_profiles_by_cell.csv', index=False, float_format='%.6g')
