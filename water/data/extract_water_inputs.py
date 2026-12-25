#!/usr/bin/env python3
"""Two inputs of the CENTURY water budget that the project did not have for the 53 US cells.

Usage : python3 extract_water_inputs.py <US_east folder> <folder with nclimgrid_tmax.nc, nclimgrid_tmin.nc> <century_hg folder>
Inputs : zenodo.org/records/22811729 (US_east.zip) and noaa-nclimgrid-monthly-pds.s3.amazonaws.com
Output : water/data/temperature_range_by_cell.csv   monthly Tmax - Tmin (degC), PROVISIONAL (nClimGrid)
         water/data/leaf_by_cell.csv                leaf and surface litter carbon (gC m-2 of cell) from ORCHIDEE-Hg, for the comparison only
"""
import sys
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
import netCDF4 as nc, numpy as np, pandas as pd
SRC, NCG, MAIN = [a + '/' for a in sys.argv[1:4]]
cells = pd.read_csv(MAIN + 'donnees_orchidee_grille/sol_par_maille.csv')[['maille_lat', 'maille_lon']].values
YEARS = np.arange(1901, 2023)
# Leaves are also extracted for the cell of version 1 that is not in the 53 cells (43 N, 81 W, sites PA03 and PA30)
site_cells = pd.read_csv(MAIN + 'donnees_orchidee/sol_par_maille.csv')[['maille_lat', 'maille_lon']].values
leaf_cells = np.array(list(map(tuple, cells)) + [tuple(x) for x in site_cells if tuple(x) not in set(map(tuple, cells))])

def cell_means(job):
    """Mean of 2-degree boxes, weighted by cos(lat); same boxes as extract_all_cells.py."""
    name, part = job
    f = nc.Dataset(NCG + 'nclimgrid_' + name + '.nc')
    la, lo = np.array(f['lat'][:]), np.array(f['lon'][:])
    t = nc.num2date(f['time'][:], f['time'].units)
    keep = [n for n, a in enumerate(t) if 1901 <= a.year <= 2022]
    keep = np.array_split(keep, 2)[part]
    out = np.zeros((len(keep), len(cells)))
    for n, k in enumerate(keep):
        x = f[name][k]
        for c, (a, b) in enumerate(cells):
            J, I = np.where((la >= a - 1) & (la < a + 1))[0], np.where((lo >= b - 1) & (lo < b + 1))[0]
            y = x[J.min():J.max() + 1, I.min():I.max() + 1]
            out[n, c] = np.ma.average(y, weights=np.cos(np.deg2rad(la[J]))[:, None] * np.ones(y.shape))
    return out

if __name__ == '__main__':
    with ProcessPoolExecutor(4) as pool:
        r = list(pool.map(cell_means, [('tmax', 0), ('tmax', 1), ('tmin', 0), ('tmin', 1)]))
    span = np.vstack(r[:2]) - np.vstack(r[2:])
    H, S = nc.Dataset(SRC + 'USAE2d_sechiba_1900_2022.nc'), nc.Dataset(SRC + 'USAE2d_stomate_1900_2022.nc')
    lat, lon = np.array(H['lat'][:]), np.array(H['lon'][:])
    yr, mo = np.repeat(YEARS, 12), np.tile(np.arange(1, 13), len(YEARS))
    A, B = [], []
    for c, (a, b) in enumerate(leaf_cells):
        j, i = int(np.abs(lat - a).argmin()), int(np.abs(lon - b).argmin())
        ident = dict(maille_lat=int(a), maille_lon=int(b), annee=yr, mois=mo)
        if c < len(cells):
            A.append(pd.DataFrame(dict(ident, amplitude_thermique_degC=span[:, c].round(2))))
        lai = np.ma.filled(H['LAImean'][:, j, i].astype(float), 0)
        cell = lambda n: np.nansum(np.ma.filled(S[n][:, :, j, i].astype(float), 0) * np.ma.filled(S['VEGET_MAX'][:, :, j, i].astype(float), 0), 1)
        leaf = cell('LEAF_M')                                                        # gC m-2 of cell, annual mean
        litter = np.repeat(cell('LITTER_STR_AB') + cell('LITTER_MET_AB'), 12)        # surface litter, gC m-2 of cell
        mean = lai.reshape(-1, 12).mean(1)
        monthly = np.repeat(np.where(mean > 0, leaf / np.maximum(mean, 1e-9), 0), 12) * lai   # seasonal cycle of the LAI
        B.append(pd.DataFrame(dict(ident, LAI=lai.round(3), leaf_C_gC_m2=monthly.round(2), surface_litter_C_gC_m2=litter.round(1))))
    pd.concat(A).to_csv(MAIN + 'water/data/temperature_range_by_cell.csv', index=False)
    pd.concat(B).to_csv(MAIN + 'water/data/leaf_by_cell.csv', index=False)
    print('range', span.min(), span.max(), pd.concat(B).describe().T)
