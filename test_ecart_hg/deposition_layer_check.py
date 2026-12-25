#!/usr/bin/env python3
"""In which soil layer does the atmospheric Hg enter, in the published ORCHIDEE-Hg simulations ?

Usage : python3 deposition_layer_check.py <folder with US_east, EU_west and EU_east, unzipped> <output folder>
Input : US_east.zip, EU_west.zip, EU_east.zip (zenodo.org/records/22811729)

Hg budget of each layer, mean of 1901-1920. Dissolved and solid Hg do not move between layers in these runs, so
    deposition(l) = emission(l) + export(l) + change of stock(l) - litter input(l)
  litter input(l), change of stock(l) : published.
  emission(l) : published total (em_Hg_soil), shared like the Hg that decomposes, k x f(moisture) x Hg. HYPOTHESIS
  export(l)   : total of the cell = what closes the budget of the whole soil with the published deposition ;
                shared like the Fortran : dissolved Hg(l) x water(l), layers 1-5. HYPOTHESIS
So the TOTAL deposition is imposed. The result is only its distribution between layers.
The hypotheses are tested by changing the two sharing rules (see "variant").
"""
import sys
import netCDF4 as nc, numpy as np, pandas as pd

ROOT, OUT = sys.argv[1] + '/', sys.argv[2] + '/'
RUNS = {'US_east': 'USAE2d_stomate_1900_2022.nc|USAE2d_sechiba_1900_2022.nc',
        'EU_west': 'EUW2d_stomate_1900_2022.nc|EUW2_sechiba_1900_2022.nc',
        'EU_east': 'EUE_stomate_1900_2022.nc|EUE_sechiba_1900_2022.nc'}
F = 48 * 365 / 1000                                   # ng per 30 min -> ug per year
DZ = np.array([0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68, 375.37, 750.73, 500.49])   # mm, hydrology layers
Z = np.array([0.489, 1.955, 5.865, 13.685, 29.326])   # mm, "diaglev" depths used by the Fortran to share between layers 1-5
SHARE5 = np.diff(np.r_[0, Z]) / Z[-1]
K = dict(A=1 / 0.149, S=1 / 5.48, P=1 / 241.)         # yr-1, run.def

rows = []
for run, names in RUNS.items():
    S, H = [nc.Dataset(ROOT + run + '/' + n) for n in names.split('|')]
    g = lambda n: np.nan_to_num(np.ma.filled(S[n][0:20].astype(float), np.nan))
    v = g('VEGET_MAX')
    J, I = np.where(v[:, 1:].sum(1).mean(0) > 0.1)
    p = lambda n: g(n)[..., J, I]
    v = v[..., J, I]
    solid = {q: p('Hg_32L_PFTMEAN_' + q)[:, :11] / 1000 for q in 'ASP'}
    DOHg = p('DOHg_32L_pftmean')[:, :11] / 1000
    # The axes of soilHg_input are mislabelled in the file : the values are stored as (year, layer 32, PFT 15).
    # Checked below : with this order, its sum equals litter Hg input - litter Hg emission.
    x = p('soilHg_input')
    x = x.reshape(x.shape[0], 32, 15, x.shape[-1]).transpose(0, 2, 1, 3)       # year, pft, layer, cell
    litter = (x * v[:, :, None]).sum(1).mean(0)[:11] * 365 / 1000
    expected = ((p('Hglitter_inc_above') + p('Hglitter_inc_below') - p('em_Hg_litter')) * v).sum(1).mean(0) * F
    print(run, ': litter Hg, sum over layers / (input - emission), median', np.median(litter.sum(0) / expected).round(3))
    emission = (p('em_Hg_soil') * v).sum(1).mean(0) * F
    published = (p('Hg_precip2ground') + p('Hg_canopy2ground')).sum(1).mean(0) * F
    water = np.ma.filled(H['SoilMoist'][:240].astype(float), np.nan)[..., J, I].mean(0)
    theta = water / DZ[:, None]
    f = np.clip(-1.1 * theta ** 2 + 2.4 * theta - 0.29, 0.25, 1)
    total = sum(solid.values()) + DOHg
    change = (total[-1] - total[0]) / 19
    export_total = published + litter.sum(0) - emission - change.sum(0)
    decomposed = sum(K[q] * solid[q].mean(0) for q in 'ASP')
    for variant, fm, dz in (('reference', f, np.diff(np.r_[0, Z])), ('no moisture effect on emission', 1 + 0 * f, np.diff(np.r_[0, Z])),
                            ('water of the hydrology layers', f, DZ[:5])):
        w = decomposed * fm
        em = emission * w / w.sum(0)
        e = np.zeros_like(em); e[:5] = DOHg.mean(0)[:5] * theta[:5] * dz[:, None]
        dep = em + export_total * e / e.sum(0) + change - litter
        for c in range(len(J)):
            rows.append(dict(run=run, variant=variant, lat=float(S['lat'][J[c]]), lon=float(S['lon'][I[c]]), deposition=published[c], litter_in=litter[:, c].sum(),
                             litter_in_layer1=litter[0, c], emission=emission[c], export=export_total[c], change=change[:, c].sum(),
                             Hg_layer1_pct=100 * total.mean(0)[0, c] / total.mean(0)[:, c].sum(),
                             dep_layer1=dep[0, c], dep_layers2_5=dep[1:5, c].sum(), dep_layers6_11=dep[5:, c].sum()))
b = pd.DataFrame(rows)
b.to_csv(OUT + 'deposition_layer_budget.csv', index=False, float_format='%.5g')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print('Shares of layers 1-5 if the deposition were spread as written in the Fortran :', SHARE5.round(3))
a = b[b.variant == 'reference'].groupby('run')
print('Mean of the cells, ug/m2/yr'); print(a[list(b.columns[4:])].mean().round(2)); print(a.size().to_dict(), 'cells ; negative export :', a.export.apply(lambda s: int((s < 0).sum())).to_dict())
for n in ('dep_layer1', 'dep_layers2_5', 'dep_layers6_11'): b[n + '_share'] = b[n] / b.deposition
print('Share of the deposition by layer, median [10 %, 90 %] of the cells')
q = b.groupby(['variant', 'run'])[['dep_layer1_share', 'dep_layers2_5_share', 'dep_layers6_11_share']]
print(q.median().round(2)); print(q.quantile([.1, .9]).unstack().round(2))
