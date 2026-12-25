#!/usr/bin/env python3
"""Which soil layers receive the Hg deposition in the run USAE2d_noCT_noinit_v1809_fd3_rs2_sto1992_v0.nc ?

Usage : python3 deposition_layer_v1809.py <v1809 file> <folder of US_east, unzipped from zenodo.org/records/22811729> <output folder>
The v1809 file holds one year. Its forcing fields equal those of 1992 in the published run, on the same 76 cells.
Test 1, Hg budget of each layer in 1992 : rules of deposition_layer_check.py. The change of stock is unknown for v1809.
   Its effect is measured on the published run, with and without the change of stock.
Test 2, small steady-state model (equations of test_11_layers.R, 13 cells, inputs of 1901-1920, published run) with
   three ways to place the deposition : layer 1 / shared over 1-5 / as the published Fortran would run,
   where the share of layer 1 goes to layer 6 because the index l keeps the value 6 after the loop "DO l=2, sro_bottom".
Test 3, emission factor of the soil (fd_min) and coefficient of the export, relative to the published run (fd_min 0.04).
"""
import sys
import netCDF4 as nc, numpy as np, pandas as pd
np.set_printoptions(linewidth=200, suppress=True, precision=3)
OUT = sys.argv[3] + '/'
N, P, H = nc.Dataset(sys.argv[1]), nc.Dataset(sys.argv[2] + '/USAE2d_stomate_1900_2022.nc'), nc.Dataset(sys.argv[2] + '/USAE2d_sechiba_1900_2022.nc')
Y = 1992 - 1901
F = 48 * 365 / 1000
DZ = np.array([0.98, 2.93, 5.87, 11.73, 23.46, 46.92, 93.84, 187.68, 375.37, 750.73, 500.49])
Z = np.array([0.489, 1.955, 5.865, 13.685, 29.326]); SHARE5 = np.diff(np.r_[0, Z]) / Z[-1]
K = dict(A=1 / 0.149, S=1 / 5.48, P=1 / 241.)
v0 = np.nan_to_num(np.ma.filled(P['VEGET_MAX'][0:20].astype(float), np.nan)); J, I = np.where(v0[:, 1:].sum(1).mean(0) > 0.1)
def g(D, n, y): return np.nan_to_num(np.ma.filled(D[n][y].astype(float), np.nan))[..., J, I]
water = np.ma.filled(H['SoilMoist'][12 * Y:12 * Y + 12].astype(float), np.nan)[..., J, I].mean(0)
theta = water / DZ[:, None]; f = np.clip(-1.1 * theta ** 2 + 2.4 * theta - 0.29, 0.25, 1)
def soil(D, y): return {q: g(D, 'Hg_32L_PFTMEAN_' + q, y)[:11] / 1000 for q in 'ASP'}, g(D, 'DOHg_32L_pftmean', y)[:11] / 1000
def lit(D, y): v = g(D, 'VEGET_MAX', y); return sum((g(D, k, y) * v).sum(0) for k in ('Hglitter_above_str', 'Hglitter_above_met', 'Hglitter_below_str_sum', 'Hglitter_below_met_sum')) / 1000

def budget(D, y, change):
    s, d = soil(D, y); v = g(D, 'VEGET_MAX', y)
    x = g(D, 'soilHg_input', y).reshape(32, 15, -1).transpose(1, 0, 2)
    li = (x * v[:, None]).sum(0)[:11] * 365 / 1000
    em = (g(D, 'em_Hg_soil', y) * v).sum(0) * F
    dep = (g(D, 'Hg_precip2ground', y) + g(D, 'Hg_canopy2ground', y)).sum(0) * F
    w = sum(K[q] * s[q] for q in 'ASP') * f
    ex = dep + li.sum(0) - em - change.sum(0)
    e = np.zeros_like(li); e[:5] = d[:5] * theta[:5] * np.diff(np.r_[0, Z])[:, None]
    b = em * w / w.sum(0) + ex * e / e.sum(0) + change - li
    return dict(share=b / dep, li=li, em=em, dep=dep, ex=ex, w=w.sum(0), law=(e / (theta[:5] * np.diff(np.r_[0, Z])[:, None]).sum(0) ** 2).sum(0) * g(D, 'runoff_forest', y) * 365,
                law_no=(d[:5].sum(0) / (theta[:5] * np.diff(np.r_[0, Z])[:, None]).sum(0)) * g(D, 'runoff_forest', y) * 365, dohg=d, s=s)
tot = lambda D, y: sum(soil(D, y)[0].values()) + soil(D, y)[1]
ch = (tot(P, Y + 1) - tot(P, Y - 1)) / 2
new, pub, pub0 = budget(N, 0, 0 * ch), budget(P, Y, ch), budget(P, Y, 0 * ch)
print('cells', len(J)); print('Test 1 : share of the deposition by layer 1-11, median of the cells')
for t, b in (('v1809, stock change ignored', new), ('published 1992, stock change ignored', pub0), ('published 1992, with stock change', pub)):
    print('  %-40s' % t, np.median(b['share'], 1).round(3), '| layer 1 and 2-5 :', np.median(b['share'][0]).round(2), np.median(b['share'][1:5].sum(0)).round(2))
print('  stock change of the published run, mean ug/m2/yr by layer', ch.mean(1).round(2), 'total', ch.sum(0).mean().round(2))
v = g(P, 'VEGET_MAX', Y)
hl = ((g(P, 'Hglitter_inc_above', Y) + g(P, 'Hglitter_inc_below', Y) - g(P, 'em_Hg_litter', Y)) * v).sum(0) * F
print('soilHg_input : sum / (litter input - emission), 1992, published', (pub['li'].sum(0).mean() / hl.mean()).round(3), '; adding the growth of litter Hg', ((pub['li'].sum(0) + (lit(P, Y + 1) - lit(P, Y - 1)) / 2).mean() / hl.mean()).round(3))

print('Test 3 : emission per unit of decomposed Hg, v1809 / published', np.quantile((new['em'] / new['w']) / (pub['em'] / pub['w']), [.1, .5, .9]).round(3))
fixed = lambda b: (g(N if b is new else P, 'em_Hg_litter', 0 if b is new else Y) * v).sum(0)
print('  litter emission, v1809 / published', np.median(fixed(new) / fixed(pub)).round(3))
ok = (pub['law'] > 0.5)
for change_new, t in ((0, 'no stock change in v1809'), (ch.sum(0), 'same stock change as published')):
    print('  export of the budget / export of the Fortran law, v1809 over published, median, with water factor :',
          np.median((((new['ex'] - change_new) / new['law']) / (pub['ex'] / pub['law']))[ok]).round(2), '; without :', np.median((((new['ex'] - change_new) / new['law_no']) / (pub['ex'] / pub['law_no']))[ok]).round(2), '|', t)

# --- Test 2
x = pd.read_csv(OUT + 'orchidee_hg_layers_1901_1920.csv')
def solve(d, share, fd=0.04, factor=True):
    kept = 1 - fd * 0.45; ks, kp, kl, kt = 1 / 5.48, 1 / 241, 365 / 1.3, 365 / 60.4
    M, b = np.zeros((66, 66)), np.zeros(66); W5 = d.water_mm.values[:5].sum(); tp = 0.004 / (0.15 + 0.68 * d.clay.iloc[0])
    kd = np.array([kl, kt, kt]) * d.f_temperature.iloc[0]
    for l in range(11):
        i = 6 * l; r = d.iloc[l]
        e = r.runoff_implied_mm_yr / W5 * (r.water_mm / W5 if factor else 1) if l < 5 else 0
        k = np.array([d.k_active_yr.iloc[0], ks, kp]) * r.f_climate
        for p in range(3): M[i + p, i + p] = -k[p]; M[i + 3 + p, i + p] = k[p] * kept; M[i + 3 + p, i + 3 + p] = -(kd[p] + e)
        M[i + 1, i + 3] = kd[0] * kept * (1 - tp); M[i + 2, i + 3] = kd[0] * kept * tp
        M[i, i + 4] = kd[1] * kept * 0.93; M[i + 2, i + 4] = kd[1] * kept * 0.07; M[i, i + 5] = kd[2] * kept
        q = r.Hg_litter_in_ug_m2_yr * kd[0] / (kd[0] + e) * kept
        b[i] = q * 0.75; b[i + 1] = q * 0.25; b[i + 3] = b[i + 4] = share[l] * r.Hg_deposition_ug_m2_yr / 2
    return np.linalg.solve(M, -b).reshape(11, 6)
one = np.r_[1, np.zeros(10)]; five = np.r_[SHARE5, np.zeros(6)]; bug = np.r_[0, SHARE5[1:], SHARE5[0], np.zeros(5)]
cells = [d.sort_values('layer') for _, d in x.groupby(['lat', 'lon'])]
idx = [int(np.where((abs(np.array(P['lat'][J]) - d.lat.iloc[0]) < .1) & (abs(np.array(P['lon'][I]) - d.lon.iloc[0]) < .1))[0][0]) for d in cells]
rows = {}
for t, a in (('model, deposition in layer 1', dict(share=one)), ('model, shared over layers 1-5', dict(share=five)), ('model, as the published Fortran runs', dict(share=bug)),
             ('model, published Fortran, fd 0.059', dict(share=bug, fd=0.059)), ('model, published Fortran, no water factor', dict(share=bug, factor=False))):
    s = np.array([solve(d, **a) for d in cells]); rows[t] = (s[:, :, 3:].sum(2), s[:, :, :3].sum(2))
for t, b in (('output, published run 1992', pub), ('output, v1809', new)): rows[t] = (b['dohg'][:, idx].T, sum(b['s'].values())[:, idx].T)
print('Test 2 : 13 cells, mean share (%) of layers 1-7 in the Hg of 0-18.6 cm ; dissolved Hg, then solid Hg ; stock 0-18.6 cm mg/m2 ; dissolved Hg layer 6 / layer 7')
tab = []
for t, (d, s) in rows.items():
    a, c = [(100 * z[:, :7] / z[:, :7].sum(1, keepdims=True)).mean(0) for z in (d, s)]
    print('  %-42s' % t, a.round(1), c.round(1), (s[:, :7].sum(1).mean() / 1000).round(2), np.median(d[:, 5] / d[:, 6]).round(2)); tab.append([t] + list(a) + list(c) + [s[:, :7].sum(1).mean() / 1000, np.median(d[:, 5] / d[:, 6])])
pd.DataFrame(tab, columns=['case'] + ['dissolved_L%d_pct' % i for i in range(1, 8)] + ['solid_L%d_pct' % i for i in range(1, 8)] + ['stock_0_18.6cm_mg_m2', 'dissolved_L6_over_L7']).to_csv(OUT + 'deposition_layer_v1809.csv', index=False, float_format='%.4g')
print('All 76 cells, dissolved Hg layer 6 / layer 7, median : v1809', np.median(new['dohg'][5] / new['dohg'][6]).round(2), 'published', np.median(pub['dohg'][5] / pub['dohg'][6]).round(2))
for t, b in (('v1809', new), ('published', pub)):
    z = sum(b['s'].values())[:7].sum(0) / 1000; print('Soil Hg 0-18.6 cm', t, 'mean', z.mean().round(2), 'median', np.median(z).round(2), {q: (b['s'][q][:7].sum(0).mean() / 1000).round(2) for q in 'ASP'})
