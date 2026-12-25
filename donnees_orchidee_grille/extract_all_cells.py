#!/usr/bin/env python3
"""Extract the forcing and reference stocks of ALL land cells of the published US_east simulation.

Same formulas and units as donnees_orchidee/extraction_orchidee_hg.py, which kept 15 cells.
Usage : python3 extract_all_cells.py <US_east folder> <nclimgrid_tavg.nc> <output folder>
Inputs : zenodo.org/records/22811729 (US_east.zip) and
         noaa-nclimgrid-monthly-pds.s3.amazonaws.com/nclimgrid_tavg.nc
Monthly temperature is PROVISIONAL (nClimGrid cycle, ORCHIDEE-Hg annual mean) and covers the USA only,
so cells with less than MIN_COVER of their area in nClimGrid are left out.
"""
import sys
import netCDF4 as nc, numpy as np, pandas as pd

SRC, TAVG, OUT = sys.argv[1] + '/', sys.argv[2], sys.argv[3] + '/'
MIN_COVER = 0.25                       # share of the cell covered by nClimGrid; choice
F = 48 * 365                           # per 30-min step -> per year
YEARS = np.arange(1901, 2023)
S = nc.Dataset(SRC + 'USAE2d_stomate_1900_2022.nc')
H = nc.Dataset(SRC + 'USAE2d_sechiba_1900_2022.nc')
R = nc.Dataset(SRC + 'out1449/sechiba_restart.nc')
lat, lon = np.array(S['lat'][:]), np.array(S['lon'][:])
get = lambda name: np.ma.filled(S[name][:].astype(float), np.nan)

# --- 1. Monthly temperature, one month at a time -----------------------------------------------
f = nc.Dataset(TAVG)
la, lo = np.array(f['lat'][:]), np.array(f['lon'][:])
t = nc.num2date(f['time'][:], f['time'].units)
keep = [n for n, a in enumerate(t) if 1901 <= a.year <= 2022]
veg = get('VEGET_MAX')
land = [(j, i) for j in range(len(lat)) for i in range(len(lon)) if np.nansum(veg[115, 1:, j, i]) > 0.01]
box = {}
first = f['tavg'][keep[0]]
for j, i in land:
    J = np.where((la >= lat[j] - 1) & (la < lat[j] + 1))[0]
    I = np.where((lo >= lon[i] - 1) & (lo < lon[i] + 1))[0]
    if len(J) and len(I):
        b = first[J.min():J.max() + 1, I.min():I.max() + 1]
        cover = 1 - np.ma.getmaskarray(b).mean()
        if cover >= MIN_COVER:
            box[(j, i)] = (J.min(), J.max() + 1, I.min(), I.max() + 1, cover)
cells = sorted(box)
print(len(land), 'land cells,', len(cells), 'kept')
month_T = np.zeros((len(keep), len(cells)))
for n, k in enumerate(keep):
    x = f['tavg'][k]
    for c, key in enumerate(cells):
        j0, j1, i0, i1, _ = box[key]
        b = x[j0:j1, i0:i1]
        month_T[n, c] = np.ma.average(b, weights=np.cos(np.deg2rad(la[j0:j1]))[:, None] * np.ones(b.shape))
days = np.tile([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], len(YEARS))
yr, mo = np.repeat(YEARS, 12), np.tile(np.arange(1, 13), len(YEARS))
t2m = get('T2M_MONTH') - 273.15
leap = pd.to_datetime(dict(year=yr, month=mo, day=1)).dt.days_in_month.values

# --- 2. Tables ------------------------------------------------------------------------------------
names = ['litter_inc_above', 'litter_inc_below', 'Hglitter_inc_above', 'Hglitter_inc_below', 'Hg_precip2ground',
         'Hg_canopy2ground', 'em_Hg_litter', 'em_Hg_soil', 'HET_RESP', 'SAP_AB_TURN', 'LEAF_TURN', 'FRUIT_TURN', 'ROOT_TURN',
         'LEAF_BM_LITTER', 'SAP_AB_BM_LITTER', 'SAP_BE_BM_LITTER', 'HEART_AB_BM_LITTER', 'HEART_BE_BM_LITTER',
         'ROOT_BM_LITTER', 'FRUIT_BM_LITTER', 'RESERVE_BM_LITTER']
D = {n: get(n) for n in names}
for q in ('ACTIVE', 'SLOW', 'PASSIVE'):
    D['Hg_' + q], D['C_' + q] = get('Hg_32L_' + q), get('CARBON_32L_' + q)
frac = np.nan_to_num(veg)
cell = lambda n: (np.nan_to_num(get(n)) * frac).sum(1)                    # variable per m2 of PFT -> per m2 of cell
raw = lambda n: np.nan_to_num(get(n)).sum(1)                              # variable already per m2 of cell
B = dict(
    Hg_litiere_ug_m2_an=(cell('Hglitter_inc_above') + cell('Hglitter_inc_below')) * F / 1000,
    Hg_depot_ug_m2_an=(raw('Hg_precip2ground') + raw('Hg_canopy2ground')) * F / 1000,
    Hg_emis_litiere_ug_m2_an=cell('em_Hg_litter') * F / 1000,
    Hg_emis_sol_ug_m2_an=(cell('em_Hg_soil') + cell('em_Hg_flood') + cell('em_Hg_flood_soil')) * F / 1000,
    Hg_stock_total_ug_m2=(sum(cell('Hg_32L_' + q) for q in ('ACTIVE', 'SLOW', 'PASSIVE'))
        + sum(cell(n) for n in ('Hglitter_above_str', 'Hglitter_above_met', 'Hglitter_below_str_sum', 'Hglitter_below_met_sum'))
        + sum(raw(n) for n in ('DOHg_ref_free', 'DOHg_lab_free', 'DOHg_ref_ads', 'DOHg_lab_ads'))) / 1000)
prof = {q: (get('Hg_32L_PFTMEAN_' + q), get('CARBON_32L_PFTMEAN_' + q)) for q in 'ASP'}
ROFF = get('runoff_forest') * 365                                         # surface runoff of the forest soil tile, kg/m2/day -> mm/yr
DOHG = np.nan_to_num(get('DOHg_32L_pftmean')) / 1000                      # dissolved Hg by layer, cell mean, ng -> ug/m2
surf = []
flux, wood, ref, clim, soil, temp, budget = [], [], [], [], [], [], []
for c, (j, i) in enumerate(cells):
    ident = dict(maille_lat=lat[j], maille_lon=lon[i])
    for p in range(1, 15):
        v = veg[:, p, j, i]
        if not np.nanmax(v) > 0:
            continue
        z = lambda n: D[n][:, p, j, i]
        with np.errstate(all='ignore'):
            dep = np.where(v > 1e-6, (z('Hg_precip2ground') + z('Hg_canopy2ground')) * F / 1000 / v, np.nan)
        d = dict(ident, pft=p + 1, annee=YEARS, fraction_pft=v,
                 C_litiere_surface_gC_m2_an=z('litter_inc_above') * F, C_litiere_sol_gC_m2_an=z('litter_inc_below') * F,
                 Hg_litiere_surface_ug_m2_an=z('Hglitter_inc_above') * F / 1000, Hg_litiere_sol_ug_m2_an=z('Hglitter_inc_below') * F / 1000,
                 Hg_depot_sol_ug_m2_an=dep, ref_Hg_emis_litiere_ug_m2_an=z('em_Hg_litter') * F / 1000,
                 ref_Hg_emis_sol_ug_m2_an=z('em_Hg_soil') * F / 1000, ref_resp_hetero_gC_m2_an=z('HET_RESP') * 365)
        for q in ('ACTIVE', 'SLOW', 'PASSIVE'):
            d['ref_Hg_%s_ug_m2_0_38m' % q.lower()] = z('Hg_' + q) / 1000
        for q in ('ACTIVE', 'SLOW', 'PASSIVE'):
            d['ref_C_%s_gC_m2_0_38m' % q.lower()] = z('C_' + q)
        flux.append(pd.DataFrame(d))
        wa = z('SAP_AB_TURN') + z('SAP_AB_BM_LITTER') + z('HEART_AB_BM_LITTER')
        oa = z('LEAF_TURN') + z('LEAF_BM_LITTER') + z('FRUIT_TURN') + z('FRUIT_BM_LITTER') + z('RESERVE_BM_LITTER')
        wb = z('SAP_BE_BM_LITTER') + z('HEART_BE_BM_LITTER')
        ob = z('ROOT_TURN') + z('ROOT_BM_LITTER')
        with np.errstate(all='ignore'):
            sa, sb = np.where(wa + oa > 0, wa / (wa + oa), 0), np.where(wb + ob > 0, wb / (wb + ob), 0)
        wood.append(pd.DataFrame(dict(ident, pft=p + 1, annee=YEARS, part_bois_litiere_surface=sa, part_bois_litiere_sol=sb)))
    d = dict(ident, annee=YEARS)
    for q, n in zip('ASP', ('actif', 'lent', 'passif')):
        d['Hg_%s_ug_m2_0_18.6cm' % n] = prof[q][0][:, :7, j, i].sum(1) / 1000
        d['C_%s_gC_m2_0_18.6cm' % n] = prof[q][1][:, :7, j, i].sum(1)
    d['Hg_couche1_ug_m2'] = sum(prof[q][0][:, 0, j, i] for q in 'ASP') / 1000
    ref.append(pd.DataFrame(d))
    budget.append(pd.DataFrame(dict(ident, annee=YEARS, **{n: x[:, j, i] for n, x in B.items()})))
    surf.append(pd.DataFrame(dict(ident, annee=YEARS, ruissellement_surface_foret_mm_an=ROFF[:, j, i],
                                  **{'DOHg_couche%02d_ug_m2' % (l + 1): DOHG[:, l, j, i] for l in range(11)})))
    m = dict(ident, annee=yr, mois=mo, pluie_mm=H['rain'][:, j, i] * days, neige_mm=H['snowf'][:, j, i] * days,
             ruissellement_plus_drainage_mm=H['mrro'][:, j, i] * 86400 * days, rayonnement_W_m2=H['swdown'][:, j, i])
    for l in range(11):
        m['eau_couche%02d_kg_m2' % (l + 1)] = H['SoilMoist'][:, l, j, i]
    clim.append(pd.DataFrame(m))
    soil.append(dict(ident, argile=float(R['clay_frac'][0, j, i]), sable=float(R['sand_frac'][0, j, i]),
                     densite_kg_m3=float(R['bulk_dens'][0, j, i]), pH=float(R['soil_ph'][0, j, i]),
                     poor_soils=float(R['poor_soils'][0, j, i]), classe_texture=int(np.ma.filled(R['njsc'][:], 0).squeeze()[j, i]),
                     part_nclimgrid=box[(j, i)][4]))
    T = month_T[:, c]
    year_mean = np.repeat((T * leap).reshape(-1, 12).sum(1) / leap.reshape(-1, 12).sum(1), 12)
    temp.append(pd.DataFrame(dict(ident, annee=yr, mois=mo, T_nclimgrid_degC=T,
                                  T_corrigee_degC=T + np.repeat(t2m[:, j, i], 12) - year_mean)))
for name, x in (('entrees_annuelles_par_pft', pd.concat(flux)), ('part_bois_litiere_annuelle', pd.concat(wood)),
                ('reference_stocks_0_18cm_par_maille', pd.concat(ref)), ('climat_mensuel_par_maille', pd.concat(clim)),
                ('temperature_air_mensuelle_provisoire', pd.concat(temp).round(3)), ('sol_par_maille', pd.DataFrame(soil)),
                ('reference_bilan_hg_par_maille', pd.concat(budget)),
                ('ruissellement_surface_et_dohg_annuel', pd.concat(surf))):
    x.to_csv(OUT + name + '.csv', index=False, float_format='%.6g')
    print(name, x.shape, 'NaN', int(x.isna().sum().sum()))
