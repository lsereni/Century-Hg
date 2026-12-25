# Temperature mensuelle provisoire : cycle mensuel nClimGrid (NOAA) + moyenne annuelle ORCHIDEE-Hg
# Fichier source : https://noaa-nclimgrid-monthly-pds.s3.amazonaws.com/nclimgrid_tavg.nc
import netCDF4 as nc, numpy as np, pandas as pd
D = '/mnt/project-files/century_hg/donnees_orchidee/'
f = nc.Dataset('/tmp/tavg.nc'); v = f['tavg']
la = np.array(f['lat'][:]); lo = np.array(f['lon'][:])
t = nc.num2date(f['time'][:], f['time'].units)
an = np.array([a.year for a in t]); mo = np.array([a.month for a in t])
k = np.where((an >= 1901) & (an <= 2022))[0]
s = pd.read_csv(D + 'sol_par_maille.csv')
T = pd.read_csv(D + 'temperature_annuelle_par_maille.csv')
C = [(np.where((la >= r.maille_lat-1) & (la < r.maille_lat+1))[0],
      np.where((lo >= r.maille_lon-1) & (lo < r.maille_lon+1))[0]) for _, r in s.iterrows()]
M = np.full((len(k), len(C)), np.nan); couv = np.zeros(len(C))
for n, kk in enumerate(k):                       # un mois a la fois
    x = v[kk]
    for c, (I, J) in enumerate(C):               # moyenne de maille de 2 degres, ponderee par cos(lat)
        b = x[I[0]:I[-1]+1, J[0]:J[-1]+1]
        w = np.cos(np.deg2rad(la[I]))[:, None] * np.ones(b.shape)
        M[n, c] = np.ma.average(b, weights=w)
        if n == 0: couv[c] = 1 - np.ma.getmaskarray(b).mean()
d = pd.concat([pd.DataFrame(dict(maille_lat=r.maille_lat, maille_lon=r.maille_lon, annee=an[k], mois=mo[k],
      T_nclimgrid_degC=M[:, c], fraction_maille_couverte=couv[c])) for c, (_, r) in enumerate(s.iterrows())])
d['nj'] = pd.to_datetime(dict(year=d.annee, month=d.mois, day=1)).dt.days_in_month
d['p'] = d.T_nclimgrid_degC * d.nj
a = d.groupby(['maille_lat', 'maille_lon', 'annee'])[['p', 'nj']].sum(); a['Ta'] = a.p / a.nj
d = d.merge(a.Ta.reset_index()).merge(T)
# correction : la moyenne annuelle devient celle d'ORCHIDEE-Hg
d['T_corrigee_degC'] = d.T_nclimgrid_degC + d.temperature_air_moyenne_annuelle_degC - d.Ta
d[['maille_lat', 'maille_lon', 'annee', 'mois', 'T_nclimgrid_degC', 'T_corrigee_degC',
   'fraction_maille_couverte']].round(3).to_csv(D + 'temperature_air_mensuelle_provisoire.csv', index=False)
