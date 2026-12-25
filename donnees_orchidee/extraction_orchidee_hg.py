#!/usr/bin/env python3
# Claude Science — the python cells of one conversation, exported 2026-12-22 18:51 UTC
# assembled by Claude Science from its record of each cell (the cell's code as read back after it ran) — the code that RAN, nothing re-derived but for ACCOUNT-ID-REMOVED, which stands for an account's folder in a path, and for a cell marked kept, which stands indented inside try/except and ends with the statement that failed; run it top to bottom in one interpreter

# ── cell 1 · run_r80k3qnb8c4a83pjfkz28z6kvw · succeeded ─────────────────────────────────────────────

import netCDF4 as nc, numpy as np, pandas as pd, csv, os
P='/tmp/oh/us/US_east/'
S=nc.Dataset(P+'USAE2d_stomate_1900_2022.nc'); H=nc.Dataset(P+'USAE2d_sechiba_1900_2022.nc'); R=nc.Dataset(P+'out1449/sechiba_restart.nc')
print([a for a in S.ncattrs()][:20]); print(str(getattr(S,'history','-'))[:600]); print(getattr(S,'name','-'))
print('HET_RESP',getattr(S['HET_RESP'],'units','-'),[n for n in S.variables if 'resp' in n.lower()])
k=slice(109,119); A=lambda n:np.ma.filled(np.ma.mean(S[n][k],axis=0),np.nan)
f=48*365
clay=np.where(np.array(R['clay_frac'][0])>1,np.nan,np.array(R['clay_frac'][0]))
V=A('VEGET_MAX');La=A('litter_inc_above')*f;Lb=A('litter_inc_below')*f
Ha=A('Hglitter_inc_above')*f;Hb=A('Hglitter_inc_below')*f
el=A('em_Hg_litter')*f;es=A('em_Hg_soil')*f
dep=(A('Hg_precip2ground')+A('Hg_canopy2ground'))*f/V
hr=A('HET_RESP')*365
C=[A('CARBON_32L_'+q) for q in('ACTIVE','SLOW','PASSIVE')];G=[A('Hg_32L_'+q) for q in('ACTIVE','SLOW','PASSIVE')]
rs={'above':.45,'below':.45}
res=[]
for p in (3,5):
  for j in range(10):
    for i in range(10):
      if not(V[p,j,i]>.05 and La[p,j,i]>50): continue
      # fraction non transférée de la litière : métabolique .55 ; structural (L~.3 dans structural)
      Fm=.6916; Ls=.22/(1-Fm); Ls=min(Ls,.6)
      ra=Fm*.45+(1-Fm)*((1-Ls)*.55+.7*Ls); rb=Fm*.45+(1-Fm)*((1-Ls)*.45+.7*Ls)
      fo=el[p,j,i]/(Ha[p,j,i]*(1-ra)+Hb[p,j,i]*(1-rb))
      Lc=La[p,j,i]*ra+Lb[p,j,i]*rb; rl=La[p,j,i]+Lb[p,j,i]-Lc
      Rs=hr[p,j,i]-rl; Gs=(Rs/.45-Lc)/1.55
      w=[(1-.75*clay[j,i])/.149,1/5.48,1/241]
      q=sum(a*b[p,j,i] for a,b in zip(w,G))/sum(a*b[p,j,i] for a,b in zip(w,C))
      F=Gs*q; Lh=Ha[p,j,i]+Hb[p,j,i]-el[p,j,i]
      res.append((p+1,fo,es[p,j,i]/(.45*(2*F+Lh+dep[p,j,i])),Gs/(sum(a*b[p,j,i] for a,b in zip(w,C)))))
E=pd.DataFrame(res,columns=['PFT','fd_org','fd_min','env']); print(E.groupby('PFT').describe(percentiles=[.1,.5,.9]).T.round(4).to_string())

# ── cell 2 · run_a5rcgkb1qvj2j2bfn6wmgj00yk · succeeded ─────────────────────────────────────────────

os.makedirs('donnees',exist_ok=True)
sites=pd.read_csv('/tmp/old/centuryDOC-Hg/analysis/out/sites_selected.csv'); sites=sites[(sites.inside==True)&sites.pft.notna()]
lat=np.array(S['lat'][:]);lon=np.array(S['lon'][:]); T=np.arange(1901,1901+122)
cells=sites[['cell_lat','cell_lon']].drop_duplicates().values
idx=[(int(abs(lat-a).argmin()),int(abs(lon-b).argmin()),a,b) for a,b in cells]
g=lambda n:np.ma.filled(S[n][:].astype(float),np.nan)
D={n:g(n) for n in ['VEGET_MAX','litter_inc_above','litter_inc_below','Hglitter_inc_above','Hglitter_inc_below','Hg_precip2ground','Hg_canopy2ground','em_Hg_litter','em_Hg_soil','HET_RESP','LEAF_TURN','LEAF_BM_LITTER','FRUIT_TURN','FRUIT_BM_LITTER','RESERVE_BM_LITTER','SAP_AB_BM_LITTER','HEART_AB_BM_LITTER','SAP_AB_TURN']}
for q in ('ACTIVE','SLOW','PASSIVE'): D['Hg_'+q]=g('Hg_32L_'+q);D['C_'+q]=g('CARBON_32L_'+q)
fo=[];pr=[];mo=[];so=[]
for j,i,a,b in idx:
  for p in range(1,15):
    v=D['VEGET_MAX'][:,p,j,i]
    if not np.nanmax(v)>0: continue
    z=lambda n:D[n][:,p,j,i]
    with np.errstate(all='ignore'): dp=np.where(v>1e-6,(z('Hg_precip2ground')+z('Hg_canopy2ground'))*f/1000/v,np.nan)
    fo.append(pd.DataFrame(dict(maille_lat=a,maille_lon=b,pft=p+1,annee=T,fraction_pft=v,C_litiere_surface_gC_m2_an=z('litter_inc_above')*f,C_litiere_sol_gC_m2_an=z('litter_inc_below')*f,Hg_litiere_surface_ug_m2_an=z('Hglitter_inc_above')*f/1000,Hg_litiere_sol_ug_m2_an=z('Hglitter_inc_below')*f/1000,Hg_depot_sol_ug_m2_an=dp,ref_Hg_emis_litiere_ug_m2_an=z('em_Hg_litter')*f/1000,ref_Hg_emis_sol_ug_m2_an=z('em_Hg_soil')*f/1000,ref_resp_hetero_gC_m2_an=z('HET_RESP')*365,**{'ref_Hg_%s_ug_m2_0_38m'%q.lower():z('Hg_'+q)/1000 for q in('ACTIVE','SLOW','PASSIVE')},**{'ref_C_%s_gC_m2_0_38m'%q.lower():z('C_'+q) for q in('ACTIVE','SLOW','PASSIVE')})))
  d=dict(maille_lat=a,maille_lon=b,annee=T)
  for q,n in zip('ASP',('actif','lent','passif')):
    d['Hg_%s_ug_m2_0_18.6cm'%n]=S['Hg_32L_PFTMEAN_'+q][:,:7,j,i].sum(axis=1)/1000; d['C_%s_gC_m2_0_18.6cm'%n]=S['CARBON_32L_PFTMEAN_'+q][:,:7,j,i].sum(axis=1)
  pr.append(pd.DataFrame(d))
  days=np.tile([31,28,31,30,31,30,31,31,30,31,30,31],122)
  m=dict(maille_lat=a,maille_lon=b,annee=np.repeat(T,12),mois=np.tile(np.arange(1,13),122),pluie_mm=H['rain'][:,j,i]*days,neige_mm=H['snowf'][:,j,i]*days,ruissellement_plus_drainage_mm=H['mrro'][:,j,i]*86400*days,rayonnement_W_m2=H['swdown'][:,j,i])
  for l in range(11): m['eau_couche%02d_kg_m2'%(l+1)]=H['SoilMoist'][:,l,j,i]
  mo.append(pd.DataFrame(m))
  so.append(dict(maille_lat=a,maille_lon=b,sites=' '.join(sites[(sites.cell_lat==a)&(sites.cell_lon==b)].site),pft_sites=' '.join(map(str,sorted(set(sites[(sites.cell_lat==a)&(sites.cell_lon==b)].pft.astype(int))))),argile=float(R['clay_frac'][0,j,i]),sable=float(R['sand_frac'][0,j,i]),densite_kg_m3=float(R['bulk_dens'][0,j,i]),pH=float(R['soil_ph'][0,j,i]),poor_soils=float(R['poor_soils'][0,j,i])))
FO=pd.concat(fo);PR=pd.concat(pr);MO=pd.concat(mo);SO=pd.DataFrame(so)
for n,x in(('entrees_annuelles_par_pft',FO),('reference_stocks_0_18cm_par_maille',PR),('climat_mensuel_par_maille',MO),('sol_par_maille',SO)):
  x.to_csv('donnees/%s.csv'%n,index=False,float_format='%.6g'); print(n,x.shape,'NaN:',x.isna().sum()[x.isna().sum()>0].to_dict())
print(SO.round(3).to_string()); print(MO.iloc[-12:,:9].round(2).to_string())
print('fraction somme (avec sol nu)',[round(float(D['VEGET_MAX'][115,:,j,i].sum()),3) for j,i,_,_ in idx])
# controles : precip annuelle, eau perdue
y=MO.groupby(['maille_lat','maille_lon','annee'])[['pluie_mm','neige_mm','ruissellement_plus_drainage_mm']].sum(); print(y.describe().round(0).to_string())
# allocation bois
print([n for n in S.variables if 'Hg' in n and ('green' in n.lower() or 'bm' in n.lower() or 'wood' in n.lower() or 'brown' in n.lower())])
if 'Hg_greenabove_loss' in S.variables:
  GL=g('Hg_greenabove_loss'); print(S['Hg_greenabove_loss'].units)
  s_=slice(109,119)
  mean=lambda x:np.nanmean(x[s_],axis=0)
  gl=mean(GL)*f; cg=mean(D['LEAF_TURN']+D['LEAF_BM_LITTER']+D['FRUIT_TURN']+D['FRUIT_BM_LITTER']+D['RESERVE_BM_LITTER'])*365; cw=mean(D['SAP_AB_BM_LITTER']+D['HEART_AB_BM_LITTER']+D['SAP_AB_TURN'])*365; tot=mean(D['Hglitter_inc_above'])*f
  for p in(3,5):
    ok=(mean(D['VEGET_MAX'])[p]>.05)&(tot[p]>100)
    r=((tot-gl)/cw/(gl/cg))[p][ok]; print('PFT',p+1,'n',ok.sum(),'(Hg/C bois)/(Hg/C feuille) quantiles',np.nanpercentile(r,[10,50,90]).round(3),'part du bois dans Hg litière',np.nanpercentile(((tot-gl)/tot)[p][ok],[10,50,90]).round(2))

# ── cell 3 · run_37tnveg6nxqjz1f2dzwpxzcjgt · succeeded ─────────────────────────────────────────────

s_=slice(109,119); M=lambda n:np.nanmean(g(n)[s_],axis=0)
hb={q:M('Hg_bm_'+q) for q in('leaves','fruit','carbres','sapab','heartab','sapbel','heartbel','root')}
inc=M('Hg_greenabove_inc')*f; gl=M('Hg_greenabove_loss')*f; tot=mean(D['Hglitter_inc_above'])*f; dry=(M('Hg0_dry')+M('HgII_dry'))*f
W={q:mean(D[q])*365 for q in('SAP_AB_BM_LITTER','HEART_AB_BM_LITTER')}; Lf=mean(D['LEAF_TURN']+D['LEAF_BM_LITTER'])*365; Fr=mean(D['FRUIT_TURN']+D['FRUIT_BM_LITTER'])*365
for q in hb: print(q,S['Hg_bm_'+q].units, end=' ; ')
print()
qq=lambda x:np.nanpercentile(x,[10,50,90]).round(3)
for p in(3,5):
  ok=(mean(D['VEGET_MAX'])[p]>.05)&(tot[p]>100); v=mean(D['VEGET_MAX'])[p]
  print('PFT',p+1)
  for q in hb: print('  Hg_bm',q,'/ feuille',qq((hb[q]/hb['leaves'])[p][ok]))
  print('  fixation/perte verte',qq((inc/gl)[p][ok]),'fixation/dépôt sec par m2 PFT',qq((inc[p]/(dry[p]/v))[ok]),'litière verte / litière totale',qq((gl/tot)[p][ok]))
  wood=((hb['sapab']*W['SAP_AB_BM_LITTER']+hb['heartab']*W['HEART_AB_BM_LITTER']))[p][ok]; lea=(hb['leaves']*Lf)[p][ok]; fr_=(hb['fruit']*Fr)[p][ok]; t_=tot[p][ok]
  print('  reconstitué / total : bois',qq(wood/t_),'feuilles',qq(lea/t_),'fruits',qq(fr_/t_)); print('  litière totale / dépôt sec',qq((tot[p]/(dry[p]/v))[ok]))
  if p==3: print('  si coefficient bois 0,593 au lieu de 1,407 : total x',qq(1-(wood/t_)*(1-.593/1.407)))
  if p==5: print('  si coefficient bois 0,293 au lieu de 0,171 : total x',qq(1+(wood/t_)*(.293/.171-1)))

# ── cell 4 · run_b71f1xn2hgy0kr3m7b15z033kv · succeeded ─────────────────────────────────────────────

GL=g('Hg_greenabove_loss')
ix={(a,b):(j,i) for j,i,a,b in idx}
FO['Hg_litiere_feuilles_seules_ug_m2_an']=[0.0]*len(FO)
FO['Hg_litiere_feuilles_seules_ug_m2_an']=np.concatenate([GL[:,p-1,ix[(a,b)][0],ix[(a,b)][1]]*f/1000 for (a,b,p),_ in FO.groupby(['maille_lat','maille_lon','pft'],sort=False)])
FO.to_csv('donnees/entrees_annuelles_par_pft.csv',index=False,float_format='%.6g')
o=[]
for _,s in sites.iterrows():
  j,i=ix[(s.cell_lat,s.cell_lon)];p=int(s.pft)-1
  leaf=gl[p,j,i]/1000; to=tot[p,j,i]/1000; hbx=hb['leaves'][p,j,i]
  wo=(hb['sapab'][p,j,i]*W['SAP_AB_BM_LITTER'][p,j,i]+hb['heartab'][p,j,i]*W['HEART_AB_BM_LITTER'][p,j,i])/1000
  o.append(dict(site=s.site,pft=p+1,total=to,feuilles=leaf,bois=wo,fruits_par_diff=to-leaf-wo,part_fruits=(to-leaf-wo)/to,rapport_fruit_feuille=hb['fruit'][p,j,i]/hbx,fruits_si_conc_feuille=hbx*Fr[p,j,i]/1000,MLN=s.mln_hg_dep_ug_m2))
O=pd.DataFrame(o);O['total_si_fruit=feuille']=O.feuilles+O.bois+O.fruits_si_conc_feuille; print(O.round(2).to_string()); print(O.groupby('pft').part_fruits.agg(['min','max']))

# ── cell 5 · run_wykh3jv8sys5pwk2trz7r7je6y · succeeded ─────────────────────────────────────────────

import glob,re
dd='/tmp/oh/dep/'; w=nc.Dataset(dd+'wetdep_2010_ngm2s.nc');q=nc.Dataset(dd+'drydep_2010_ngm2s.nc')
for x in(w,q): print({n:(v.dimensions,v.shape,getattr(v,'units','-'),getattr(v,'long_name','-')) for n,v in x.variables.items()})
fs=sorted(os.path.basename(x) for x in glob.glob(dd+'*.nc')); wy=sorted(re.findall(r'wetdep_(\w+?)_',' '.join(fs)));dy=sorted(re.findall(r'drydep_(\w+?)_',' '.join(fs))); print(len(wy),len(dy),'manquants wet',[y for y in range(1970,2021) if str(y) not in wy],'dry',[y for y in range(1970,2021) if str(y) not in dy])

# ── cell 6 · run_fm047tt3thw14xbr8aa52n55t6 · succeeded ─────────────────────────────────────────────

sec=np.array([31,28,31,30,31,30,31,31,30,31,30,31])*86400
gl_la=np.array(w['lat'][:]);gl_lo=np.array(w['lon'][:])
def bil(x,a,b):
    j0=np.searchsorted(gl_la,a)-1;i0=np.searchsorted(gl_lo,b)-1; u=(a-gl_la[j0])/(gl_la[j0+1]-gl_la[j0]);t=(b-gl_lo[i0])/(gl_lo[i0+1]-gl_lo[i0])
    return (1-u)*((1-t)*x[:,j0,i0]+t*x[:,j0,i0+1])+u*((1-t)*x[:,j0+1,i0]+t*x[:,j0+1,i0+1])
rr=[]
for y in wy:
    a_=nc.Dataset(dd+'wetdep_%s_ngm2s.nc'%y);b_=nc.Dataset(dd+'drydep_%s_ngm2s.nc'%y)
    X=dict(depot_humide=a_['wetdep'][:],depot_sec_Hg2=b_['drydep_Hg2'][:],depot_sec_HgP=b_['drydep_HgP'][:],depot_sec_Hg0=b_['drydep_Hg0'][:])
    for j,i,a,b in idx:
        rr.append(pd.DataFrame(dict(maille_lat=a,maille_lon=b,annee='preindustriel' if y.startswith('pre') else y,mois=range(1,13),**{n+'_ug_m2_mois':np.array(bil(v,a,b))*sec/1000 for n,v in X.items()})))
DP=pd.concat(rr); DP.to_csv('donnees/depots_geoschem_mensuels.csv',index=False,float_format='%.6g'); print(DP.shape,DP.isna().sum().sum(),DP.iloc[:,4:].min().to_dict())
ann=DP.groupby(['maille_lat','maille_lon','annee']).sum(numeric_only=True).drop(columns='mois')
W3={n:np.ma.filled(S[n][:],np.nan) for n in('HgII_wet','HgII_dry','Hg0_dry')}
o=[]
for j,i,a,b in idx:
  for y in ('1970','1985','2010'):
    t=int(y)-1901; z=ann.loc[(a,b,y)]
    c=[np.nansum(W3[n][t,:,j,i])*f/1000 for n in W3]
    o.append(dict(la=a,lo=b,an=y,hum=c[0]/z.iloc[0],sec2=c[1]/(z.iloc[1]+z.iloc[2]),sec2_sansP=c[1]/z.iloc[1],hg0=c[2]/z.iloc[3]))
C_=pd.DataFrame(o); print(C_.groupby('an')[['hum','sec2','sec2_sansP','hg0']].describe(percentiles=[.5]).T.round(2).to_string())
sh=DP[DP.annee!='preindustriel'].groupby('mois').sum(numeric_only=True).iloc[:,2:]; print((sh/sh.sum()).round(3).to_string())
pi=ann.xs('preindustriel',level='annee').sum(axis=1); t10=ann.xs('2010',level='annee').sum(axis=1); print('2010/preindustriel',(t10/pi).describe().round(2).to_dict())
# controle fermeture annuelle C/Hg fichier entrees
print('fraction',FO.fraction_pft.between(0,1).all(),'neg',(FO.drop(columns=['maille_lat','maille_lon'])<-1e-9).sum().sum())
import shutil; 

# ── cell 7 · run_evng7yxm8pebzwnkdf23zs5vns · succeeded ─────────────────────────────────────────────

U=ann.iloc[:,[0,1,3]]; mod={}
yrs=list(U.index.get_level_values('annee').unique())
res=[]
for t in range(122):
    m_=np.array([[np.nansum(W3[n][t,:,j,i])*f/1000 for n in W3] for j,i,a,b in idx]).ravel()
    e={y:np.sqrt(np.mean((m_/np.array([U.loc[(a,b,y)].values for j,i,a,b in idx]).ravel()-1)**2)) for y in yrs}
    b2=min(e,key=e.get); res.append((1901+t,b2,round(e[b2],3)))
print([r for r in res if str(r[0])!=r[1]]); print(max(r[2] for r in res if str(r[0])==r[1]))

# ── cell 8 · run_3f2xxcd46g8v4fzvz90q32r953 · succeeded ─────────────────────────────────────────────

t2=g('T2M_MONTH')
TA=pd.concat([pd.DataFrame(dict(maille_lat=a,maille_lon=b,annee=T,temperature_air_moyenne_annuelle_degC=t2[:,j,i]-273.15)) for j,i,a,b in idx]); TA.to_csv('donnees/temperature_annuelle_par_maille.csv',index=False,float_format='%.5g'); print(TA.isna().sum().sum(),TA.groupby(['maille_lat','maille_lon']).temperature_air_moyenne_annuelle_degC.mean().round(1).to_dict())
notes='''# Donnees ORCHIDEE-Hg pour les 17 sites MLN

Source : sorties publiees US_east (doi 10.5281/zenodo.22811729) et depots GEOS-Chem (doi 10.5281/zenodo.22810103).
Les 17 sites tombent dans 15 mailles de 2 degres. La correspondance site-maille est dans sol_par_maille.csv.

| Fichier | Contenu | Pas |
| --- | --- | --- |
| entrees_annuelles_par_pft.csv | C et Hg de la litiere, depot au sol, fraction du PFT ; colonnes ref_ = resultats ORCHIDEE-Hg pour comparer | annuel, 1901-2022 |
| climat_mensuel_par_maille.csv | pluie, neige, ruissellement + drainage, rayonnement, eau du sol (11 couches) | mensuel, 1901-2022 |
| temperature_annuelle_par_maille.csv | temperature de l'air | annuel, 1901-2022 |
| depots_geoschem_mensuels.csv | depots bruts, avant la canopee | mensuel |
| reference_stocks_0_18cm_par_maille.csv | stocks C et Hg de 0 a 18,6 cm, moyenne de maille | annuel, 1901-2022 |
| sol_par_maille.csv | argile, sable, densite, pH | constant |

A savoir :
- Les flux par PFT sont en m2 de PFT. Le depot au sol a ete divise par la fraction du PFT.
- Aucune temperature mensuelle n'est publiee.
- Depots GEOS-Chem interpoles (bilineaire) au centre de maille. Annees sans fichier : 1987, 1990, 1991, 2000, 2016, 2017.
- ORCHIDEE-Hg utilise le depot preindustriel jusqu'en 1970 inclus, puis repete la derniere annee disponible quand le fichier manque (2021 et 2022 = 2020).
- Hg_litiere_feuilles_seules : part des feuilles seules, sans fruits ni bois.
'''
open('donnees/LISEZMOI.md','w').write(notes)

