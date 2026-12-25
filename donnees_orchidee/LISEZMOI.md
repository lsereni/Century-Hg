# Donnees ORCHIDEE-Hg pour les 17 sites MLN

Source : sorties publiees US_east (doi 10.5281/zenodo.22811729) et depots GEOS-Chem (doi 10.5281/zenodo.22810103).
Les 17 sites tombent dans 15 mailles de 2 degres. La correspondance site-maille est dans sol_par_maille.csv.

| Fichier | Contenu | Pas |
| --- | --- | --- |
| entrees_annuelles_par_pft.csv | C et Hg de la litiere, depot au sol, fraction du PFT ; colonnes ref_ = resultats ORCHIDEE-Hg pour comparer | annuel, 1901-2022 |
| climat_mensuel_par_maille.csv | pluie, neige, ruissellement + drainage, rayonnement, eau du sol (11 couches) | mensuel, 1901-2022 |
| reference_stocks_0_18cm_par_maille.csv | pas un forcage : stocks C et Hg d'ORCHIDEE-Hg de 0 a 18,6 cm, moyenne de maille, lus par century_hg.R pour comparer | annuel, 1901-2022 |
| sol_par_maille.csv | argile, sable, densite, pH | constant |

A savoir :
- Les flux par PFT sont en m2 de PFT. Le depot au sol a ete divise par la fraction du PFT.
- Aucune temperature mensuelle n'est publiee par ORCHIDEE-Hg. En attendant CRU-JRA : temperature_air_mensuelle_provisoire.csv (1901-2022), cycle mensuel de nClimGrid (NOAA), avec la moyenne annuelle d'ORCHIDEE-Hg (colonne T_corrigee_degC, a utiliser). C'est la temperature de l'air, pas du sol. Maille de PA03 et PA30 : 1 % seulement couvert par nClimGrid (hors des Etats-Unis ou lac), donc peu fiable ; MI48 et SC05 : environ 27 %.
- Depots GEOS-Chem interpoles (bilineaire) au centre de maille. Annees sans fichier : 1987, 1990, 1991, 2000, 2016, 2017.
- ORCHIDEE-Hg utilise le depot preindustriel jusqu'en 1970 inclus, puis repete la derniere annee disponible quand le fichier manque (2021 et 2022 = 2020).
- Hg_litiere_feuilles_seules : part des feuilles seules, sans fruits ni bois.

Ajouts du 24/12/2026 :
- amplitude_thermique_mensuelle_provisoire.csv : Tmax - Tmin mensuels (degC), NOAA nClimGrid, 1901-2022. Sert seulement a l'evapotranspiration potentielle du reglage CENTURY. A remplacer par CRU-JRA.
- part_bois_litiere_annuelle.csv : part du bois (aubier + coeur) dans le C de la litiere, a la surface et dans le sol, calculee depuis USAE2d_stomate_1900_2022.nc (variables *_TURN et *_BM_LITTER). La somme des organes redonne litter_inc_above et litter_inc_below (mediane 1,000). 0 quand il n'y a pas de litiere.
- sol_par_maille.csv, colonne classe_texture : classe de sol d'ORCHIDEE (njsc, sechiba_restart.nc) ; 1 = grossier, 2 = moyen, 3 = fin.
- ruissellement_surface_et_dohg_annuel.csv : ruissellement de surface du sol forestier (runoff_forest, mm/an) et Hg dissous des couches 1 a 11 (DOHg_32L_pftmean, ug/m2, moyenne de maille), 1901-2022. Sert au lessivage 4 (1 couche) et au ruissellement des 11 couches.

Les scripts d'extraction, les depots GEOS-Chem bruts et la temperature annuelle ne sont pas dans ce depot : century_hg.R ne les lit pas.
