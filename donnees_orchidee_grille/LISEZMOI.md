# Entrées et stocks d'ORCHIDEE-Hg pour 53 mailles de l'est des États-Unis

Extraits le 24 décembre 2026 depuis `US_east.zip` (Zenodo 22811729), avec les mêmes formules que `donnees_orchidee/`. Contrôle : les 14 mailles communes aux deux dossiers donnent les mêmes valeurs. `donnees_orchidee/` n'a pas été modifié.

- 53 mailles sur 76 : les 23 autres ont moins de 25 % de leur surface dans nClimGrid (seuil choisi par Claude), donc pas de température mensuelle.
- La température mensuelle est **provisoire** (cycle nClimGrid, moyenne annuelle d'ORCHIDEE-Hg).
- L'amplitude jour-nuit, utilisée par le réglage « CENTURY », est dans `water/data/temperature_range_by_cell.csv`.

| Fichier | Contenu |
|---|---|
| `entrees_annuelles_par_pft.csv` | litière C et Hg, dépôt de Hg, émissions, par PFT |
| `part_bois_litiere_annuelle.csv` | part de bois dans la litière |
| `climat_mensuel_par_maille.csv` | pluie, ruissellement + drainage, eau par couche |
| `temperature_air_mensuelle_provisoire.csv` | température de l'air |
| `sol_par_maille.csv` | argile, sable, densité, pH, classe de texture |
| `reference_stocks_0_18cm_par_maille.csv` | stocks de C et de Hg d'ORCHIDEE-Hg, 0-18,6 cm |
| `reference_profiles_by_cell.csv` | profils d'ORCHIDEE-Hg par couche (C, Hg, DOC, Hg dissous), 1901-1920 et 2010-2019 |
| `doc_throughfall_by_pft.csv` | DOC apporté par la pluie et le pluviolessivat, par PFT (gC/m²/an), utilisé avec 11 couches |
| `ruissellement_surface_et_dohg_annuel.csv` | ruissellement de surface (`runoff_forest`, sol forestier seulement, mm/an) et Hg dissous des 11 premières couches (µg/m²) |

Les fichiers `reference_*` ne sont pas des forçages : `century_hg.R` les lit pour comparer ses résultats à ORCHIDEE-Hg.

Le Hg dissous exporté n'est pas publié : les champs `EXP_DOHg_*` sont en commentaire dans `file_def_orchidee.xml` (l. 1409-1421) et le Fortran ne les envoie pas.
