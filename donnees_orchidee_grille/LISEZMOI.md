# Entrées et stocks d'ORCHIDEE-Hg pour 53 mailles de l'est des États-Unis

Extraits le 24 décembre 2026 par `extract_all_cells.py` depuis `US_east.zip` (Zenodo 22811729), avec les mêmes formules que `donnees_orchidee/`. Contrôle : les 14 mailles communes aux deux dossiers donnent les mêmes valeurs. `donnees_orchidee/` n'a pas été modifié.

- 53 mailles sur 76 : les 23 autres ont moins de 25 % de leur surface dans nClimGrid (seuil choisi par Claude), donc pas de température mensuelle.
- La température mensuelle est **provisoire** (cycle nClimGrid, moyenne annuelle d'ORCHIDEE-Hg).
- Il n'y a pas de fichier d'amplitude jour-nuit : seul le réglage « ORCHIDEE » peut tourner ici.

| Fichier | Contenu |
|---|---|
| `entrees_annuelles_par_pft.csv` | litière C et Hg, dépôt de Hg, émissions, par PFT |
| `part_bois_litiere_annuelle.csv` | part de bois dans la litière |
| `climat_mensuel_par_maille.csv` | pluie, ruissellement + drainage, eau par couche |
| `temperature_air_mensuelle_provisoire.csv` | température de l'air |
| `sol_par_maille.csv` | argile, sable, densité, pH, classe de texture |
| `reference_stocks_0_18cm_par_maille.csv` | stocks de C et de Hg d'ORCHIDEE-Hg, 0-18,6 cm |
| `reference_bilan_hg_par_maille.csv` | termes du bilan de Hg ; export dissous = litière + dépôt - émissions - variation de stock |
| `ruissellement_surface_et_dohg_annuel.csv` | ruissellement de surface (`runoff_forest`, sol forestier seulement, mm/an) et Hg dissous des 11 premières couches (µg/m²) |

Le Hg dissous exporté n'est pas publié : les champs `EXP_DOHg_*` sont en commentaire dans `file_def_orchidee.xml` (l. 1409-1421) et le Fortran ne les envoie pas.
