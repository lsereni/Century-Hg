# Bilan d'eau de CENTURY, sans ORCHIDEE

Demandé par Laura le 25/12/2026. Ce bilan est une option de `century_hg.R` et `v2/century_hg_v2.R`. L'eau d'ORCHIDEE-Hg reste l'option par défaut.

    Rscript century_hg.R                       eau d'ORCHIDEE-Hg, résultats dans results/
    Rscript century_hg.R run century           eau de CENTURY, résultats dans results_century_water/
    Rscript v2/century_hg_v2.R run century     idem, résultats dans v2/results_century_water/
    Rscript century_hg.R test century          tests de conservation avec l'eau de CENTURY

Sans terminal : changer `water_source` en haut du fichier. Les deux modèles ont alors besoin du dossier `water/`.
Avec l'eau de CENTURY, le lessivage 4 de la version 1 utilise un β par végétation, car le β par maille vient d'ORCHIDEE-Hg.

| Fichier | Contenu |
|---|---|
| `century_water.R` | bilan d'eau mensuel de CENTURY 4.5, fonction `century_water()`, et comparaison aux 53 mailles d'ORCHIDEE-Hg (10 s) |
| `test_coupling.R` | versions 1 et 2 avec cette eau à la place de celle d'ORCHIDEE-Hg (4 min) |
| `tests/` | contrôle contre le Fortran original |
| `data/temperature_range_by_cell.csv` | Tmax - Tmin mensuels, NOAA nClimGrid, provisoire |
| `data/leaf_by_cell.csv` | C des feuilles et de la litière de surface d'ORCHIDEE-Hg, utilisé par l'option (53 mailles, plus 43 N 81 O de la version 1) ; cycle saisonnier des feuilles = celui du LAI moyen de la maille (hypothèse) |
| `results/` | `scores.csv`, `water_by_cell.csv`, `coupling.csv`, `coupling_by_cell.csv`, figure |

Entrées pour un nouveau site : pluie, température et Tmax - Tmin mensuelles, latitude, sable, argile, densité, matière organique, biomasse des feuilles et de la litière. Aujourd'hui, feuilles, litière et matière organique viennent encore d'ORCHIDEE-Hg (fonction `make_site`).
