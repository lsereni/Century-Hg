# Bilan d'eau de CENTURY, sans ORCHIDEE

Demandé par Laura le 25/12/2026. Ce bilan est une option de `century_hg.R`, pour les deux structures de sol. L'eau d'ORCHIDEE-Hg reste l'option par défaut.

    Rscript century_hg.R                                       eau d'ORCHIDEE-Hg, résultats dans results/1_layer/
    Rscript century_hg.R run water=century                     eau de CENTURY, résultats dans results/1_layer_century_water/
    Rscript century_hg.R run structure=11_layers water=century  idem avec 11 couches, résultats dans results/11_layers_century_water/
    Rscript century_hg.R test water=century                    tests de conservation avec l'eau de CENTURY

Sans terminal : changer `water_source` en haut du fichier. Le programme a alors besoin de `water/century_water.R`.
Avec l'eau de CENTURY, le lessivage 4 (1 couche) utilise un β par végétation, car le β par maille vient d'ORCHIDEE-Hg.

| Fichier | Contenu |
|---|---|
| `century_water.R` | bilan d'eau mensuel de CENTURY 4.5, fonction `century_water()`, et comparaison aux 53 mailles d'ORCHIDEE-Hg (10 s, crée `water/results/`) |
| `data/temperature_range_by_cell.csv` | Tmax - Tmin mensuels, NOAA nClimGrid, provisoire ; lu aussi sans cette option quand `cell_set` vaut "usa" |
| `data/leaf_by_cell.csv` | C des feuilles et de la litière de surface d'ORCHIDEE-Hg, utilisé par l'option (53 mailles, plus 43 N 81 O des sites) ; cycle saisonnier des feuilles = celui du LAI moyen de la maille (hypothèse) |

Entrées pour un nouveau site : pluie, température et Tmax - Tmin mensuelles, latitude, sable, argile, densité, matière organique, biomasse des feuilles et de la litière. Aujourd'hui, feuilles, litière et matière organique viennent encore d'ORCHIDEE-Hg (fonction `make_site`).
