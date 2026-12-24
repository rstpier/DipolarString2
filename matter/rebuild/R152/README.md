# R152 — pièces du calcul du front auto-formé

Entrée du registre : `matter/redraw/BASE.md`, R152. Script de contrôle sans bibliothèque externe :
`matter/rebuild/ds_self_formed_front.py`.

| pièce | contenu | empreinte SHA-256, heure UTC notée pendant le travail |
|---|---|---|
| `CRITERE.md` | critère gelé, écrit avant tout calcul | `2bff643026fd090fdea440b80afa2cf481c9f35ad5acbbf31f4a9f1e26cf6cc6`, 22 décembre 2026, 14:30 |
| `ADDITIF_v1.md` | additif version 1, relu par huit relecteurs puis scellé ; protocole clos par « pas d'issue » | `9f9ca00757ac345376bb365546f52f87d62512a3883ddc66fa8460acf2590138`, 24 décembre, 19:35 |
| `ADDITIF_v2.md` | additif version 2 (section 14 : ce qui change) | `cbd939886036912155bc9a476cb3ab0766b40e5fcede8e4b3d85e21f6c3bcafc`, 24 décembre, 20:02 |
| `PRECISIONS_v2.md` | sept précisions fixées avant l'étape 2 | `f4bc74bf3160ca415c45e00fdde8b47dfc7cfd9f74999eb01b72e15fcbb07406`, 24 décembre, 20:23 |
| `code/` | code de référence scellé avant les tirs avec sonde (demande numpy) | archive du code des deux équipes : `d554f343a6f619290bc1bfb201cfc3b29cfe6d86dc7c21a10282925a6960ddbc`, 24 décembre, 21:10 |
| `etape1_sortie.txt`, `etape2_sortie.txt` | contrôles et témoin positif ; impulsions seules des 40 configurations | |
| `etape4_unites.json`, `etape4_issues.json` | les 32 unités et les issues des grilles A et B | |
| `RESULTATS.md` | verdict de l'étape 4, recoupement des deux codes, règle refaite à la main | |
| `COMPLEMENTS.md` | compléments H1 à H4, hors issue | |

Les heures et les empreintes ont été notées pendant le travail ; le lecteur ne peut pas vérifier leur antériorité,
les pièces n'ayant pas été déposées au dossier avant le calcul. Les textes scellés sont déposés sans retouche, pour
que leurs empreintes se recalculent : ils citent des dossiers de travail (`relecture/`, `theorie/`, `calcul/`,
`ref/`) et un fichier `horodatage.txt` qui ne sont pas au dossier. Ne sont pas déposés non plus : le second code
(recoupement), les enregistrements bruts des 2 320 tirs de l'étape 4 et des 3 456 tirs des compléments, les rapports
des relecteurs et des trois vérifications adverses.
