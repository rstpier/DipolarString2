# Étape 4 : verdict des tirs avec sonde sur la ligne à échelon

24 décembre 2026. Dossier : `calcul/verdict/`.
Textes de référence : critère gelé (empreinte 2bff6430…6cc6), complément version 2 (cbd93988…cafc), sept précisions.
Code scellé : archive `scellement_etape3.tar`, empreinte d554f343…ddbc, inscrite dans `horodatage.txt` avant les tirs
(empreinte recalculée ici : identique). Aucun réglage après coup ; aucun fichier des équipes ni des textes modifié.

## En tête

**Issue A : CONDITIONNEL, faute de lisibilité.** Aucune des 16 unités n'a trois fréquences lisibles.

**Issue B : CONDITIONNEL.** Pour 12 unités sur 16, ce qui manque est la lisibilité. Pour les 4 autres (trois
fréquences lisibles, toutes à l'échelon 4/9), ce qui manque est une lecture tolérée valide : elle est « au bord »
de sa plage (c_b′ = 1,02 c_b⁰) et, par la section 14 du complément, ne tient ni ne manque aucune condition.

**La réponse à la question posée se lit sur l'issue B : CONDITIONNEL.** Le calcul ne dit ni oui ni non.

- Les deux codes (S1, référence ; S3, recoupement) rendent **les mêmes issues**, les mêmes catégories pour les
  32 unités et les mêmes états pour les 240 cas. La règle refaite à la main depuis les nombres par cas donne les
  mêmes issues.
- Décompte, dans chaque grille : 0 unité tenue, 0 qui manque nettement, 16 indéterminées.
- Issues partielles : quatre fois CONDITIONNEL (grille A 4/9 et 0,64 ; grille B 4/9 et 0,64).
- Règlement de l'attendu : la loi ne sort pas (pas de OUI) ; l'attendu « non » est **non tranché** ; la raison 2
  est non tranchée pour l'échelon.
- Garde-fou du témoin négatif : sans objet, il n'a pas été éprouvé.
- Aucun rejeu au pas 1/24 : la règle ne rejoue que les unités tenues ou qui manquent nettement, il n'y en a pas.
  Le contrôle 4 n'a donc été exercé sur aucune unité des grilles.

Constat rapporté tel quel, sans effet sur l'issue : dans les quatre unités à trois fréquences lisibles, les nombres
vont dans le sens du « non » (part a de 0,32 à 0,41 en lecture stricte, rapport des raies qui change d'un facteur 1,6
à 760 entre les deux phases de sonde), mais la règle écrite d'avance ne permet pas de le dire : la lecture
tolérée est au bord, et un NON demanderait que les huit unités de l'échelon manquent nettement.

## 1. Recoupement des deux codes

Scripts : `recoupe.py` (sorties `recoupe.txt`, `recoupe.json`). Lecture seule de `calcul/etape4/S1` et `S3`.

| objet comparé | nombre | plus grand écart S1–S3 | seuil | verdict |
|---|---|---|---|---|
| enregistrements de la cellule 267 | 240 fichiers, 2 320 tirs, aucun manquant | 5,5·10⁻¹³ de V₂, soit 5,5·10⁻¹⁰ de la sonde (10⁻³ V₂) | 10⁻⁹ | tenu dans les deux échelles |
| U, c_b⁰, κ, T_H, écart de U entre moitiés | 60 chacun | 3,2·10⁻¹³ | 10⁻⁶ | tenu |
| pulsations, t₀, origines, w, w_lim, k_p, v_p, γ_p, n_g, T_f, battements, c_b du cas | 180 à 400 chacun | 8,6·10⁻¹³ | 10⁻⁶ | tenu |
| raies attendues (k, Ω, γ, v, β, F) | 470 chacune | 5,0·10⁻¹² | 10⁻⁶ | tenu |
| lecture stricte : part a (cas et phases), R (cas et phases), R non corrigé, R au passage | 76 à 152 | 1,4·10⁻⁹ | 10⁻⁶ | tenu |
| lecture tolérée : c_b′/c_b⁰, objectif, part a, R | 16 à 62 | 1,7·10⁻¹⁰ | 10⁻⁶ | tenu |
| b et c des unités à trois fréquences : écart, préfacteur, T/(κ/2π), droite par l'origine | 4 par lecture | 7,3·10⁻¹⁰ | 10⁻⁶ | tenu |
| d : λ, K, K à 10⁻³ V₂ | 29 et 31 | 1,5·10⁻⁹ | 10⁻⁶ | tenu |
| contrôle 3 : λ₂ | 180 | 1,4·10⁻⁷ en relatif (1·10⁻¹¹ en absolu, sur un nombre de 9·10⁻⁵) | 10⁻⁶ | tenu |
| états des 240 cas, nombre d'échantillons, conditions a b c d, « au bord », contrôle 3 | — | aucun désaccord | — | — |
| catégories des 32 unités, mentions, issues, règlement, raison 2, témoin négatif | — | aucun désaccord | — | — |

Différences entre les deux codes, toutes expliquées, aucune sur un nombre jugé :

1. **Part à blanc** (rapportée « sans effet sur l'état », section 7.2). Là où les deux codes la donnent (76 cas),
   elle diffère jusqu'à 28 % (0,474 contre 0,657) ; S3 la donne dans 32 cas où S1 ne la donne pas. Cause lue dans
   les codes : S1 la calcule avec les fréquences de c_b du cas (`chaine.py`, ligne 246), S3 avec celles de c_b⁰
   (`chaine.py`, ligne 122). Le complément dit « le même ajustement » sans dire lequel des deux c_b : ambiguïté
   non tranchée ici ; les deux valeurs sont au rapport. Pour les quatre unités à trois fréquences lisibles :
   0,26 à 0,39 (S1).
2. **K sans restriction de bande** (rapporté « à côté », section 8 d) : écart jusqu'à 27 %. S1 garde l'estimateur
   spectral à fenêtre sin² sur tout le spectre ; S3 prend la valeur efficace brute. Le K jugé (dans la bande)
   s'accorde à 1,3·10⁻¹².
3. **Trois cas « raie basse absente » de la grille A** (m = 0,5 Qb = 100 à 0,66 ; m = 1 Qb = 200 à 0,66 ;
   m = 1,5 Qb = 100 à 0,90) : la raie basse est absente avec c_b⁰ et présente avec c_b du cas. S1 fait
   l'ajustement à quatre colonnes de la section 7.2 ; S3 ne fait pas de lecture. Cas non lisibles, sans effet.
4. **Condition d des cas non lisibles** : S1 la calcule pour les cas « fenêtre trop courte » qui ont une fenêtre
   (47 cas), S3 non. Donnée pour information ; d n'est jugée que sur trois fréquences lisibles.
5. **Raie basse sur résidu**, cas dégénérés à résistance constante : valeurs de l'ordre de 10¹⁴, accord à 3·10⁻⁸.

Choix communs aux deux codes sur un point que le complément ne fixe pas : deux cas lisibles de la grille A
(m = 0,5 Qb = 200 à 0,40 ; m = 0,75 Qb = 100 à 0,66) n'ont plus de raie basse avec c_b du cas (0,981 et 0,978 c_b⁰) ;
aucun des deux codes ne fait alors de lecture stricte à cette fréquence, et la part a stricte de l'unité est prise
sur les fréquences restantes. Sans effet sur une catégorie.

## 2. Règle de la section 9 refaite à la main

Script : `regle_main.py` (sorties `regle_main.txt`, `regle_main.json`). Il n'appelle le `regle.py` d'aucune équipe.
Il repart des nombres par cas et par phase (w, w_lim, battements, nombre d'échantillons, parts et R des deux
phases, λ, K, λ₂, c_b′/c_b⁰, κ, U, c_b⁰), une fois avec ceux de S1, une fois avec ceux de S3, et refait :
l'état de la configuration (U contre c_b⁰), l'état de chaque fréquence (portes 2,0 / 0,65 / 1,2 ; 14 échantillons),
la part a du cas (la moins favorable des deux phases), R du cas (moyenne des deux phases), la droite de ln R
contre w, T/(κ/2π), d, le contrôle 3, « au bord », la catégorie, les issues et le règlement.

- Désaccords avec les codes sur les états, les conditions, « au bord », le contrôle 3 et les catégories : **0**,
  pour les 32 unités, avec les nombres de S1 comme avec ceux de S3.
- Issues refaites : grille A CONDITIONNEL (4/9 CONDITIONNEL ; 0,64 CONDITIONNEL) ; grille B CONDITIONNEL
  (4/9 CONDITIONNEL ; 0,64 CONDITIONNEL). Égales à celles des deux codes.
- Règlement refait : la loi ne sort pas ; attendu « non » non tranché, dans les deux grilles.

Point de lecture, tranché par le texte et non ici : trois unités de la grille B (m = 1 Qb = 100 ; m = 1,5 Qb = 200 ;
m = 1,5 Qb = 100) ont, en nombres, a sous 0,50 dans les deux lectures (stricte 0,408 ; 0,325 ; 0,323 ; tolérée
0,462 ; 0,477 ; 0,377). La section 14 dit qu'une lecture tolérée « au bord » ne manque aucune condition
nettement : ces unités sont indéterminées, et non « manque nettement ». Sans cette phrase elles seraient à rejouer
au pas 1/24 ; l'issue partielle resterait CONDITIONNEL (3 unités sur 8 au plus), l'issue B aussi.

## 3. Issues

| | grille A (critère gelé : 0,40 ; 0,66 ; 0,90) | grille B (0,3 ; 0,5 ; 0,7 de w_lim⁰) |
|---|---|---|
| issue d'ensemble | **CONDITIONNEL** | **CONDITIONNEL** |
| décompte (tenues / manquent nettement / indéterminées) | 0 / 0 / 16 | 0 / 0 / 16 |
| unités à trois fréquences lisibles | 0 sur 16 | 4 sur 16 |
| issue partielle, échelon 4/9 | CONDITIONNEL (0 / 0 / 8 ; 0 sur 8 à trois fréquences) | CONDITIONNEL (0 / 0 / 8 ; 4 sur 8) |
| issue partielle, échelon 0,64 | CONDITIONNEL (0 / 0 / 8 ; aucune fréquence lisible) | CONDITIONNEL (0 / 0 / 8 ; aucune fréquence lisible) |
| condition manquante | lisibilité : raie basse absente à 0,90 partout, à 0,66 dans 12 unités sur 16 ; fenêtre trop courte à l'échelon 0,64 | lisibilité (12 unités) ; lecture tolérée au bord (4 unités) |
| la loi sort | non | non |
| attendu « non » | non tranché | non tranché |

États des 120 cas par grille : A, 11 lisibles, 9 « fenêtre trop courte », 70 « raie basse absente », 30 en
« bord non mesuré » ; B, 20 lisibles, 70 « fenêtre trop courte », 30 en « bord non mesuré ». Les dix configurations
« bord non mesuré » sont toutes à résistance constante, hors des seize unités.

### Règlement de l'attendu et du pari (section 4)

- **Pari d'une chance sur cinq que la loi sorte** : l'événement visé (issue B OUI sans mention) ne s'est pas
  produit. Le pari n'est pas gagné ; il n'est pas pour autant montré que la loi ne sort pas.
- **Attendu « non »** : non tranché, l'issue partielle de l'échelon 4/9 de la grille B étant CONDITIONNEL et non
  NON. Même règlement pour la grille A.
- **Raison 2** (réseau de Toda) : confirmée pour le soliton isolé par le contrôle 5b, tenu de peu (écart
  d'amplitude 0,884 % pour 1 %) ; pour l'échelon, non tranchée aux quatre couples (échelon, Qb), aucune unité
  n'étant tenue.
- **Raisons 1 et 3** : le calcul ne les règle pas ; nombres en section 6.

### Mentions

- Mentions d'un OUI : sans objet, aucun OUI. Les nombres qui les auraient fondées sont au tableau : niveau de la
  loi non tenu dans les quatre unités à trois fréquences ; raie basse sous le résidu à toutes leurs fréquences
  (0,000 à 0,49) ; part avec translation au dénominateur de 0,03 à 0,40 ; témoin négatif non éprouvé.
- Mention d'un NON (« bord qui dérive ») : sans objet, aucune unité ne manque nettement. L'écart de U entre les
  deux moitiés de la ligne dépasse pourtant 0,1 % dans les seize unités : −1,65 à −2,24 % (échelon 4/9),
  −1,09 à −1,62 % (échelon 0,64).

### Garde-fous

- Contrôles 1, 2, 5a, 5b, témoin positif (a, b, c, deux lectures, trois niveaux), contrôles 3 et 4 du témoin :
  tenus, refaits avec le code scellé avant l'étape 4 (détail au scellement). Le contrôle 5b est tenu de peu.
  Le contrôle 3 n'éprouve rien sur le témoin positif (ligne linéaire). Il y a donc une issue.
- **Témoin négatif** (m = 1 sans pertes, fréquences de la grille B) : 0 fréquence lisible sur 3 à chaque échelon,
  toutes « fenêtre trop courte ». Battements haute-basse / haute-porteuse / porteuse-basse, pour des minimums
  2,0 / 0,65 / 1,2 : échelon 4/9, 1,00/0,45/0,56 ; 1,36/0,55/0,80 ; 1,40/0,51/0,89 (c_b⁰/U = 1,104) ; échelon
  0,64, 0,42/0,19/0,23 ; 0,56/0,23/0,33 ; 0,57/0,21/0,36 (c_b⁰/U = 1,063). Le témoin est sans pouvoir : le
  garde-fou est « sans objet », **il n'a pas été éprouvé**. Tout OUI aurait porté « non éprouvé par le témoin
  négatif ».
- Contrôle 3 des cas : tenu partout où il a un objet ; plus grand λ₂ 1,4·10⁻³ sur les unités réalistes,
  3,0·10⁻³ sur l'ensemble des 240 cas (seuil 10⁻²).
- Contrôle 4 des cas : non exercé (aucun rejeu). U, κ et la part a au pas 1/24 ne sont rapportés pour aucune
  unité par cette étape ; l'étape 2 donne U et κ de l'impulsion seule aux deux pas (U à 3·10⁻⁵ près, κ à 0,4 %).
- Stabilité : 2 320 tirs par code, tous stables, aucun hors domaine.

## 4. Les seize unités de chaque grille

Nombres de S1 (S3 égal à 10⁻⁹ près). Toutes les unités ont un bord et un horizon. L lisible ; FTC fenêtre trop
courte ; RBA raie basse absente. T tenue ; nt non tenue ; MN manque nettement ; n.e. non évaluable. La part est la
plus petite sur les fréquences lisibles et les deux phases. Les conditions de la lecture tolérée sont données en
nombres même quand elle est au bord ; au bord, elles ne comptent pas (ni tenues, ni manquées).

### Grille A

| unité (m ; échelon ; Qb) | état | fréquences (états) | lisibles | c_b′/c_b⁰ | a stricte (part min) | a tolérée (part min) | b stricte (écart) | b tolérée (écart) | c stricte T/(κ/2π) | c tolérée T/(κ/2π) | d stricte | d tolérée | contrôle 3 (λ₂ max) | contrôle 4 | catégorie | ce qui manque |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,5 ; 4/9 ; 200 | bord et horizon | L ; RBA ; RBA | 1 | 1,01604 | nt | nt (0,737) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,2e-03) | non exercé (pas de rejeu) | indéterminée | lisibilité (1 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,5 ; 4/9 ; 100 | bord et horizon | L ; RBA ; RBA | 1 | 1,02000 **au bord** | nt (0,572) | nt (0,709) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (6,3e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (1 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 0,75 ; 4/9 ; 200 | bord et horizon | L ; RBA ; RBA | 1 | 1,02000 **au bord** | nt (0,629) | nt (0,683) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (5,7e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (1 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 0,75 ; 4/9 ; 100 | bord et horizon | L ; L ; RBA | 2 | 1,02000 **au bord** | MN (0,478) | nt (0,680) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (3,5e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 1 ; 4/9 ; 200 | bord et horizon | L ; RBA ; RBA | 1 | 1,02000 **au bord** | nt (0,652) | nt (0,634) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (4,2e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (1 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 1 ; 4/9 ; 100 | bord et horizon | L ; L ; RBA | 2 | 1,02000 **au bord** | MN (0,394) | nt (0,582) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (2,1e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 1,5 ; 4/9 ; 200 | bord et horizon | L ; FTC ; RBA | 1 | 1,02000 **au bord** | MN (0,421) | nt (0,662) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (3,3e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (1 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 1,5 ; 4/9 ; 100 | bord et horizon | L ; L ; RBA | 2 | 1,02000 **au bord** | MN (0,382) | nt (0,583) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,8e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 0,5 ; 0,64 ; 200 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (8,8e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,5 ; 0,64 ; 100 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (9,8e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,75 ; 0,64 ; 200 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,0e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,75 ; 0,64 ; 100 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (6,3e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1 ; 0,64 ; 200 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (8,7e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1 ; 0,64 ; 100 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (5,0e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1,5 ; 0,64 ; 200 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (8,5e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1,5 ; 0,64 ; 100 | bord et horizon | FTC ; RBA ; RBA | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (3,9e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |

### Grille B

| unité (m ; échelon ; Qb) | état | fréquences (états) | lisibles | c_b′/c_b⁰ | a stricte (part min) | a tolérée (part min) | b stricte (écart) | b tolérée (écart) | c stricte T/(κ/2π) | c tolérée T/(κ/2π) | d stricte | d tolérée | contrôle 3 (λ₂ max) | contrôle 4 | catégorie | ce qui manque |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,5 ; 4/9 ; 200 | bord et horizon | FTC ; L ; L | 2 | 1,01866 | MN (0,497) | nt (0,773) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,4e-03) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,5 ; 4/9 ; 100 | bord et horizon | FTC ; L ; L | 2 | 1,02000 **au bord** | nt (0,530) | nt (0,700) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (7,8e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 0,75 ; 4/9 ; 200 | bord et horizon | FTC ; L ; L | 2 | 1,02000 **au bord** | MN (0,414) | nt (0,678) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (5,8e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 0,75 ; 4/9 ; 100 | bord et horizon | L ; L ; L | 3 | 1,02000 **au bord** | MN (0,379) | nt (0,568) | nt (19,3%) | MN (57,3%) | nt (0,213) | nt (1,921) | T (λ 0,0134 ; K 112) | T (λ 0,0134 ; K 179) | tenu (4,1e-04) | non exercé (pas de rejeu) | indéterminée | lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) ; b : manque nettement en lecture tolérée (au bord, sans valeur) ; c : non tenue en lecture tolérée (au bord, sans valeur) ; d : tenue en lecture tolérée (au bord, sans valeur) |
| 1 ; 4/9 ; 200 | bord et horizon | FTC ; L ; L | 2 | 1,02000 **au bord** | MN (0,410) | nt (0,553) | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (5,1e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (2 fréquence(s) lisible(s) sur 3) ; lecture tolérée au bord ; a : non tenue en lecture tolérée (au bord, sans valeur) |
| 1 ; 4/9 ; 100 | bord et horizon | L ; L ; L | 3 | 1,02000 **au bord** | MN (0,408) | MN (0,462) | MN (115,4%) | MN (34,6%) | nt (0,283) | nt (0,401) | T (λ 0,0101 ; K 124) | T (λ 0,0101 ; K 195) | tenu (3,1e-04) | non exercé (pas de rejeu) | indéterminée | lecture tolérée au bord ; a : manque nettement en lecture tolérée (au bord, sans valeur) ; b : manque nettement en lecture tolérée (au bord, sans valeur) ; c : non tenue en lecture tolérée (au bord, sans valeur) ; d : tenue en lecture tolérée (au bord, sans valeur) |
| 1,5 ; 4/9 ; 200 | bord et horizon | L ; L ; L | 3 | 1,02000 **au bord** | MN (0,325) | MN (0,477) | T (0,7%) | nt (25,1%) | nt (0,175) | nt (0,533) | T (λ 0,0100 ; K 72) | T (λ 0,0100 ; K 134) | tenu (3,1e-04) | non exercé (pas de rejeu) | indéterminée | lecture tolérée au bord ; a : manque nettement en lecture tolérée (au bord, sans valeur) ; b : non tenue en lecture tolérée (au bord, sans valeur) ; c : non tenue en lecture tolérée (au bord, sans valeur) ; d : tenue en lecture tolérée (au bord, sans valeur) |
| 1,5 ; 4/9 ; 100 | bord et horizon | L ; L ; L | 3 | 1,02000 **au bord** | MN (0,323) | MN (0,377) | MN (66,6%) | T (10,4%) | nt (0,240) | T (1,123) | T (λ 0,0065 ; K 142) | T (λ 0,0065 ; K 205) | tenu (2,0e-04) | non exercé (pas de rejeu) | indéterminée | lecture tolérée au bord ; a : manque nettement en lecture tolérée (au bord, sans valeur) ; b : tenue en lecture tolérée (au bord, sans valeur) ; c : tenue en lecture tolérée (au bord, sans valeur) ; d : tenue en lecture tolérée (au bord, sans valeur) |
| 0,5 ; 0,64 ; 200 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (2,3e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,5 ; 0,64 ; 100 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (2,0e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,75 ; 0,64 ; 200 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,8e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 0,75 ; 0,64 ; 100 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,1e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1 ; 0,64 ; 200 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (1,6e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1 ; 0,64 ; 100 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (8,5e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1,5 ; 0,64 ; 200 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (2,0e-04) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |
| 1,5 ; 0,64 ; 100 | bord et horizon | FTC ; FTC ; FTC | 0 | — | nt | pas de lecture | n.e. | n.e. | n.e. | n.e. | n.e. | n.e. | tenu (6,8e-05) | non exercé (pas de rejeu) | indéterminée | lisibilité (0 fréquence(s) lisible(s) sur 3) ; a : non tenue en lecture tolérée |

Les quatre unités à trois fréquences lisibles (grille B, échelon 4/9), en détail :

| unité | κ/2π | loi attendue exp(−2πw/κ) aux trois fréquences | R stricte (moyenne des phases) | R stricte, phase sin / cos, première fréquence | R tolérée (au bord) | préfacteur stricte / tolérée | part à blanc |
|---|---|---|---|---|---|---|---|
| m = 0,75 ; Qb = 100 | 0,0499 | 0,350 ; 0,174 ; 0,087 | 4,40 ; 0,216 ; 0,0062 | 0,188 / 8,61 | 0,301 ; 0,412 ; 0,145 | 659 / 0,65 | 0,27 à 0,38 |
| m = 1 ; Qb = 100 | 0,0485 | 0,326 ; 0,155 ; 0,073 | 0,932 ; 0,211 ; 0,0048 | 1,29 / 0,571 | 5,39 ; 0,442 ; 0,130 | 71 / 71 | 0,26 à 0,37 |
| m = 1,5 ; Qb = 200 | 0,0635 | 0,450 ; 0,264 ; 0,155 | 3,19 ; 0,154 ; 0,0073 | 0,080 / 6,31 | 1,44 ; 0,344 ; 0,195 | 307 / 5,6 | 0,27 à 0,39 |
| m = 1,5 ; Qb = 100 | 0,0465 | 0,299 ; 0,134 ; 0,060 | 4,57 ; 0,343 ; 0,0056 | 9,06 / 0,081 | 0,580 ; 0,329 ; 0,138 | 907 / 1,8 | 0,26 à 0,37 |

Lecture de ce tableau, sans effet sur l'issue. Le rapport des deux raies dépend de la phase de la sonde d'un
facteur 1,6 à 760 (douze cas, deux lectures), alors que la moyenne des deux phases ramenait cet effet sous 0,7 % sur un front net.
La part a stricte (0,32 à 0,41) est au niveau de ce qu'un signal étranger obtiendrait (part à blanc 0,26 à 0,39).
L'unité m = 1,5 Qb = 200 tient b en lecture stricte (écart 0,7 %) avec une température de 0,175 fois κ/2π et un
préfacteur de 307 : c'est le cas, écrit d'avance en section 9, d'une droite qui juge la forme et non le niveau.
L'unité m = 1,5 Qb = 100 a, au bord, b, c et d tenues en nombres (10,4 % ; 1,123 ; K 205) et a à 0,377 : la
lecture étant au bord, rien de cela ne compte.

## 5. Les deux annonces de la section 4

| annonce, écrite avant le calcul | mesuré | constat |
|---|---|---|
| Échelon 0,64 : 0,9 à 1,5 battement entre les deux raies, sous le minimum de 2,0 ; fréquences « fenêtre trop courte » ; huit unités ni tenues ni manquées | 0,71 à 1,32 battement (unités réalistes) ; 24 cas sur 24 « fenêtre trop courte » ; huit unités indéterminées | confirmée ; battements un peu sous l'annonce |
| Échelon 4/9 sur le fil : la plupart des unités perdent leur première fréquence ; 0 à 2 unités sur 16 à trois fréquences lisibles ; issue B CONDITIONNEL, la condition manquante étant la lisibilité | 4 unités sur 8 perdent leur première fréquence (1,77 et 0,99 ; 1,19 ; 1,99 et 1,12 ; 1,19 battement pour 2,0 et 1,2) ; **4 unités sur 16** à trois fréquences lisibles ; issue B CONDITIONNEL | issue annoncée confirmée ; nombre d'unités lisibles au-dessus de l'annonce (4 pour 0 à 2) ; pour ces 4 la condition manquante n'est pas la lisibilité mais la lecture tolérée au bord |
| Grille A : ne peut pas rendre OUI si la vitesse confirme la vitesse de saut ; raie basse jamais aux trois fréquences, nulle part à 0,90 | raie basse présente (w < w_lim) dans 20 couples (unité, fréquence) sur 48, jamais à 0,90, jamais aux trois fréquences ; 0 unité à trois fréquences lisibles | confirmée. À 0,66 la raie basse manque aussi pour m = 0,75 et m = 1 à Qb = 200, que la table nominale donnait présentes : le bord mesuré va moins vite que U_saut, la bande se resserre |
| Témoin négatif : fréquences plutôt « fenêtre trop courte » ; c_b⁰/U attendu près de 1,08 et 1,05 (exigé 1,17 à 1,18) | c_b⁰/U = 1,104 et 1,063 ; 0 fréquence lisible | confirmée : témoin sans pouvoir |

## 6. Nombres mesurés contre les attendus de la section 11

Mesures de l'impulsion seule, pas 1/12, table de l'étape 2 de S1 (S3 égal à 10⁻¹¹ près).

| attendu, estimé avant le calcul | mesuré | constat |
|---|---|---|
| Vitesse du bord égale à U_saut à mieux que 1 % quand le bord est stationnaire | racine Qb = 200 : U/U_saut = 0,986 à 0,987 (4/9), 0,991 à 0,992 (0,64) ; racine Qb = 100 : 0,951 à 0,957 (4/9), 0,967 à 0,970 (0,64) | à moins de 1 % seulement pour l'échelon 0,64 à Qb = 200 ; 1,3 à 4,9 % dessous ailleurs. Le bord n'est pas stationnaire (ligne suivante) : la condition de l'attendu n'est pas remplie |
| Sans pertes : tête à 1,315 (4/9) et 1,162 (0,64) | U = 1,309 à 1,326 (4/9) ; 1,156 à 1,159 (0,64) ; U/U_saut = 1,040 à 1,064 et 1,024 à 1,032 | proche : écart de −0,5 à +0,9 % (4/9), −0,3 à −0,5 % (0,64) |
| Sans pertes : premier pic de 2,1 à 2,5 V₂ | plus haute tension du tir : 2,44 à 2,70 V₂ (4/9), 2,25 à 2,34 V₂ (0,64) ; à la cellule 267 : 2,26 à 2,43 et 2,13 à 2,19 V₂ | dans la plage à la cellule 267 ; au-dessus sur la ligne entière pour m = 0,75 ; 1 ; 1,5 à l'échelon 4/9 (2,51 ; 2,57 ; 2,70) |
| Racine : bord abaissé de 20 à 22 % (Qb = 200) et de 35 à 38 % (Qb = 100) à la cellule 267 | palier moyen des 60 unités après le bord : 0,864 à 0,882 V₂ (Qb = 200), 0,816 à 0,823 V₂ (Qb = 100), soit 12 à 14 % et 18 % ; premier maximum à la cellule 267 : 1,32 à 1,41 V₂ et 0,98 à 1,09 V₂ | abaissement mesuré sur le palier nettement plus faible que l'attendu. L'attendu ne disait pas sur quelle grandeur lire l'abaissement : choix littéral, le palier de la section 6 |
| Racine : vitesse dérivant de 0,4 à 1,1 % | écart de U entre cellules 64–165 et 166–267 : −1,65 à −2,24 % (4/9), −1,09 à −1,62 % (0,64) | dérive plus forte que l'attendu, jusqu'à deux fois. La lecture tolérée ne couvre pas une dérive de U (section 7.4 : 1 % déphase la raie basse de 5 radians) |
| Fond de 200 à 600 fois les raies avec la sonde à 10⁻³ V₂ | K à 10⁻³ V₂ sur les cas lisibles des unités : 346 à 2 046 (grille B), 548 à 3 981 (grille A) | bas de plage conforme, haut de plage 3 à 7 fois au-dessus |
| Sonde à 1 % de l'échelon : réponse peut-être plus proportionnelle, d pourrait manquer | λ au plus 0,013 (seuil 0,05) et K jugé de 34 à 205 (seuil 300) dans les quatre unités à trois fréquences | crainte non confirmée : d tenue en nombres |
| Résistance constante : bord à 21 à 35 % de V₂ (Qb = 200) ou 4 à 11 % (Qb = 100) à la cellule 267 | Qb = 200 : palier 0,28 à 0,30 V₂ (4/9, deux lois mesurées), 0,37 à 0,39 V₂ (0,64) ; tension finale à la cellule 267 pour Qb = 100 : 0,23 à 0,27 V₂ (4/9), 0,31 à 0,33 V₂ (0,64) ; dix configurations « bord non mesuré » | Qb = 200 dans la plage ou juste au-dessus ; Qb = 100 au-dessus de l'attendu |
| Frottement interne : premier pic 1,54 à 1,67 V₂ ; 6 à 8 et 3 à 4 retours ; T_H 0,064 à 0,069 et 0,025 à 0,026 | non calculé à cette étape (complément H1) | — ; pour mémoire, en racine : 9 à 11 passages (Qb = 200) et 3 (Qb = 100) à l'échelon 4/9, T_H = 0,047 à 0,064 (4/9) et 0,016 à 0,024 (0,64) |
| Troisième raison : rapport lu proche de 1, température sans lien avec κ ; terme de translation dans la demi-différence | R tolérée de 0,13 à 5,4, T/(κ/2π) de 0,18 à 1,92 selon l'unité et la lecture ; part avec translation au dénominateur de 0,03 à 0,40 | compatible, non établi : aucune lecture n'est valide au sens de la règle |

Raison 1 du critère (train d'oscillations, passages répétés par le niveau d'horizon) : 9 à 11 passages jusqu'à la
fin du tir pour Qb = 200 à l'échelon 4/9, 3 pour Qb = 100 ; 5 à 7 et 1 à l'échelon 0,64 ; 65 à 117 sans pertes (4/9), 27 à 35 (0,64).
Le fait attendu est là ; son effet sur la lecture n'est pas isolé par cette étape.

## 7. Ce que le calcul ne dit pas

- Il ne dit pas que la loi ne sort pas : aucune unité ne « manque nettement » au sens de la règle. Il ne dit pas
  non plus qu'elle sort.
- Il ne dit rien de l'échelon 0,64 : aucune fréquence lisible sur 400 cellules.
- Il ne dit pas si la lecture distingue deux raies converties d'une seule onde dans une zone d'oscillations : le
  témoin négatif n'a pas été éprouvé.
- Il ne dit pas si les quatre lectures au bord viennent d'un milieu mal estimé, de la dérive du bord (1,1 à 2,2 %,
  que la lecture tolérée ne couvre pas) ou de l'absence des raies. Les compléments H3 (front imposé apparié) et
  H4 (ligne de 1 200 cellules), hors issue, sont faits pour cela ; ils ne sont pas faits à cette étape.
- Convergence en pas de temps des cas des grilles : non éprouvée (aucun rejeu au pas 1/24).
- Limites de la section 13, inchangées : ligne non allongée et point de lecture non déplacé dans les grilles ; pas
  de tirage de pièces à tolérance ; pas de résistance en continu des bobines ; pas de pertes propres aux diodes ;
  pas de gigue entre les deux impulsions d'une paire ; pas de charge de la prise ; aucun composant réel choisi.
- Le calcul ne dit rien du vide ni de la CD : c'est un analogue sur une ligne électrique. La loi est connue ; un
  oui n'aurait pas été une découverte, il aurait seulement dit qu'un banc plus simple pourrait lire cette loi.

## 8. Fichiers

- `calcul/verdict/RESULTATS.md` (ce rapport)
- `calcul/verdict/recoupe.py`, `recoupe.txt`, `recoupe.json`
- `calcul/verdict/regle_main.py`, `regle_main.txt`, `regle_main.json`, `tableaux.md`
- Sources lues : `calcul/etape4/S1/` et `S3/` (cas, unités, issues, enregistrements) ; `calcul/S1/etape2_table.json`.
