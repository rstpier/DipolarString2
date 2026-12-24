# Compléments H1 à H4 : recoupement des deux équipes

24 décembre 2026. Dossier : `calcul/complements/commun/`.
Textes de référence : critère gelé, complément version 2 (sections 9, 10.4, 11, 13), sept précisions. Codes scellés
`calcul/S1` et `calcul/S3` non touchés (empreintes des sources identiques avant et après ce recoupement) ; les
dossiers des équipes (`complements/S1`, `complements/S3`, `complements/sorties`) sont lus, jamais écrits.

**Ces compléments sont hors issue. Ils ne changent aucune issue : le verdict de l'étape 4 reste CONDITIONNEL. La loi
est connue ; rien ici n'est une découverte, ni sur le vide ni sur la CD : c'est un analogue sur une ligne électrique.**

## En tête

- **Les deux équipes s'accordent** : 2 796 tirs communs comparés (plus 576 pour l'exploration H3L), 0 désaccord d'état, de condition, de
  catégorie ou d'issue sur 72 configurations. Lectures égales à 4,7·10⁻⁸ près (seuil 10⁻⁶), sauf un λ₂ à 1,1·10⁻⁶
  (écart absolu de 6,5·10⁻¹¹ sur un nombre de 5,8·10⁻⁵, jugé contre 0,01). Enregistrements
  égaux à 2,1·10⁻¹¹ de V₂ au pire (seuil 10⁻⁹) ; rapporté à la sonde du tir, l'écart atteint 2,1·10⁻⁹ dans 23 tirs
  sur 660 du frottement interne de H4, et il est expliqué (section 1). Aucune faute dans l'un ou l'autre code ; aucun
  cas litigieux à refaire.
- **La règle de la section 9 refaite à la main sur H4** redonne les mêmes catégories et les mêmes issues, avec les
  nombres de S1 comme avec ceux de S3 : 0 désaccord.
- **H4, la ligne trois fois plus longue lève-t-elle le manque de lisibilité ? Oui.** 96 cas lisibles sur 96 ;
  32 unités sur 32 à trois fréquences lisibles, aux deux échelons (sur 400 cellules : 4 sur 16, aucune à l'échelon
  0,64). Plus petite marge sur les portes de lisibilité : facteur 2,66 (échelon 4/9) et 1,17 (échelon 0,64).
- **H4, la loi y est-elle tenue, manquée, ou la lecture reste-t-elle « au bord » ? Elle reste « au bord ».**
  Issue H4 (hors verdict) : **CONDITIONNEL**. Les 16 unités réalistes (racine) : 0 tenue, 0 qui manque nettement,
  16 indéterminées (0/0/8 à chaque échelon). La lecture tolérée est au bord de sa plage dans les 16
  (c_b′ = 1,02000 c_b⁰) : par la section 14 elle ne tient ni ne manque rien. La loi n'est donc ni tenue ni
  manquée au sens de la règle. Les nombres ne vont pas vers la tenue : part a stricte de 0,118 à 0,386, sous 0,50
  dans les 16 unités.
- **H4, frottement interne (16 unités, pour information)** : 0 tenue, 6 qui manquent nettement, 10 indéterminées ;
  aucune lecture au bord (c_b′/c_b⁰ de 1,0056 à 1,0193) ; aucune unité ne tient c : T/(κ/2π) toléré de 0,274 à 0,656.
- **H3, le front imposé apparié est-il lu correctement par la même chaîne ? Oui, sur 400 cellules, là où la question
  peut être posée** (les quatre unités à trois fréquences lisibles, échelon 4/9). Le front tient a (part 0,965 à
  0,995) et b (écart 1,9 à 6,9 %) dans les deux lectures, et c en lecture stricte : T/(κ/2π) = 0,856 à 0,957. En
  lecture tolérée, 0,848 à 0,928 : c tenue pour trois, manquée de peu pour un (0,848 pour un plancher de 0,85). Les
  unités, elles, lisent 0,175 à 0,283 (stricte) avec une part a de 0,32 à 0,41. **Sur ces quatre unités, c'est le
  bord formé par l'impulsion, non la lecture, qui est en cause.** Pour les douze autres, rien n'est évaluable, ni
  pour l'unité ni pour son front.
- **Réserve, tirée d'une exploration non déclarée** (faite par S3 après lecture de H4, refaite ici avec le code de
  S1 : mêmes nombres) : sur la ligne de 1 200 cellules, le front imposé apparié est lu à Qb = 200 (T/(κ/2π) = 0,79
  à 0,97) mais **n'est plus lu à Qb = 100** (part a de 0,03 à 0,29). Pour les 8 unités en racine Qb = 100 de H4,
  c'est donc la lecture elle-même qui est en cause, et non le bord.
- **H1** (frottement interne, 400 cellules) : 2 unités sur 16 à trois fréquences lisibles ; 0 tenue, 1 qui manque
  nettement, 15 indéterminées. **H2** (bord sans oscillation) : un seul passage par le niveau d'horizon dans les
  8 configurations, comme attendu ; à l'échelon 4/9, a et b tenues, c non tenue (T/(κ/2π) = 0,527 à 0,590) ;
  0 tenue, 0 qui manque nettement, 8 indéterminées.
- **Aucune unité à bord auto-formé n'est tenue, dans aucun complément.**

## 1. Recoupement des deux équipes

Scripts : `recoupe.py` (sorties `recoupe.txt`, `recoupe.json`), `recoupe_tirs_detail.py`
(`recoupe_tirs_detail.txt`). S1 : `complements/S1/H*/` ; S3 : `complements/sorties/H*/`.

| complément | fichiers de tirs communs | tirs comparés | écart max, en V₂ | écart max, en sonde du tir | configurations (pas 1/12 ; 1/24) | cas | écart max des lectures | désaccords d'état ou de condition |
|---|---|---|---|---|---|---|---|---|
| H4 | 117 | 1 236 | 2,1·10⁻¹¹ | 2,1·10⁻⁹ | 32 ; 7 | 117 | 4,5·10⁻⁸ ; λ₂ : 1,1·10⁻⁶ | 0 |
| H3 | 57 | 684 | 4,2·10⁻¹⁴ | 4,2·10⁻¹² | 16 ; 3 | 57 | 3,4·10⁻¹² | 0 |
| H1 | 51 | 588 | 4,1·10⁻¹² | 4,1·10⁻¹⁰ | 16 ; 1 | 51 | 3,3·10⁻⁸ | 0 |
| H2 | 24 | 288 | 2,2·10⁻¹² | 2,2·10⁻¹⁰ | 8 ; 0 | 24 | 4,7·10⁻⁸ | 0 |

« Écart max des lectures » : plus grand écart relatif sur U, c_b⁰, κ, pulsations, fenêtres, battements, raies
attendues, parts a, rapports R par phase, c_b′/c_b⁰, écart b, T/(κ/2π), λ, K, λ₂. Seul nombre au-dessus de 10⁻⁶ :
le λ₂ d'un cas de H4 sur 96 (m = 0,5, 0,64, racine Qb = 100, troisième fréquence : 5,84216·10⁻⁵ contre
5,84217·10⁻⁵). λ₂ est la différence de deux signaux presque égaux : l'écart des enregistrements y pèse 1/λ₂ fois
plus. Le contrôle 3 qu'il fonde (λ₂ ≤ 0,01) est tenu des deux côtés. Mesures sur l'impulsion seule (U/U_saut, U par moitié, κ extrêmes, palier, premier maximum, comptes de
passages, U et κ au pas 1/24) : égales à 2·10⁻¹² près, comptes de passages identiques (`regle_main.txt`).

Catégories des 72 configurations, décomptes et issues : identiques dans les deux équipes.

Différences relevées, toutes expliquées par lecture des codes ; aucune ne touche un nombre jugé, aucune n'est une
faute :

1. **Enregistrements du frottement interne, écart proportionnel à la sonde.** En racine de la fréquence, l'écart est
   de 6·10⁻¹⁰ de la sonde au plus. En frottement interne il est de 1,2 à 2,1·10⁻⁹ (H4), 4·10⁻¹⁰ (H1), 2·10⁻¹⁰ (H2),
   le même à s = 1, 2 et 10 une fois rapporté à la sonde du tir : 23 tirs sur 660 de H4 dépassent 10⁻⁹. Cause : la
   pulsation de sonde diffère entre les deux codes de 4,6·10⁻¹² au plus en valeur relative (10⁻¹⁴ en racine). Les
   deux codes résolvent U k_p − ω_p = w par bissection à 10⁻¹⁵, mais évaluent k(ω) par la relation de H1 écrite à la
   lettre, z − 2 + 1/z, qui est une différence de nombres voisins quand ω Δt vaut 0,01 à 0,04 : arrondi relatif de
   10⁻¹² sur k_p, grossi par 1/(U/v_p − 1). Vérifié : l'écart sur la demi-différence avant t₀ (7,5·10⁻¹⁰) vaut
   l'écart de pulsation fois t₀ (8,3·10⁻¹⁰) ; corrélation de 0,92 entre les deux sur les 660 tirs. Les deux
   pulsations sont également valables ; les lectures qui en sortent s'accordent à 4,5·10⁻⁸.
2. **Rejeu au pas 1/24.** S1 tire les douze tirs par fréquence (sondes ±1, ±2, ±10) ; S3 ne tire que les sondes ±1
   (4 tirs). S3 n'a donc ni λ₂ ni condition d au pas 1/24 (« sans objet »). Sans effet : au pas moitié la règle ne
   demande que « manque nettement » par a ou b.
3. **H3, étendue du rejeu.** S1 rejoue les 16 fronts au pas 1/24 ; S3 seulement les 3 fronts tenus. Les 3 communs
   s'accordent.
4. **H3, condition d d'un front imposé.** S3 la calcule (K = 0, λ nul : « tenue ») ; S1 la dit « sans objet »
   (section 10.2). S3 range donc trois fronts « tenus » ; S1 ne range pas les fronts. Lue sur a, b, c seules, la
   règle refaite à la main donne les mêmes trois fronts.
5. **Part à blanc** (non jugée) : écart jusqu'à 26 %, connu depuis l'étape 4 (S1 prend les fréquences de c_b du cas,
   S3 celles de c_b⁰).
6. **Cas non lisibles** : S1 calcule la condition d des cas « fenêtre trop courte » qui ont une fenêtre, S3 non
   (39 cas de H1 et H2) ; pour une unité sans fréquence lisible, S1 n'a pas de lecture tolérée, S3 la dit « sans
   lecture ». Sans effet.
7. **Rédaction de S3**, H4 racine 4/9 : « b stricte 1,3–18,7 % (tenue) ». Les fichiers de S3 disent, comme ceux de
   S1 : tenue pour quatre unités (1,3 à 12,7 %), non tenue pour deux (15,3 et 18,7 %), manque nettement pour deux
   (55 et 146 %). Erreur de phrase, non de calcul.

## 2. Règle de la section 9 refaite à la main sur H4

Scripts : `regle_main.py` (sorties `regle_main.txt`, `regle_main.json`) et `tableaux.py` (`tableaux.md`). Il n'appelle le `regle.py`
d'aucune équipe. Il repart des nombres par cas et par phase, une fois avec ceux de S1, une fois avec ceux de S3, et
refait : l'état de la configuration (U contre c_b⁰), l'état de chaque fréquence (portes 2,0 / 0,65 / 1,2 ;
14 échantillons ; fenêtre dans l'enregistrement), la part a (la moins favorable des deux phases), R (moyenne des
deux phases), la droite de ln R contre w, T/(κ/2π), d, le contrôle 3, « au bord » (c_b′/c_b⁰ égal à 0,98 ou 1,02),
la catégorie au pas 1/12, la catégorie au pas 1/24 des unités rejouées, la catégorie finale et les issues.

- Désaccords avec les codes (états, conditions, « au bord », catégories) : **0**, pour H4, H1, H2 et les fronts de H3.
- Fin de fenêtre la plus tardive de H4 : t₀ + 938, pour une fin de tir à t₀ + 1 200.

| H4, groupe | tenues | manquent nettement | indéterminées | à trois fréquences lisibles | issue de la règle |
|---|---|---|---|---|---|
| **racine, les 16 unités réalistes (issue H4)** | 0 | 0 | 16 | 16 | **CONDITIONNEL** |
| racine, échelon 4/9 | 0 | 0 | 8 | 8 | CONDITIONNEL |
| racine, échelon 0,64 | 0 | 0 | 8 | 8 | CONDITIONNEL |
| frottement interne, 16 (pour information) | 0 | 6 | 10 | 16 | CONDITIONNEL |
| frottement interne, échelon 4/9 | 0 | 5 | 3 | 8 | CONDITIONNEL |
| frottement interne, échelon 0,64 | 0 | 1 | 7 | 8 | CONDITIONNEL |
| les 32 confondues | 0 | 6 | 26 | 32 | CONDITIONNEL |

Condition manquante de l'issue H4 : non plus la lisibilité, mais une lecture tolérée valide, au bord dans les
16 unités en racine. Témoin négatif non refait sur la ligne longue (il n'est pas dans la liste de H4) : sans effet,
il n'y a aucun OUI.

Abréviations des tableaux : T tenue ; nt non tenue ; MN manque nettement ; n.é. non évaluable ; s.o. sans objet ;
L lisible ; FTC fenêtre trop courte. Pour une lecture tolérée « au bord », les lettres sont celles des nombres, sans
valeur pour la règle.

Les 32 unités de H4 (nombres de S1 ; ceux de S3 s'accordent à mieux que 10⁻⁶) :

| unité (m ; échelon ; pertes Qb) | fréquences | c_b′/c_b⁰ | a stricte (part min) | a tolérée | b stricte (écart) | b tolérée | c stricte T/(κ/2π) | c tolérée | d tolérée (λ ; K) | pas 1/12 | pas 1/24 | catégorie |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,5 ; 4/9 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,315) | MN (0,279) | T (12,7 %) | MN (31,5 %) | nt (0,603) | nt (0,458) | nt (0,080 ; 187) | indéterminée | — | indéterminée |
| 0,5 ; 4/9 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,386) | MN (0,390) | T (1,3 %) | T (13,5 %) | nt (0,462) | nt (0,716) | nt (0,030 ; 1011) | indéterminée | — | indéterminée |
| 0,5 ; 4/9 ; interne 200 | L L L | 1,0193 | MN (0,356) | MN (0,314) | MN (33,0 %) | T (7,8 %) | nt (0,580) | nt (0,274) | nt (0,247 ; 44) | manque nettement (par a) | manque nettement | manque nettement |
| 0,5 ; 4/9 ; interne 100 | L L L | 1,0080 | nt (0,675) | nt (0,622) | nt (27,1 %) | nt (24,5 %) | nt (0,430) | nt (0,497) | nt (0,223 ; 22) | indéterminée | — | indéterminée |
| 0,75 ; 4/9 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,201) | MN (0,197) | nt (15,3 %) | nt (21,7 %) | nt (0,563) | nt (0,447) | nt (0,041 ; 310) | indéterminée | — | indéterminée |
| 0,75 ; 4/9 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,344) | MN (0,322) | T (9,7 %) | nt (25,3 %) | nt (0,357) | nt (0,451) | nt (0,016 ; 1838) | indéterminée | — | indéterminée |
| 0,75 ; 4/9 ; interne 200 | L L L | 1,0189 | MN (0,304) | MN (0,322) | T (9,2 %) | MN (40,2 %) | nt (0,382) | nt (0,309) | nt (0,149 ; 46) | manque nettement (par a) | manque nettement | manque nettement |
| 0,75 ; 4/9 ; interne 100 | L L L | 1,0093 | nt (0,578) | nt (0,521) | MN (34,4 %) | MN (33,7 %) | nt (0,451) | nt (0,478) | nt (0,138 ; 30) | manque nettement (par b) | manque nettement | manque nettement |
| 1 ; 4/9 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,177) | MN (0,188) | nt (18,7 %) | nt (27,2 %) | nt (0,388) | nt (0,546) | nt (0,030 ; 369) | indéterminée | — | indéterminée |
| 1 ; 4/9 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,224) | MN (0,302) | MN (55,3 %) | MN (43,6 %) | nt (0,846) | T (0,852) | nt (0,012 ; 2337) | indéterminée | — | indéterminée |
| 1 ; 4/9 ; interne 200 | L L L | 1,0174 | MN (0,332) | MN (0,346) | T (3,0 %) | nt (23,5 %) | nt (0,324) | nt (0,335) | nt (0,096 ; 46) | manque nettement (par a) | manque nettement | manque nettement |
| 1 ; 4/9 ; interne 100 | L L L | 1,0100 | nt (0,555) | nt (0,519) | MN (30,0 %) | MN (32,7 %) | nt (0,469) | nt (0,468) | nt (0,119 ; 34) | manque nettement (par b) | indéterminée | indéterminée (pas de temps non convergé) |
| 1,5 ; 4/9 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,204) | MN (0,184) | T (10,1 %) | T (3,4 %) | nt (0,457) | nt (0,704) | nt (0,024 ; 432) | indéterminée | — | indéterminée |
| 1,5 ; 4/9 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,118) | MN (0,282) | MN (146,2 %) | MN (56,3 %) | nt (1,288) | T (0,984) | nt (0,009 ; 2752) | indéterminée | — | indéterminée |
| 1,5 ; 4/9 ; interne 200 | L L L | 1,0150 | MN (0,310) | MN (0,323) | MN (59,0 %) | nt (28,8 %) | nt (0,301) | nt (0,334) | nt (0,081 ; 52) | manque nettement (par a) | manque nettement | manque nettement |
| 1,5 ; 4/9 ; interne 100 | L L L | 1,0107 | nt (0,503) | MN (0,480) | nt (23,4 %) | MN (30,6 %) | nt (0,423) | nt (0,411) | nt (0,097 ; 40) | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,343) | nt (0,644) | MN (120,9 %) | MN (49,6 %) | nt (0,226) | nt (1,345) | T (0,013 ; 131) | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,315) | MN (0,476) | nt (20,8 %) | MN (33,6 %) | nt (0,398) | nt (14,714) | nt (0,006 ; 433) | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; interne 200 | L L L | 1,0148 | MN (0,421) | nt (0,546) | MN (30,7 %) | T (4,3 %) | nt (0,235) | nt (0,386) | T (0,035 ; 56) | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; interne 100 | L L L | 1,0056 | T (0,887) | T (0,830) | MN (36,6 %) | nt (16,4 %) | nt (0,529) | nt (0,575) | T (0,032 ; 37) | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,336) | nt (0,558) | MN (48,2 %) | T (13,5 %) | nt (0,228) | nt (0,499) | T (0,009 ; 150) | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,302) | MN (0,393) | nt (23,3 %) | MN (53,7 %) | nt (0,474) | nt (4,051) | nt (0,004 ; 524) | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; interne 200 | L L L | 1,0136 | nt (0,633) | nt (0,545) | T (2,0 %) | nt (23,6 %) | nt (0,507) | nt (0,459) | T (0,024 ; 53) | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; interne 100 | L L L | 1,0059 | T (0,871) | T (0,822) | nt (18,7 %) | nt (17,5 %) | nt (0,476) | nt (0,621) | T (0,030 ; 35) | indéterminée | — | indéterminée |
| 1 ; 0,64 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,311) | nt (0,578) | nt (17,7 %) | nt (20,2 %) | nt (0,188) | nt (0,537) | T (0,008 ; 152) | indéterminée | — | indéterminée |
| 1 ; 0,64 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,294) | MN (0,367) | T (11,9 %) | MN (52,7 %) | nt (0,533) | nt (3,384) | nt (0,003 ; 578) | indéterminée | — | indéterminée |
| 1 ; 0,64 ; interne 200 | L L L | 1,0129 | MN (0,498) | MN (0,497) | MN (30,2 %) | MN (31,8 %) | nt (0,301) | nt (0,656) | T (0,021 ; 55) | manque nettement (par a et b) | manque nettement | manque nettement |
| 1 ; 0,64 ; interne 100 | L L L | 1,0062 | T (0,871) | T (0,847) | nt (27,1 %) | nt (19,6 %) | nt (0,563) | nt (0,616) | T (0,019 ; 35) | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; racine 200 | L L L | 1,0200 **au bord** | MN (0,292) | MN (0,477) | T (14,0 %) | T (14,4 %) | nt (0,156) | T (0,954) | T (0,007 ; 164) | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; racine 100 | L L L | 1,0200 **au bord** | MN (0,283) | MN (0,349) | T (0,8 %) | MN (49,1 %) | nt (0,597) | nt (3,693) | nt (0,003 ; 624) | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; interne 200 | L L L | 1,0132 | nt (0,539) | MN (0,445) | T (1,3 %) | nt (28,2 %) | nt (0,449) | nt (0,502) | T (0,016 ; 62) | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; interne 100 | L L L | 1,0060 | T (0,848) | T (0,865) | MN (31,1 %) | nt (26,9 %) | nt (0,517) | nt (0,654) | T (0,015 ; 40) | indéterminée | — | indéterminée |

Points à la limite, rapportés tels quels :

- m = 1, 4/9, frottement interne Qb = 100 : écart b strict 30,01 % au pas 1/12 (seuil 30 %), 29,85 % au pas 1/24 ;
  toléré 32,7 % puis 31,9 %. Manque nettement au pas 1/12, pas au pas 1/24 : indéterminée, « pas de temps non
  convergé ».
- m = 1, 0,64, frottement interne Qb = 200 : part a 0,498 (stricte) et 0,497 (tolérée) pour un seuil de 0,50, puis
  0,482 et 0,495 au pas 1/24 ; écart b 30,2 et 31,8 %, puis 30,9 et 31,6 %. Manque nettement aux deux pas.
- m = 0,75, 4/9, racine Qb = 200 : K strict 299,8 pour un seuil de 300 (d tenue en nombres, stricte seulement).
- Rejeu : 7 unités de H4, toutes à frottement interne ; 6 restent « manque nettement », 1 devient indéterminée. Le
  rapport R y bouge de 0,2 à 4,8 % entre les deux pas (le contrôle 4 demanderait moins de 2 % ; il n'entre pas dans
  « manque nettement »).

## 3. H4 : ligne de 1 200 cellules, lecture à la cellule 801

32 configurations : 2 échelons × 4 lois × (racine Qb 200, 100 ; frottement interne Qb 200, 100). Toutes « bord et
horizon », aux deux pas (U bouge de 4·10⁻⁵ au plus, κ de 0,5 %). Tous les tirs stables, aucun hors domaine.

Impulsion seule (pas 1/12) :

| échelon ; pertes | U/U_saut | dérive de U (2ᵉ moitié contre 1ʳᵉ) | κ/2π | premier maximum à la prise | passages par V_h | T_f | battements haute-basse |
|---|---|---|---|---|---|---|---|
| 4/9 ; racine 200 | 0,956 à 0,961 | −1,55 à −1,69 % | 0,048 à 0,052 | 1,10 à 1,13 V₂ | 7 | 110 à 240 | 6,0 à 10,1 |
| 4/9 ; racine 100 | 0,915 à 0,923 | −2,36 à −2,47 % | 0,030 à 0,039 | 0,70 à 0,75 V₂ | 1 à 3 | 121 à 235 | 6,4 à 9,6 |
| 0,64 ; racine 200 | 0,970 à 0,972 | −1,18 à −1,23 % | 0,017 à 0,018 | 1,00 à 1,03 V₂ | 3 | 63 à 115 | 2,7 à 4,2 |
| 0,64 ; racine 100 | 0,941 à 0,944 | −1,68 à −1,69 % | 0,009 à 0,011 | 0,59 à 0,62 V₂ | 1 | 65 à 112 | 2,6 à 4,0 |
| 4/9 ; interne 200 | 1,0032 | −0,54 à −0,61 % | 0,066 à 0,072 | 1,65 à 1,67 V₂ | 13 à 17 | 100 à 247 | 5,7 à 10,8 |
| 4/9 ; interne 100 | 1,0003 à 1,0004 | −0,08 à −0,10 % | 0,064 à 0,070 | 1,64 à 1,65 V₂ | 7 à 9 | 114 à 285 | 6,6 à 12,2 |
| 0,64 ; interne 200 | 1,0037 à 1,0038 | −0,52 à −0,57 % | 0,026 à 0,028 | 1,57 à 1,60 V₂ | 9 | 59 à 117 | 2,6 à 4,4 |
| 0,64 ; interne 100 | 1,0006 | −0,14 à −0,15 % | 0,025 à 0,026 | 1,54 à 1,56 V₂ | 3 à 5 | 68 à 134 | 3,0 à 5,2 |

Lecture des nombres :

- **Lisibilité levée.** Fenêtres de 100 à 285 unités (4/9) et 59 à 134 (0,64) ; l'annonce de 10.4 (124 à 319 et
  74 à 147, aux valeurs nominales) est du bon ordre.
- **Racine : le bord n'est pas stationnaire.** Il va 3 à 8,5 % sous U_saut et ralentit encore de 1,2 à 2,5 % entre
  les deux moitiés de la ligne. La section 7.4 l'annonçait : la lecture tolérée ne couvre pas une dérive de U.
- **Racine : lecture tolérée au bord dans les 16.** Cause mesurée par les deux équipes : c_b⁰ est pris sur
  60 unités de temps après le bord (durée non mise à l'échelle, choix littéral commun), alors que le milieu
  continue de monter sur des fenêtres de 60 à 240 unités : c_b du cas vaut 1,013 à 1,051 c_b⁰ (4/9) et 1,001 à
  1,013 c_b⁰ (0,64), et la recherche bute sur 1,02.
- **Racine, en nombres** (sans valeur pour la règle quand la lecture est au bord) : part a stricte 0,118 à 0,386
  (4/9) et 0,283 à 0,343 (0,64) ; tolérée 0,184 à 0,390 et 0,349 à 0,644. Écart b strict 1,3 à 146 % et 0,8 à
  121 %. T/(κ/2π) strict 0,357 à 1,288 et 0,156 à 0,597. Le rapport des raies change d'un facteur 1,5 à 237 (4/9)
  et 2,5 à 30 696 (0,64) entre les deux phases de sonde : ce n'est pas un rapport stable. d non tenue dans 12 unités
  (K jusqu'à 2 752) ; tenue en nombres pour les 4 unités Qb = 200 de l'échelon 0,64.
- **Frottement interne : bord stationnaire** (U/U_saut à 0,4 % près, dérive de −0,08 à −0,61 %), premier maximum
  1,54 à 1,67 V₂ et κ/2π de 0,064 à 0,072 et 0,025 à 0,028, proches des attendus de la section 11 (1,54 à 1,67 ;
  0,064 à 0,069 ; 0,025 à 0,026). La lecture tolérée n'y est jamais au bord, et la loi n'y est pas lue : 4/9,
  Qb = 200, part a de 0,30 à 0,36 dans les deux lectures (quatre unités manquent nettement) ; 0,64, Qb = 100, les
  plus proches : a tenue (0,822 à 0,887), d tenue, b non tenue (16,4 à 26,9 % en lecture tolérée), c non tenue
  (0,575 à 0,654). Rapport des raies entre phases : facteur 1,03 à 73.
- Contrôle 3 tenu dans les 96 cas (λ₂ au plus 9,0·10⁻³).

## 4. H3 : front imposé apparié (400 cellules, prise 267)

Un front imposé par unité réaliste de la grille B (les 16 ont un bord et un horizon) : mêmes U, c_b⁰ et κ mesurés
au pas 1/12, raideur W = 0,546 à 0,962 cellule, mêmes pertes, mêmes pulsations et t₀, mêmes fenêtres, deux
lectures. Condition d sans objet (pas de fond).

Les quatre unités à trois fréquences lisibles (échelon 4/9), le front à côté de son unité :

| unité | T/(κ/2π) du front, stricte / tolérée | T/(κ/2π) de l'unité, stricte / tolérée (au bord) | part a du front | part a de l'unité, stricte / tolérée | écart b du front | écart b de l'unité | c_b′/c_b⁰ du front | T/(κ/2π) du front au pas 1/24 |
|---|---|---|---|---|---|---|---|---|
| m = 0,75 ; Qb 100 | 0,884 / 0,865 | 0,213 / 1,921 | 0,971 / 0,971 | 0,379 / 0,568 | 1,9 / 2,0 % | 19,3 / 57,3 % | 1,0001 | 0,880 / 0,864 |
| m = 1 ; Qb 100 | 0,886 / **0,848** | 0,283 / 0,401 | 0,969 / 0,970 | 0,408 / 0,462 | 2,0 / 2,7 % | 115,4 / 34,6 % | 1,0001 | 0,882 / 0,847 |
| m = 1,5 ; Qb 200 | 0,856 / 0,855 | 0,175 / 0,533 | 0,995 / 0,995 | 0,325 / 0,477 | 2,4 / 2,2 % | 0,7 / 25,1 % | 0,9999 | 0,853 / 0,853 |
| m = 1,5 ; Qb 100 | 0,957 / 0,928 | 0,240 / 1,123 | 0,965 / 0,967 | 0,323 / 0,377 | 5,0 / 6,9 % | 66,6 / 10,4 % | 1,0001 | 0,952 / 0,923 |

- Les quatre fronts tiennent a et b dans les deux lectures et c en lecture stricte ; en lecture tolérée, c est tenue
  pour trois et manquée de peu pour m = 1, Qb = 100 (0,848 pour 0,85). Leur lecture tolérée n'est jamais au bord
  (c_b′/c_b⁰ de 0,9999 à 1,0001) ; celle des quatre unités l'est. Niveau de la loi tenu pour les quatre fronts
  (préfacteur 1,02 à 1,29 ; T₀/(κ/2π) de 0,89 à 0,97). Au pas 1/24, mêmes statuts ; R bouge de 1,0 % au plus.
- Condition manquée à la fois par l'unité et par son front : aucune en lecture stricte ; en lecture tolérée, c pour
  m = 1, Qb = 100 (front 0,848 ; unité 0,401, au bord donc sans valeur).
- Les marges sont minces : 0,848 à 0,957 pour une bande de 0,85 à 1,15. Le complément l'annonçait (10.2 : un front
  d'une demi-cellule donne 0,78 à 0,87 aux vitesses de la grille).
- Les douze autres unités n'ont pas trois fréquences lisibles, leur front non plus (mêmes fenêtres) : T/(κ/2π)
  n'est évaluable d'aucun côté. Aux fréquences lisibles des quatre unités à deux fréquences de l'échelon 4/9, la
  part a du front vaut 0,985 à 0,996, contre 0,41 à 0,53 pour l'unité (stricte). À l'échelon 0,64, rien n'est
  lisible.

**Ce que H3 dit.** La même chaîne lit la loi sur un front net de mêmes U, c_b⁰, κ et pertes ; elle ne la lit pas
sur le bord auto-formé. Sur ces quatre unités, la lecture n'est pas en cause. H3 ne dit rien de l'échelon 0,64 ni
des douze unités sans trois fréquences lisibles.

## 5. H1 : frottement interne, Qb = 200 et 100, 400 cellules

16 configurations, toutes « bord et horizon ».

- Impulsion seule : U/U_saut = 1,008 à 1,009 (Qb 100) et 1,014 à 1,023 (Qb 200) ; dérive de U −0,38 à −1,56 % :
  le bord n'est pas encore stationnaire à la cellule 267 (sur 1 200 cellules il l'est : 1,0003 à 1,0038).
- Contre les attendus de la section 11 : premier maximum 1,59 à 1,67 V₂ (Qb 100) et 1,73 à 1,79 V₂ (Qb 200), pour
  1,54 à 1,67 attendu ; retours sous V_h, échelon 4/9 : 8 à 11 (Qb 200, attendu 6 à 8) et 3 à 4 (Qb 100, attendu
  3 à 4) ; κ/2π : 0,067 à 0,083 (4/9) et 0,027 à 0,032 (0,64), pour 0,064 à 0,069 et 0,025 à 0,026 attendus.
- Lisibilité : échelon 0,64, aucune fréquence lisible (0,59 à 1,20 battement pour 2,0). Échelon 4/9 : 1 fréquence
  lisible pour une unité, 2 pour cinq, 3 pour deux (m = 1 et m = 1,5, Qb = 100).
- Les deux unités à trois fréquences : part a 0,584 / 0,656 et 0,682 / 0,605 (stricte / tolérée, non tenue) ;
  c_b′/c_b⁰ = 1,016 et 1,017, pas au bord ; écart b 17,7 / 19,3 % et 38,9 / 15,3 % ; T/(κ/2π) = 0,317 / 0,453 et
  0,421 / 0,396 (c non tenue) ; d tenue.
- Règle, pour information : 0 tenue, 1 qui manque nettement, 15 indéterminées. L'unité qui manque : m = 1,5, 4/9,
  Qb = 200, par a sur ses deux fréquences lisibles (0,483 stricte, 0,385 tolérée ; au pas 1/24 : 0,472 et 0,380).
- Contrôle 3 tenu partout (λ₂ au plus 2,3·10⁻³).

| unité (m ; échelon ; pertes Qb) | fréquences | c_b′/c_b⁰ | a stricte (part min) | a tolérée | b stricte (écart) | b tolérée | c stricte T/(κ/2π) | c tolérée | d tolérée (λ ; K) | pas 1/12 | pas 1/24 | catégorie |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,5 ; 4/9 ; interne 200 | FTC FTC L | 1,0122 | nt (0,773) | nt (0,607) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,5 ; 4/9 ; interne 100 | FTC L L | 1,0144 | nt (0,762) | nt (0,845) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,75 ; 4/9 ; interne 200 | FTC L L | 1,0141 | nt (0,511) | nt (0,592) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,75 ; 4/9 ; interne 100 | FTC L L | 1,0152 | nt (0,800) | nt (0,720) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1 ; 4/9 ; interne 200 | FTC L L | 1,0132 | nt (0,610) | MN (0,484) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1 ; 4/9 ; interne 100 | L L L | 1,0161 | nt (0,584) | nt (0,656) | nt (17,7 %) | nt (19,3 %) | nt (0,317) | nt (0,453) | T (0,023 ; 64) | indéterminée | — | indéterminée |
| 1,5 ; 4/9 ; interne 200 | FTC L L | 1,0141 | MN (0,483) | MN (0,385) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | manque nettement (par a) | manque nettement | manque nettement |
| 1,5 ; 4/9 ; interne 100 | L L L | 1,0169 | nt (0,682) | nt (0,605) | MN (38,9 %) | nt (15,3 %) | nt (0,421) | nt (0,396) | T (0,019 ; 71) | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; interne 200 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; interne 100 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; interne 200 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; interne 100 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1 ; 0,64 ; interne 200 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1 ; 0,64 ; interne 100 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; interne 200 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; interne 100 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |

## 6. H2 : bord sans oscillation (frottement interne, Qb = 25 à l'échelon 4/9, 40 à l'échelon 0,64)

8 configurations, toutes « bord et horizon ».

- **Un seul passage par le niveau d'horizon, aucun retour, dans les 8 : comme attendu.** U/U_saut = 1,0001 à 1,0002
  (4/9) et 1,0014 à 1,0016 (0,64) ; dérive −0,03 à −0,05 % et −0,33 à −0,34 % ; κ/2π 0,061 à 0,066 et 0,024 à
  0,025 ; premier maximum 1,56 V₂ et 1,48 à 1,49 V₂ ; palier 0,99 V₂.
- Échelon 4/9, quatre unités à trois fréquences lisibles, lecture tolérée valide (c_b′/c_b⁰ de 1,0010 à 1,0024) :
  **a tenue** (part 0,977 à 0,989 stricte, 0,966 à 0,990 tolérée) ; **b tenue** (écart 10,5 à 15,0 % stricte, 5,0 à
  10,0 % tolérée) ; **c non tenue** : T/(κ/2π) = 0,527 à 0,556 (stricte) et 0,529 à 0,590 (tolérée), préfacteur
  1,4 à 2,8, niveau de la loi non tenu ; d non tenue pour trois lois (λ = 0,057 ; 0,058 ; 0,090 pour 0,05), tenue
  pour m = 1,5. Rapport des raies stable entre les deux phases (facteur 1,1 à 1,9). Les deux raies suivent donc une
  seule exponentielle, de température environ 0,55 fois κ/2π.
- Échelon 0,64 : « fenêtre trop courte » aux trois fréquences (0,86 à 1,45 battement pour 2,0) ; rien n'est lu.
- Règle, pour information : 0 tenue, 0 qui manque nettement, 8 indéterminées ; aucun rejeu. Contrôle 3 tenu (λ₂ au
  plus 2,8·10⁻³).
- L'annonce de 10.4 vaut : raies très amorties, la lecture repose sur la correction des pertes β_j. La plus petite
  marge de lisibilité est 1,00 (porte porteuse-basse au seuil) ; S3 note qu'au pas 1/24 ce cas passe « fenêtre trop
  courte ».

| unité (m ; échelon ; pertes Qb) | fréquences | c_b′/c_b⁰ | a stricte (part min) | a tolérée | b stricte (écart) | b tolérée | c stricte T/(κ/2π) | c tolérée | d tolérée (λ ; K) | pas 1/12 | pas 1/24 | catégorie |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,5 ; 4/9 ; interne 25 | L L L | 1,0024 | T (0,989) | T (0,988) | T (15,0 %) | T (7,5 %) | nt (0,556) | nt (0,529) | nt (0,057 ; 14) | indéterminée | — | indéterminée |
| 0,75 ; 4/9 ; interne 25 | L L L | 1,0015 | T (0,989) | T (0,990) | T (13,4 %) | T (10,0 %) | nt (0,527) | nt (0,559) | nt (0,058 ; 17) | indéterminée | — | indéterminée |
| 1 ; 4/9 ; interne 25 | L L L | 1,0024 | T (0,981) | T (0,966) | T (11,3 %) | T (5,0 %) | nt (0,541) | nt (0,531) | nt (0,090 ; 19) | indéterminée | — | indéterminée |
| 1,5 ; 4/9 ; interne 25 | L L L | 1,0010 | T (0,977) | T (0,976) | T (10,5 %) | T (8,4 %) | nt (0,544) | nt (0,590) | T (0,034 ; 23) | indéterminée | — | indéterminée |
| 0,5 ; 0,64 ; interne 40 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 0,75 ; 0,64 ; interne 40 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1 ; 0,64 ; interne 40 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |
| 1,5 ; 0,64 ; interne 40 | FTC FTC FTC | pas de lecture | nt (—) | nt (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. (—) | n.é. | indéterminée | — | indéterminée |

## 7. Explorations hors déclaration (ne fondent rien, ne changent aucun nombre ci-dessus)

Ajoutées par S3 après lecture de H4, donc non déclarées d'avance.

**a) Front apparié sur la ligne longue (« H3L »).** Front imposé apparié à chacune des 16 unités en racine de H4,
1 200 cellules, prise 801. S1 ne l'avait pas fait : il a été refait ici au pas 1/12 avec la copie du code de S1
appelée telle quelle (`h3l_recoupe.py`, `h3l_compare.py`, `h3l_compare.txt`, dossier `H3L_S1/`). 576 tirs,
enregistrements égaux à 6·10⁻¹² de la sonde, lectures à 8·10⁻¹² ; mêmes états, mêmes conditions.

| pertes | part a du front (min des trois fréquences) | écart b du front (stricte) | T/(κ/2π) du front (stricte) | fronts qui tiennent a, b, c dans les deux lectures |
|---|---|---|---|---|
| racine Qb = 200, 4/9 | 0,720 à 0,844 | 2,5 à 7,9 % | 0,811 à 0,908 | 0 sur 4 (a ou c manquée de peu) |
| racine Qb = 200, 0,64 | 0,900 à 0,923 | 3,8 à 8,4 % | 0,786 à 0,967 | 3 sur 4 |
| racine Qb = 100, 4/9 | 0,029 à 0,289 | 1,7 à 59,8 % | 1,346 à 1,493, ou pente positive | 0 sur 4 ; a manque nettement dans les 4 |
| racine Qb = 100, 0,64 | 0,164 à 0,227 | 29,1 à 123 % | 1,266 à 1,999 | 0 sur 4 ; a manque nettement dans les 4 |

Sur la ligne longue, la chaîne lit donc un front net à Qb = 200 et ne le lit plus à Qb = 100. Pour les 8 unités en
racine Qb = 200 de H4, le bord auto-formé manque a (0,18 à 0,34 stricte) là où son front apparié ne la manque pas ;
pour les 8 unités Qb = 100, la lecture elle-même est en cause et rien ne peut être mis au compte du bord.

**b) c_b⁰ pris sur 180 unités de temps** (S3 seule, pas 1/12, non rejoué au pas 1/24, **non recoupé ici**). La
lecture tolérée n'est plus au bord pour aucune des 32 unités ; aucune ne serait tenue ; en racine, 7 unités sur 8
manqueraient nettement à l'échelon 4/9 et 1 sur 8 à l'échelon 0,64. La règle donnerait encore CONDITIONNEL (pas de
OUI ; pas de NON, puisque les 16 ne manquent pas). L'ambiguïté « tout est mis à l'échelle » ne change donc pas
l'issue H4.

## 8. Limites

- Hors issue : rien ici ne change le verdict CONDITIONNEL de l'étape 4. Aucun réglage après coup ; les deux
  explorations sont dites telles.
- L'issue H4 est CONDITIONNEL par la règle écrite d'avance. Dire « la loi est manquée en racine » n'est pas permis :
  la lecture tolérée est au bord, et à Qb = 100 la chaîne ne lit pas même un front net sur cette longueur.
- Ambiguïté de 10.4, « tout est mis à l'échelle » : les deux équipes ont mis à l'échelle les seuls objets listés
  (ligne, prise, cellules de U et κ, 801 dans les formules de fenêtre, fin du tir, et ce qui en dérive : moitiés
  192-496 et 497-801, prises 201/501/801, limite t₀ + 960). Non mis à l'échelle : les 60 unités de c_b⁰, le + 60 de
  l'horaire, la plage de ±2 %, les portes. Même choix des deux côtés, donc non éprouvé par le recoupement.
- Unités à frottement interne (H1, H2, moitié de H4) : la section 9 réserve l'unité aux pertes en racine ; la règle
  leur est appliquée pour information.
- H3 ne porte que sur quatre unités, toutes à l'échelon 4/9 ; les marges du front sur c sont minces (0,848 à 0,957).
- Trois catégories tiennent à moins de 1 % d'un seuil (section 2). Le contrôle 4 (R à 2 % près entre les deux pas)
  n'est pas tenu par plusieurs unités rejouées (jusqu'à 4,8 % en H4, 8,1 % en H1) ; il n'entre que dans « tenue ».
- Témoin négatif non refait pour les compléments ; garde-fous de l'étape 1 repris.
- Enregistrements du frottement interne de H4 : 23 tirs sur 660 au-dessus de 10⁻⁹ de la sonde (2,1·10⁻⁹ au plus),
  expliqué ; tous sous 10⁻⁹ de V₂.
- Pourquoi T/(κ/2π) vaut 0,53 à 0,59 en H2, et pourquoi la part a est basse en H4, n'est pas établi.
- Rien n'est dit d'un banc réel : pas de tolérance de pièces, pas de charge de la prise, aucun composant choisi.

## 9. Résumé en langage simple

1. Ces calculs d'appoint ne changent pas le résultat : la réponse reste « ni oui ni non ».
2. Deux équipes les ont faits séparément ; leurs nombres sont les mêmes, et la règle refaite à la main donne pareil.
3. Avec une ligne trois fois plus longue, tout devient lisible : le manque de place pour lire est levé.
4. Mais la loi n'apparaît pas : avec des pertes réalistes, aucun des 16 cas ne la montre.
5. La règle ne permet pas non plus de dire qu'elle est absente : le réglage de lecture bute au bout de sa plage.
6. Le bord que l'impulsion forme seule ralentit et s'abaisse en route ; la lecture suppose un bord qui ne change pas.
7. Sur un bord net fabriqué exprès, de mêmes vitesse et raideur, la même lecture retrouve la loi (quatre cas sur quatre, un de justesse).
8. Là, c'est donc le bord formé tout seul qui ne donne pas la loi, et non l'instrument de lecture.
9. Réserve : sur la ligne longue, aux pertes les plus fortes, l'instrument ne lit plus même un bord net.
10. La loi elle-même est connue ; la question était seulement de savoir si un banc plus simple peut la lire.

## Fichiers

Dans `calcul/complements/commun/` : `COMPLEMENTS.md` ;
`recoupe.py`, `recoupe.txt`, `recoupe.json` ; `recoupe_tirs_detail.py`, `recoupe_tirs_detail.txt` ;
`regle_main.py`, `regle_main.txt`, `regle_main.json` ; `nombres.py`, `nombres.txt` ; `tableaux.py`, `tableaux.md` ;
`h3l_recoupe.py`, `h3l_compare.py`, `h3l_compare.txt`, `H3L_S1/` ; `empreintes_avant.txt`.
