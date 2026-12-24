# Précisions à la version 2 de l'additif, écrites avant l'étape 2

24 décembre 2026. L'additif version 2 (empreinte cbd93988…cafc) n'est pas récrit. La comparaison des trois codes
(`calcul/commun/COMPARAISON.md`) a relevé six points que sa lettre ne fixe pas. Ils sont fixés ici, avant tout tir
de l'étape 2 sous la version 2 et avant tout tir avec sonde sur la ligne à échelon. Aucun ne touche un seuil.

1. Section 10.2 : Ωs du témoin positif est U k_s calculé par le code (2,7146462) ; le nombre écrit en est l'arrondi.
2. Section 6, ordre des états : un tir hors domaine ou instable est « bord non mesuré », et ce test passe en
   premier, puisqu'un tel tir n'a pas de mesure.
3. Section 6, « pas de bord » : seulement si aucun U supérieur à 1,001 n'a son niveau franchi à toutes les cellules
   64 à 267. Si un niveau est franchi partout mais que l'itération ne converge pas, ou rend U ≤ 1,001, ou si le
   passage à la cellule 267 tombe après t₀ + 320 : « bord non mesuré ».
4. Sections 6 et 7.2 : un cas « raie basse absente » dont T_f ≤ 0, ou dont la fenêtre a moins de 14 échantillons,
   est dit « fenêtre trop courte ». Une fenêtre qui dépasse la fin de l'enregistrement rend aussi « fenêtre trop
   courte » : elle n'est jamais tronquée en silence.
5. Section 3.3 : la phrase « les fenêtres de lecture finissent avant t₀ + 320 » vaut pour les grilles aux valeurs
   nominales, non pour le témoin positif (jusqu'à t₀ + 342). Toute fenêtre finit avant t₀ + 400. L'effet du retour
   du bout de ligne sur le témoin a été mesuré par un vérificateur : 0,2 % de l'amplitude.
6. Section 10.2, essais préalables : ils sont donnés pour information et ne sont pas des valeurs à retrouver. Les
   trois codes lisent au pas 1/24 T/(κ/2π) = 0,9315 ; 0,9167 ; 0,9247, contre 0,926 ; 0,908 ; 0,886 pour l'essai
   d'un relecteur, dont les fréquences n'étaient pas dites ; l'écart au niveau Qb = 100 n'est pas expliqué.
7. Section 6 : le compte des passages par le niveau d'horizon inclut le premier passage, celui du bord.

Constaté à l'étape 1, à rapporter : l'ordre mesuré du défaut d'énergie est 2,00 pour la loi des diodes aussi
(l'additif attendait l'ordre 1) ; le contrôle 3 n'éprouve rien sur le témoin positif, la ligne y étant linéaire.
