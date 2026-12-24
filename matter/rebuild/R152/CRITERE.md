# Le front que l'impulsion crée elle-même : critère écrit avant le calcul

Date : 22 décembre 2026. Préparé avant toute décision de l'auteur sur la réouverture du chemin C, mis de côté le
27 novembre. Aucun calcul de cette étape n'est lancé, pas même pour essai. Sans accord de l'auteur ce document reste
sans suite ; rien n'en est écrit au dossier public.

## Question

R140 et R141 imposent de l'extérieur le front qui court le long de la ligne : sa forme, sa vitesse et sa raideur sont
choisies, et le banc fidèle commande 195 cellules une à une. Le dossier note la limite : il n'est pas montré que le
courant crée ce front de lui-même. Dans une ligne à diodes varicap, une impulsion forte abaisse elle-même la capacité,
donc monte la vitesse des ondes là où elle passe, et son bord se raidit sans commande.

Le front ainsi formé convertit-il une petite onde sonde en deux raies dont le rapport suit la loi vérifiée en R140,
action de la raie basse / action de la raie haute = exp(−2πω/κ), de façon lisible sur un banc sans commande cellule
par cellule ?

## Ce qui est attendu, écrit avant

Attendu : non. Pari : une chance sur cinq que la loi sorte. Deux raisons, non calculées.

1. Dans une échelle discrète peu amortie, un échelon ne garde pas un bord net : il se raidit jusqu'à une cellule
   environ, puis se couvre d'un train d'oscillations proches de la coupure, à la fréquence même des deux raies à lire.
   Derrière le bord, la capacité repasse alors plusieurs fois par la valeur qui fait l'horizon. Connaissance générale
   des lignes non linéaires, non relue à la source.
2. Pour la loi de capacité C ∝ 1/(1 + V/φ) l'échelle est le réseau de Toda (Hirota et Suzuki 1973, cité de mémoire),
   qui est intégrable : une petite onde y traverse un soliton sans se convertir. Raisonnement, à confirmer ou à
   démentir par le contrôle 5.

## Montage simulé, fixé d'avance

- Échelle de 400 cellules au plus. Bobine en série L = 1 avec sa résistance ; condensateur à la masse non linéaire de
  charge Q(V), avec C(V) = dQ/dV = C₀ (1 + V/φ)^(−m). Chaque bout fermé sur la résistance de la ligne au repos.
- Quatre lois de diode : m = 0,5 ; 0,75 ; 1 ; 1,5.
- Deux échelons d'entrée, de 0 à V₂ : C(V₂)/C(0) = 0,444, soit des vitesses d'onde 1 et 1,5 comme en R140 et R141 ;
  et C(V₂)/C(0) = 0,64, vitesses 1 et 1,25. Temps de montée du générateur : 2 unités, l'unité étant le retard d'une
  cellule au repos.
- Cinq niveaux de pertes : aucune ; Qb = 200 et Qb = 100, Qb compté comme en R141 à la fréquence des raies, chacun
  dans les deux conventions de R141 (résistance montant comme la racine de la fréquence ; résistance constante, borne
  pessimiste).
- Sonde continue d'amplitude 10⁻³ V₂, coupée en douceur avant le départ de l'échelon (protocole de R141). Trois
  fréquences : 0,20 ; 0,33 ; 0,45 fois la coupure de la ligne au repos.
- Lecture de la tension à une cellule fixe, aux deux tiers de la ligne, après le passage du bord. Deux tirs par cas,
  sonde +ε et sonde −ε : la demi-différence est la part due à la sonde, la demi-somme le fond dû à l'impulsion.

Soit 4 × 2 × 5 × 3 = 120 cas. Cette grille est la seule qui compte pour le verdict.

## Mesures

- Vitesse U du bord, lue au passage du niveau où la vitesse d'onde locale vaut U ; sa constance sur le dernier tiers.
- Profil de l'impulsion seule vu du bord : nombre de passages par ce niveau ; pente κ de la vitesse d'onde au premier.
- Dans la part due à la sonde, derrière le bord : les deux raies attendues, de fréquences calculées par la dispersion
  du milieu derrière le bord avec la vitesse U mesurée ; l'action de chacune (énergie divisée par la fréquence) ; le
  rapport basse sur haute ; la part de la puissance qui n'est dans aucune des deux raies.
- Température tirée des trois fréquences de sonde, comparée à κ/2π.
- Rapport du fond aux raies, dans la bande des raies.

## Verdict, seuils fixés d'avance

**OUI** si, pour au moins une loi de diode et avec des pertes réalistes (Qb = 200 ou 100, résistance montant comme la
racine de la fréquence), les quatre conditions sont tenues ensemble :

a. les deux raies portent au moins 80 % de la puissance due à la sonde lue derrière le bord, porteuse exclue ;
b. leur rapport suit une seule exponentielle sur les trois fréquences, à 15 % près, la tolérance que R141 trouve pour
   un banc à pièces triées à 1 % ;
c. la température de cette exponentielle vaut κ/2π à 15 % près ;
d. lisibilité : avec une sonde portée à 1 % de l'échelon, la part due à la sonde reste proportionnelle à la sonde à
   5 % près et le fond ne dépasse pas 300 fois les raies, soit 50 dB, pris ici pour la limite d'un banc simple.

**NON** si, pour toutes les lois et toutes les pertes réalistes, a ou b manque nettement : moins de 50 % de la
puissance dans les deux raies, ou un rapport à plus de 30 % d'une exponentielle unique.

**CONDITIONNEL** dans tout autre cas, dit tel quel, avec la condition qui manque.

## Contrôles du calcul

1. Même code avec un front imposé, capacité seule, raide d'une demi-cellule : les rapports lus à x = 1,5 ; 2 ; 2,5
   sont à 5 % de ceux de R141.
2. Impulsion seule, sans pertes : la charge et l'énergie se conservent à 10⁻⁶ près, source et charges comptées.
3. Linéarité : la part due à la sonde double à 1 % près quand la sonde double.
4. Pas de temps divisé par deux : le rapport des raies bouge de moins de 2 %.
5. Loi m = 1 sans pertes : un soliton de Toda lancé seul garde sa forme et sa vitesse à 10⁻⁴ près ; une sonde le
   traverse sans conversion à 1 % près. Ce contrôle confirme ou dément la raison 2 ci-dessus.

## Ce qui n'est pas fait

Aucun réglage après coup : un cas ajouté après lecture des résultats est rapporté comme exploration et ne change pas
le verdict. Aucun composant réel n'est choisi, rien n'est chiffré ni acheté. Le calcul ne dit rien du vide ni de la
CD : c'est un analogue sur une ligne électrique. La loi est connue ; un oui ne serait pas une découverte, il dirait
seulement qu'un banc plus simple pourrait lire cette loi.

## Publications

Recherche du 22 décembre 2026 dans les résumés d'arXiv, archives de physique, titres lus, résumés non lus.
Du 13 au 22 décembre, 18 expressions : aucune mesure d'un horizon sur une ligne électrique. Toutes dates,
15 expressions : des propositions voisines, un soliton dans un circuit supraconducteur (arXiv:1808.03125), une onde de
choc dans un condensat de polaritons (arXiv:2512.23744), les pertes dans les analogues en ligne (arXiv:2606.28505,
déjà cité en R140) ; rien sur le front formé par l'impulsion elle-même dans une ligne à diodes à température ambiante.
Une recherche ne prouve pas une absence. Si un tel calcul ou une telle mesure est trouvé avant le lancement, il est
cité et ce calcul devient une reproduction.
