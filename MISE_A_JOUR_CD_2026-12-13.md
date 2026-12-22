# La CD, mise à jour du 13 décembre 2026

Cette page redit ce que la CD affirme aujourd'hui, à la lumière des savoirs nouveaux. Elle en reprend deux sortes :
ce que le dossier a appris depuis l'erratum du 21 novembre, c'est-à-dire le changement de direction du 22 novembre et
les calculs R127 à R141 ; et ce que d'autres ont publié depuis la dernière revue, celle du 21 novembre. Elle n'ajoute
aucun énoncé au modèle : elle rassemble, avec le numéro du calcul à chaque ligne. Elle est rédigée par le
collaborateur IA du projet ; les choix sont ceux de l'auteur. Contrôle : R142, `matter/rebuild/ds_update_2026_12.py`,
et R143, `matter/rebuild/veille_13dec2026.py`.

## En clair

État au 13 décembre 2026. Savoirs repris : ceux du dossier, de l'erratum à R141, et les publications parues du
21 novembre au 13 décembre.

**Ce que la CD d'origine disait.** Le vide est un réseau, comme un tissu, de petites lignes électriques adaptées. La
lumière, la gravité et les particules en sortent.

**Ce qu'on a appris.** Trois mesures ferment cette image.

- Un tissu a une maille. La lumière de très haute énergie la sentirait et changerait de vitesse. On ne voit rien : la
  maille devrait être un million de milliards de fois plus fine que prévu.
- Un tissu a un repère où il est au repos. La gravité autour d'une masse qui bouge le trahirait. Les pulsars ne
  montrent rien : l'effet prévu est deux cent mille fois plus grand que ce que leurs mesures permettent.
- L'électron ne peut pas être un anneau étendu. Les mesures le voient comme un point.

**Ce qui reste de l'idée.** Le filament : un fil avec un plus à un bout et un moins à l'autre. La théorie des cordes
connaît cet objet, c'est une corde ouverte. Et la ligne électrique s'y retrouve : une vibration court le long de la
corde comme un signal le long d'une ligne. La ligne, ce n'est plus l'espace, c'est la corde.

**Le prix.** Relue ainsi, la CD ne prédit plus aucun chiffre à elle. En dix dimensions, c'est un cas parmi d'autres
de la théorie des cordes, où les nombres se choisissent au lieu de se calculer. En quatre dimensions, c'est la corde
qui tient les quarks ensemble : de la physique connue, avec une tension mesurée par d'autres. Le 430 MeV que la CD
donnait pour cette tension est retiré depuis le 22 novembre.

**Ce que le travail a produit de solide.** Une méthode, où le critère d'arrêt s'écrit avant le calcul, et quatorze
résultats négatifs que chacun peut refaire. Et un écart à faire vérifier, 31 MeV sur la tension de cette corde : 424
d'après les masses mesurées des particules, 455 d'après un calcul sur ordinateur. La CD n'y est pour rien : aucun de
ses nombres n'entre dans ce calcul.

**Note du 22 décembre 2026.** Cet écart a été contrôlé depuis (R151, `matter/rebuild/ds_half_width_rule.py`). Les
publications le connaissent et ne l'expliquent pas. Avec une règle publiée, qui compte la moitié de la largeur d'une
particule instable comme incertitude de sa masse, les masses mesurées donnent 429 ± 8 MeV au lieu de 424 ± 2,5, et
l'écart au calcul sur ordinateur tombe à 1,5 et 2,3 écarts types selon la valeur retenue pour ce calcul : ni établi, ni
expliqué. Le reste de cette page est laissé dans son état du 13 décembre.

**Ce que les autres ont publié depuis le 21 novembre.** Rien qui change un verdict du dossier. Un article révisé le
10 décembre apporte un troisième témoin à cet écart : un autre calcul sur ordinateur, celui de la matière de quarks
chauffée, donne une tension de 467. Deux calculs différents tombent donc du même côté, loin des 424 tirés des masses
mesurées.

**Pas de découverte.** La CD d'aujourd'hui est une façon de lire la théorie des cordes avec des mots de ligne
électrique. Ce n'est pas une théorie qui prédit quelque chose de neuf.

---

## 1. L'image d'origine, énoncé par énoncé

Colonne de gauche : ce que le manuscrit V2.10 et les énoncés d'origine affirmaient. À droite : ce qu'on sait
maintenant. E1 à E12 renvoient à l'erratum (`v2.11/ERRATUM.md`), R1 à R141 au registre (`matter/redraw/BASE.md`).

| Énoncé d'origine | Ce qu'on sait maintenant | Statut | Où |
|---|---|---|---|
| Le vide est un réseau de lignes accordées, au pas ℓ₁ = 809 fm | Un réseau quantifié donne au photon sa dispersion : échelle 0,85 MeV, pour une borne mesurée de 7·10¹¹ GeV. Facteur 10¹⁵ ; il faudrait un pas sous 10⁻²⁷ m. ℓ₁ reste la longueur de Compton de l'électron | Exclu | E8, R123 |
| La gravité est la réfraction d'un champ d'impédance, dans le repère du milieu | Pour une masse en mouvement, α₁ = −8 sans paramètre libre, contre \|α₁\| < 4·10⁻⁵ mesuré sur les pulsars : facteur 2·10⁵. C'est un résultat classique de 1972. Seule issue, la relativité générale, qui rend le repère inobservable | Exclu | E6, R124 |
| Objets sombres sans horizon, effondrements gelés, masse critique 1,29·10⁶ M☉ | Avec l'hydrostatique de la relativité générale : masse critique 3,9·10⁵ M☉, compacité maximale stable 0,31. Aucun objet sombre ; les trois premiers tests de réfutation du manuscrit perdent leur base | Retiré | E7, R125 |
| L'électron est une boucle de 386 fm | Son facteur de forme mesuré vaut 1 ; un moment de Bohr porté par une boucle exige un rayon que la diffusion exclut. L'électron électromagnétique est celui de Dirac | Retiré | E2, R100 à R103 |
| La charge vient du sens d'enroulement, la masse de l'inductance | L'énergie inductive de la boucle vaut 0,43 % de la masse de l'électron. Charge et masse sont des entrées | Retiré | E1 |
| Le coefficient 1/3 du pôle dérive la charge e/3 | Le coefficient de réflexion est dérivé ; son identification à la charge est posée | Reclassé | E4 |
| Le spin ½ sortira de la trame | Sur la trame cubique et sur tout réseau d'impulsions, un spineur va à 1/3 quand le photon va à 1/2 : rapport 2/3, pour 1 mesuré à 10⁻¹¹ près. Le seul réseau qui porte les deux à la même vitesse demande un nœud hors des axiomes | Exclu | E9, R105 à R112 |
| Au-dessus de 1 eV le photon est un soliton sans dispersion | Retiré sous l'axiome d'amplitudes | Retiré | E8 |
| L'énergie native du vide ne gravite pas (postulat A8) | Le point zéro d'un réseau au pas ℓ₁ vaut 1,7·10³² fois l'énergie sombre : le postulat devient obligatoire. C'est le problème de la constante cosmologique sous un autre nom | Non résolu | E10, R123 |
| L'impédance du proton se dérivera | Bloqué en principe : 27 cordes atteignent au plus 10,5 fois l'impédance de l'électron, pour 22,7 requis | Bloqué | E3 |
| L'énergie monte l'impédance et piège des quanta : ce sont les particules | Le mécanisme existe et donne la loi de masse du sac. Mais la borne de laboratoire de 2026 exclut l'électron d'un facteur 6·10⁴ et renvoie les hadrons à l'échelle du sac, sans lien avec ℓ₁ | Vrai ailleurs que dans le vide | R119, R122 |
| Trois brins portant −1/3, 0, +1/3 donnent les charges observées | Exact, une fois les règles posées : c'est un compte, pas une dynamique | Tient, posé | R1 à R16 |
| Les masses des leptons suivent (n/3)^2π | Approximation à 1 %, exclue comme loi. La forme exacte est celle de Koide, avec une phase posée | Coïncidence | R73, R76 |
| La tension forte vaut 430 MeV, tirée de 9 et de 2π | Retirée comme prédiction. Elle tombe entre les deux mesures, 424 ± 2,5 MeV pour les spectres et 455 ± 8 MeV pour le réseau, et n'est compatible avec aucune | Retiré | R117, R134, R139 |
| La part forte de l'écart neutron-proton vaut 2,47 MeV | Le réseau donne 2,52 ± 0,29 MeV. Accord sur deux entiers posés, en tension avec d'autres déterminations ; pas un signal | Tient, sans portée | R117, R118 |
| Les accords à 1 ou 3 % sont des signaux | Non. La base offre 224 expressions simples par décade : toute grandeur mesurée y trouve un accord au pour-cent, et aucun ne survit au compte des essais | Sans signification | R126 |
| Le filament a un élément, de forme D/r = 2 cosh π | L'identité géométrique est vraie. Mais un maillon de taille finie fixe un repère : cinq maillons par fermi donnent 5 % d'écart entre deux niveaux qui doivent coïncider, et les tests d'isotropie en exigent plus de 10¹⁴ par nucléon. Il n'y a pas d'élément | Exclu comme constituant | R131, R132 |

## 2. La CD aujourd'hui

Ce qui suit est la somme des décisions du 22 novembre et des choix faits par délégation. Le détail est dans
`matter/rebuild/TDC.md`.

- **L'objet.** Le filament dipolaire est une corde relativiste : action de Nambu-Goto de tension σ, charges +q et −q
  aux deux bouts, quantifiée. Vue de l'extérieur, c'est un dipôle.
- **La ligne.** Chaque coordonnée de la corde obéit à l'équation d'onde d'une ligne de transmission. Une ligne
  d'impédance Z et de quantum de charge q est une coordonnée repliée de rayon R²/α′ = h/(q²Z), soit 1/(2α) = 68,5 pour
  le vide adapté. Échanger L et C, c'est la dualité T ; le point où rien ne change est Z = 25,8 kΩ (R127).
- **Le filament en chaîne.** Une chaîne de maillons liés par des ressorts est la corde, exactement, quand les
  maillons sont infiniment fins (R131, R132).
- **Dix dimensions, pour l'étude.** Supercorde de type IIA sur un espace de Calabi-Yau, avec des D6-branes. Le spin ½
  y est acquis, au prix de la supersymétrie. Le nombre de générations est un entier qu'on choisit, les masses ne sont
  pas calculables, et rien n'est prédit aux énergies accessibles (R128 à R130).
- **Quatre dimensions, pour tout calcul confronté aux mesures.** La corde effective : la description établie du tube
  de flux entre un quark et un antiquark, valable de 0,33 fm jusqu'à la rupture vers 1,25 fm. Sa tension est celle du
  réseau (R133, R134).
- **Nombres propres à la CD : aucun.** Toutes les longueurs de la CD relue sont la longueur de corde, 0,183 fm avec la
  tension de la base (R127). Selon le critère écrit le 22 novembre, un dictionnaire qui ne produit aucun énoncé
  testable distinct est une lecture, pas une théorie : c'est l'état actuel.
- **Abandonné.** Le réseau au pas ℓ₁, le repère du substrat et la gravité scalaire, les objets sombres, l'électron
  étendu, la formule de la tension.

## 3. Les idées de départ, et où elles sont vraies

| Idée de départ | Où elle est vraie | Où elle ne l'est pas |
|---|---|---|
| Le vide est une ligne adaptée | En théorie des cordes : la ligne est la corde elle-même (R127) | Dans l'espace : le réseau est exclu (R123) |
| L'énergie monte l'impédance | Dans une ligne non linéaire, où elle fabrique des solitons mesurés depuis 1973 ; en cordes, c'est l'électrodynamique de Born-Infeld | Dans le vide réel : la première borne de laboratoire, en 2026, repousse l'échelle où l'impédance changerait au-delà de 10³ fois la densité d'énergie de la base (R119) |
| 10 = 3 + 3 + 3 + 1 | Trois tores, puis un espace de Calabi-Yau où deux groupes cachés sont entrelacés (R128 à R130) | Avec des sphères ou des groupes infinis (R129) |
| Un quantum par circuit | C'est la corde de Nambu-Goto au spin ½ (R120) | |
| Le filament est une chaîne de dipôles | Ce sont les « bits de corde » de 1977 (R131) | Avec des maillons de taille finie (R131) |
| Un grain pour élément de base, qui devient une corde en filant (hypothèse examinée le 17 décembre) | Pour des grains en file : une corde vue à la limite de la vitesse de la lumière est exactement une file de grains sans taille (R146) | Pour un grain seul : il s'aplatit au lieu de s'étirer, et il n'a aucune note (R146) |
| Un front qui change l'impédance arrête une onde | Sur une ligne électrique simulée : c'est un horizon, et la loi de Hawking en sort (R140). Le même effet est mesuré dans l'eau et dans des atomes froids | Cela ne dit rien du vide. Dans le calcul le front est imposé de l'extérieur : il n'est pas montré que le courant le crée (R140, R141) |
| Tout à partir d'un filament | C'est le programme de la théorie des cordes | |
| Une boule de glu, corde refermée, est une corde dipolaire (question examinée le 19 décembre) | Comme chaîne de dipôles refermée : c'est le fil des hadrons, de la physique connue (R150) | Comme dipôle d'ensemble : une boucle n'a pas de bout libre, donc ni pôle ni moment (R150) |
| Entre deux observations des masses énormes replient l'espace, et c reste respecté (hypothèse examinée le 19 décembre) | Comme idée de fond : un pont d'espace entre deux particules intriquées est une conjecture publiée, où le pont ne laisse rien passer (R149) | Comme mécanisme : une masse retarde la lumière, sa gravité n'avance qu'à c, et elle fait un piège, pas un passage (R149) |
| L'intrication agit à deux fois la cadence d'un espace échantillonné, donc à 2 c, et l'on n'en voit qu'un état sur deux (hypothèse examinée le 19 décembre) | Comme image de signal ; et pour sa fin : on n'observe qu'un résultat, rien d'observable ne dépasse c (R148) | Comme mécanisme : il faudrait au moins 10 000 c, toute vitesse finie est exclue, et l'espace échantillonné est la maille (R148) |
| La masse, le spin et le reste sont l'organisation de l'énergie : énergie et vide suffisent (hypothèse examinée le 19 décembre) | Pour les hadrons : plus de 93 % de la masse du proton est de l'énergie organisée, et la masse des mésons monte avec leur spin (R147) | Pour l'électron, qui est un point et demande deux tours ; il manque un porteur, que la théorie des cordes fournit (R147) |
| Dix dimensions : position, vitesse et accélération sur trois axes, plus le temps (compte examiné le 13 décembre) | Comme compte des grandeurs du mouvement d'un point, dix en relativité ; et comme nombre de symétries de l'espace-temps, avec l'orientation à la place de l'accélération (R144) | Comme dimensions de la corde : la chaleur des solides compte position et vitesse, pas l'accélération, et la corde demande dix directions indépendantes (R144) |
| Dix dimensions : position, vitesse et orientation, plus le temps (variante retenue le 13 décembre) | C'est le groupe des symétries de l'espace-temps, celui qui définit une particule par sa masse et son spin ; deux faits mesurés en sortent, la rotation de Thomas et les deux tours du spin (R145) | Comme dimensions de la corde : six des dix sont des façons de regarder l'espace-temps, pas des endroits où aller ; la géométrie qu'elles forment demande trois temps de plus ou un flux imaginaire (R145) |

## 4. Ce que le travail a produit

- **Une méthode.** Un énoncé, un script autonome qui dit PASS ou FAIL, un verdict, une ligne au registre ; le critère
  d'arrêt écrit avant le calcul ; le compte des essais fait avant de croire un nombre.
- **Quatorze résultats négatifs reproductibles** : `v2.11/negative_results/DS_negative_results.pdf`.
- **Trois acquis techniques.** La règle « un quantum par circuit » est la corde de Nambu-Goto (R120). L'auto-piégeage
  saturable donne la loi de masse du sac (R122). Toute gravité scalaire diagonale dans un repère a α₁ = −4(γ + 1)
  (R124).
- **Le dictionnaire entre la CD et la théorie des cordes** : `matter/rebuild/TDC.md`, §3.
- **Sur la corde des hadrons, sans rien de la CD.** L'ajustement publié de neuf familles de hadrons est refait à
  l'identique ; avec les masses de 2026 la tension des spectres vaut 423,7 ± 2,5 MeV (R136, R137). Le potentiel publié
  du réseau, ajusté avec la forme d'une corde, donne 455 ± 8 MeV : 31 MeV d'écart, soit 3,65 écarts types, et 2,97 avec
  le budget d'erreur le plus prudent (R139). La seule piste publiée pour cet écart, la détente du fil par création de
  paires, ne le réduit pas (R138). Le niveau le plus bas du fil décroche entre 1,1 et 1,3 fm (R139).
  Note du 22 décembre : avec la règle publiée de la demi-largeur l'écart vaut 1,55 et 2,33 écarts types et n'est
  plus présenté comme établi (R151).
- **Sur une ligne électrique.** La loi de Hawking est retrouvée en simulation ; un banc montrerait les deux ondes
  produites, mais ne lirait leur proportion qu'à 15 % près avec des pièces triées à 1 % (R140, R141). Ce n'est pas une
  découverte. Ce chemin est mis de côté depuis le 27 novembre.

## 5. Ce que d'autres ont publié depuis le 21 novembre

Revue du 13 décembre (R143) : 53 recherches datées dans les résumés d'arXiv, du 21 novembre au 13 décembre 2026. Les
revues précédentes sont R118 (1er novembre) et R119 (21 novembre).

| Critère du dossier | Ce qui est sorti | Effet |
|---|---|---|
| La tension du fil des hadrons | Aucune nouvelle valeur du réseau, aucun nouvel ajustement des spectres. Un troisième témoin : la température de Hagedorn tirée de la thermodynamique des hadrons, 323 ± 3 MeV (arXiv:2601.22902, repris et étendu par arXiv:2603.28668, version du 10 décembre). Avec la relation de la corde à quatre dimensions, c'est √σ = 467 ± 4 MeV | Du côté du réseau (455 ± 8), à plus de huit écarts types des spectres (424 ± 2,5). L'écart de 31 MeV n'est donc pas propre au potentiel statique. Réserves : ce témoin vient lui aussi d'un calcul sur réseau, d'une autre grandeur ; son erreur est celle d'un ajustement, pas celle du modèle |
| La non-linéarité du vide, l'invariance de Lorentz | Rien | Les bornes de R119 tiennent |
| Sursauts de trous noirs, échos, tests de la relativité générale | Aucune recherche nouvelle, aucun nouveau catalogue | Inchangé ; ces tests étaient déjà retirés par l'erratum |
| Les points rouges du télescope Webb | Nouvelle spectroscopie de A2744-QSO1 (arXiv:2611.37914) : masse de 10^6,7 à 10^7,3 masses solaires, en accord avec sa masse dynamique | L'objet reste au-dessus de la coupure du manuscrit ; test déjà retiré |
| Le rayon du proton | PRad mesure directement les photons rayonnés, en accord avec le calcul (arXiv:2612.14072) ; pas de nouvelle valeur du rayon | Inchangé |
| L'écart neutron-proton, α, la masse du tau, le neutrino | Rien ; une réanalyse des données de KATRIN (arXiv:2612.15661) | Inchangé |
| Un horizon sur une ligne électrique | Aucune mesure | Le constat de R140 tient |

Limite : la revue porte sur arXiv seulement, par expressions exactes dans les résumés.

## 6. Ce qui reste ouvert

| Question | De qui elle relève | État |
|---|---|---|
| Pourquoi les deux tensions du fil diffèrent de 31 MeV | De la physique des hadrons, pas de la CD | Écart chiffré (R139), avec un troisième témoin du côté du réseau (R143). La note courte prévue par la feuille de route est une décision de l'auteur. Note du 22 décembre : connu et non expliqué dans les publications lues ; non tranché avec la règle publiée de la demi-largeur, et plus présenté comme établi (R151) |
| Ce qui porte le moment magnétique du nucléon dans l'image des brins | Du secteur matière de la CD | Ouvert, sans piste (R115) |
| La part forte de l'écart neutron-proton | Du réseau | La prochaine valeur au point physique tranche (R117, R118) |
| Refaire à la main ce qui est revendiqué | De l'auteur, règle 1 de la feuille de route | Liste dans `TDC.md`, §14 |
| Faire lire la note des résultats négatifs par deux physiciens | De l'auteur | Prévu par la feuille de route ; rien n'est consigné au dossier |
| Le banc d'essai de la ligne électrique | De l'auteur | Mis de côté ; peut être rouvert |

## 7. Ce que cette mise à jour ne fait pas

- Elle ne crée pas de nouvelle version du manuscrit V2.11 et ne dépose rien. L'édition de référence reste V2.11, non déposée ;
  le dépôt Zenodo reste V2.10.
- Elle ne touchait pas au titre du site, « The vacuum is a matched line », qui annonçait l'image d'origine. Décision
  du 19 décembre : le titre devient « The string is a transmission line ».
- Elle n'ajoute aucune hypothèse.

## 8. Contrôle

R142, `matter/rebuild/ds_update_2026_12.py` : les nombres cités ici sont recalculés ou relus du dossier ; les énoncés
R1 à R141 sont présents au registre ; les documents cités existent. R143, `matter/rebuild/veille_13dec2026.py` : la
revue des publications, avec la liste des 53 recherches et la conversion de la température de Hagedorn en tension. Le 13 décembre, les 95 scripts du dossier qui
tournent sans bibliothèque externe ont été relancés : tous finissent sans échec. Les 41 autres demandent une
bibliothèque de calcul absente de la session de travail et n'ont pas été relancés ce jour-là.
