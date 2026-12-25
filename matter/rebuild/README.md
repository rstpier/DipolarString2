# Reconstruction de l'objet — `matter/rebuild/`

Décision (20 novembre 2026) : reconstruire l'élément (le filament dipolaire) **de zéro**, en
partant de son énergie, pas de sa forme. Ce dossier est un front de recherche, pas une version ; il ne modifie
ni le manuscrit V2.10 ni le registre `../redraw/` (qui garde la numérotation R des étapes).

- `SPEC.md` — le cahier des charges : les trois exigences que la revue du 19 novembre impose à tout nouvel
  objet, les bornes expérimentales qu'il doit respecter (R119 : u_s > 10³ u₀ ; R120 : la tension fixe un rayon),
  et pour chaque candidat le test qui le tue.
- `A3.md` — le programme sous l'axiome d'amplitudes (décision du 21 novembre 2026) : définition,
  première confrontation (R123), les trois calculs à faire dans l'ordre, et le critère d'arrêt écrit d'avance.
- `TDC.md` — la CD comme variante de la théorie des cordes (décision du 22 novembre 2026) : les trois sens
  de « variante », la définition retenue, le dictionnaire CD ↔ cordes, le premier audit (R127) et les critères d'arrêt.
- `ds_johns_node_family.py` — R154 : le nœud de Johns, la symétrie miroir et une famille de nœuds à main. Le théorème
  d'unicité tient ; sa portée est précisée. 56/56.
- `ds_elastic_quantum.py` — R153 : l'image d'un quantum élastique, étalé ou ramassé selon l'énergie de l'interaction.
  Douze candidats à un nombre distinct de la mécanique quantique : aucun ne tient. 10/10.
- `ds_self_formed_front.py` — R152 : le front qu'une forte impulsion forme d'elle-même sur une ligne à diodes, avec un
  critère écrit avant le calcul et les pièces du calcul entier dans `R152/` (additif, code scellé, résultats,
  compléments). Le bord a un horizon ; aucune unité à pertes réalistes ne tient la loi de conversion ; issue
  CONDITIONNEL selon la règle écrite d'avance. Un front imposé de mêmes paramètres est lu par la même chaîne. Le script
  ne refait qu'un sous-ensemble, sans bibliothèque externe. 30/30.
- `ds_half_width_rule.py` — R151 : l'écart de 31 MeV devant la règle publiée de la demi-largeur, avec un critère écrit
  avant le calcul (`R151_CRITERE.md`), la lecture des publications (`R151_PUBLICATIONS.md`) et la sortie du premier
  lancement (`R151_premier_lancement.txt`). L'écart est connu des publications et n'y est pas expliqué. Sur les 21 états
  légers sans étrangeté la tension des spectres vaut 429,4 (+7,5 −7,7) MeV : 1,55 écart type sous 445 ± 6,7 MeV et 2,33
  sous 455 ± 8. Non tranché selon les seuils écrits d'avance ; l'écart n'est plus présenté comme établi. 8/8.
- `ds_glueball_closed_loop.py` — R150 : question examinée le 19 décembre, la boule de glu de BESIII, corde refermée,
  est-elle une corde dipolaire ? C'est la corde des hadrons refermée : une chaîne de dipôles sans bout libre, donc
  sans pôle ni moment d'ensemble. La boucle fermée de R120 est la corde fermée de Nambu-Goto ; son accord à 4 % avec
  la boule la plus légère du réseau est une coïncidence d'échelle, et elle ne dit rien du X(2370). 11/11.
- `ds_mass_signal_fold.py` — R149 : hypothèse examinée le 19 décembre, des masses énormes entre deux observations
  qui ralentissent le temps et replient l'espace. Exclu comme mécanisme : une masse retarde la lumière, sa gravité ne
  se propage qu'à c, il en faudrait 6,1 masses solaires pour 18 km, et elle fait un piège. Ouvert comme idée : un pont
  d'espace entre particules intriquées est une conjecture de 2013, où le pont ne transmet rien.
- `ds_entanglement_speed.py` — R148 : hypothèse examinée le 19 décembre, une intrication qui agirait à 2 c dans un
  espace échantillonné. L'image du signal est exacte et la continuité entre deux échantillons est une hypothèse ; mais
  une influence à 2 c est exclue (au moins 10 000 c mesuré, toute vitesse finie exclue par un théorème), et l'espace
  échantillonné est la maille déjà exclue. Vrai : on n'observe qu'un résultat, rien d'observable ne dépasse c.
- `ds_energy_and_vacuum.py` — R147 : hypothèse examinée le 19 décembre, la masse et le spin comme organisation de
  l'énergie, avec l'énergie et le vide pour seuls éléments. Vrai et mesuré pour les hadrons (93 % de la masse du proton,
  lien entre masse et spin des mésons) ; faux pour l'électron ; il manque un porteur, une étiquette et une règle.
- `ds_grain_to_string.py` — R146 : hypothèse examinée le 17 décembre, un grain qui devient une corde quand il file. Un
  grain seul s'aplatit et n'a aucune note ; des grains en file font la corde, exactement à la limite de la vitesse de
  la lumière, et c'est la chaîne de maillons de R131 : déjà au dossier, grains sans taille, aucun nombre nouveau.
- `ds_poincare_ten.py` — R145 : variante retenue le 13 décembre, l'orientation à la place de l'accélération. Temps,
  position, vitesse, orientation : le groupe de Poincaré, dont les deux invariants sont la masse et le spin. Les trios
  sont soudés (rotation de Thomas, mesurée) ; ce n'est pas le dix de la corde (pas de mesure invariante des distances,
  trois directions de genre temps ou un flux imaginaire) ; rien de neuf à mesurer.
- `ds_kinematic_ten.py` — R144 : compte examiné le 13 décembre, les dix dimensions comme position, vitesse et
  accélération sur trois axes plus le temps. Le compte est exact (dix grandeurs du mouvement d'un point, dix symétries
  de l'espace-temps) ; ce n'est pas le dix de la corde : la chaleur des solides compte position et vitesse, pas
  l'accélération, et la corde demande dix directions indépendantes et interchangeables.
- `veille_13dec2026.py` — R143 : revue des publications du 21 novembre au 13 décembre 2026, par 53 recherches datées
  dans les résumés d'arXiv. Aucun critère ne bouge ; un troisième témoin pour l'écart des deux tensions, la température
  de Hagedorn de la thermodynamique des hadrons (323 ± 3 MeV, soit √σ = 467 ± 4 MeV), du côté du réseau.
- `ds_update_2026_12.py` — R142 : bilan du 13 décembre 2026. Recalcule les nombres cités par la page
  `MISE_A_JOUR_CD_2026-12-13.md` (maille, repère, tension de la base, dimensions, écart des deux tensions), vérifie que
  R1 à R141 sont au registre, et, avec `--relance`, relance tous les scripts qui tournent sans bibliothèque externe.
- `ds_analogue_bench.py` — R141 : le banc fini du chemin C, simulé. 195 cellules, sonde continue, front commandé
  cellule par cellule, lecture en un point. Rectifie R140 : son « Q = 100 » vaut Qb = 277 à la fréquence des raies, et
  il faut 146 cellules, pas 75. Le seuil de pertes écrit d'avance demande Qb = 126 ; la loi se lit à 10 % sur un banc
  sans défaut, à 15 % avec des pièces à 1 %, à 30 % à 2 %. Les instants de commande comptent peu.
- `ds_analogue_line.py` — R140 : chemin C de la feuille de route, calcul C1. Simulation d'une échelle LC dont un front
  mobile abaisse la capacité : la loi de conversion par paires, exp(−2πω/κ), sort à 0,1 % sur une ligne adaptée et à
  6 % près sur la température pour une ligne à capacité seule, jusqu'à un front d'une demi-cellule ; les pertes ne
  changent pas le rapport des raies. Ce n'est plus la CD ni les cordes : un analogue d'horizon, mesurable sur une table.
- `ds_static_potential_window.py` — R139 : calcul B2, fait sur le modèle publié du potentiel statique du réseau ; avec
  la forme d'une corde il donne 454,8 MeV dans la fenêtre de 0,4 à 1,0 fm, et non 445 ; avec la dépendance à la
  fenêtre, 455 ± 8 MeV contre 423,7 ± 2,5 pour les spectres : 31 MeV, 3,65 écarts types, 2,97 avec le budget le plus
  prudent ; le niveau le plus bas du fil décroche entre 1,1 et 1,3 fm.
  Depuis R151 cet écart n'est plus présenté comme établi.
- `ds_string_relaxation.py` — R138 : la détente du fil (aplatissement publié du potentiel) appliquée à la corde
  tournante ; elle remonte la tension demandée par les spectres de 424 à 430 MeV et dégrade l'ajustement d'autant ;
  écart complet au réseau 2,9 à 3,0 écarts types contre 3,0 sans détente, seuil écrit d'avance 2 : piste exclue.
  Version cohérente : plus de rotation stable au-delà de 2,1 fm.
- `ds_pdg2026_update.py` — R137 : masses du PDG 2026 lues à la source ; 28 des 31 valeurs citées de mémoire sont
  identiques aux tables, le Δ(2420) est corrigé à 2450 MeV ; l'ajustement universel mis à jour donne
  α′ = 0,8864 ± 0,0106, soit 423,7 ± 2,5 MeV ; base à 2,6 écarts types, réseau à 3,0. Toutes les masses sont relues,
  D₂(2740)⁰ compris (2747 ± 6 MeV).
- `ds_b1_reproduction.py` — R136 : le calcul B1 refait à l'identique de l'article de 2014, lu à la source ; neuf
  familles, 38 états, pente 0,8848 contre 0,884 publié, même χ² (13,13·10⁻⁴), masses à 4 MeV près ; tension des
  spectres 424 ± 2,5 MeV ; base à 2,5 écarts types, réseau à 2,9 ; la tension du réseau va de 445 à 482 MeV selon sa
  définition.
- `veille_b3.py` — R135 : état de la littérature sur la question B3 (les deux tensions sont-elles la même ?) ;
  spectres 424 ± 2 MeV, réseau 445(3)(6) MeV, écart de deux à trois écarts types, aucune source ne tranche.
- `ds_lattice_tension.py` — R134, premier choix fait par délégation : la tension du réseau à la place de celle de la
  base ; exposant requis 6,314 ± 0,014 ; pentes de Regge trop faibles de 9 à 11 % ; aucun nombre propre à la CD ne
  reste dans la corde effective.
- `ds_effective_string.py` — R133, la corde effective étant retenue : le calcul B1 de la feuille de
  route (corde tournante à extrémités massives, six familles de mésons, pente commune 0,883 ± 0,014 GeV⁻² contre
  0,884 publié) ; domaine de 0,33 à 1,25 fm, ρ et nucléon au bord ; tension de la base dans l'enveloppe des
  trajectoires (426 ± 6 MeV) et à deux écarts types sous le réseau (445 ± 7) : ni confirmée ni exclue.
- `ds_fine_link_limit.py` — R132, le maillon infiniment fin étant retenu : la limite continue existe
  (écart en 1/M²) ; elle n'est invariante de Lorentz qu'à 26 dimensions, ou 10 avec des fermions (premier niveau sans
  masse) ; deux contre-termes ou la supersymétrie ; filament = ligne uniformément polarisée ; taille du fil
  α′(ln M + 0,82), sans valeur propre ; aucune taille d'élément.
- `ds_chain_of_links.py` — R131, la chaîne de maillons étant retenue : la corde comme chaîne de maillons
  à ressorts (bits de corde) ; fréquences exactes et pente de Regge ; ordonnée (D − 2)/24 comme énergie de point zéro ;
  un nombre fini de maillons brise l'invariance de Lorentz (cos(π/2M)) ; maillon = dipôle, chaîne = produit de
  matrices, jonction = concaténation ; chaîne = échelle LC d'impédance égale à la tension.
- `ds_calabi_yau.py` — R130, un espace de Calabi-Yau étant retenu : un quart des supersymétries ; les entiers de la
  quintique (1 taille, 101 formes, 204 cycles, χ = −200) retrouvés de trois façons sur dix variétés ; générations comme
  produit d'intersection dans le réseau des cycles (tout entier disponible) ; 52 à 410 champs sans masse à fixer ; les
  trois tores repliés (36, 0) ; χ = −6 absent d'un échantillon de 2362 configurations.
- `ds_three_groups.py` — R129, neuf dimensions d'espace en trois groupes de trois, qui ne seraient pas des
  tores : même espace que les trois tores si les groupes sont fermés et plats ; sinon un groupe vide est plat (à trois
  dimensions Riemann est une fonction de Ricci), une sphère tenue par un flux se paie dans l'espace visible (exclue),
  des groupes infinis donnent une gravité en 1/r⁸ ; reste le Calabi-Yau (χ = −200, −18, −6).
- `ds_ten_dimensions.py` — R128, après le choix de dix dimensions : spectre de la supercorde (8 + 8, 128 + 128), les
  trois tores, générations comme nombres d'intersection (3 non préféré), échelles, facteur de déformation ; deux
  rectificatifs de R127.
- `ds_as_string_variant.py` — R127 : identités (tout est ℓ_s), incohérence d'une corde fondamentale à D = 4, exclusion
  d'une corde unique hadrons + gravité, champ critique du dipôle, ligne de transmission comme boson compact.
- `limit_states_tov.py` — les états limites sous R124 (R125) : la branche des étoiles de substrat avec les deux
  facteurs de la RG restaurés (TOV, conventions A8) ; contrôle sur le système du manuscrit ; pas d'objet sombre.
- `alpha12_preferred_frame.py` — premier calcul du programme sous A3 (R124) : les paramètres de repère privilégié
  α₁, α₂, α₃ du secteur scalaire, substrat en mouvement (SymPy ; deux lectures PPN, contrôle RG) : α₁ = −8, exclu.
- `step1_saturable_selftrapping.py` — étape 1 (R122) : l'idée de départ (l'énergie élève l'impédance là où elle se
  trouve, et assez de quanta réunis se piègent) écrite comme milieu de Kerr saturable et calculée : seuil
  N_min en 3D, échelle d'énergie E_s = (u_s (ℏc)³)^{1/4}, loi de masse M = N_min^{1/4} E_s N^{3/4} (le sac), bornes
  HIBEF et Schwinger. Verdict dans `SPEC.md` §4 et dans `../redraw/BASE.md` (R122).

Méthode inchangée : chaque étape est un script autonome avec vérifications PASS/FAIL et une ligne
`RESULT: N/N PASS; 0 FAIL`, enregistrée dans `../redraw/BASE.md` avec son verdict.
