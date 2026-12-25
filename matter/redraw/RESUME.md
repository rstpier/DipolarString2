# Travaux « matière » — résumé (au 19 septembre 2026, à jour de R154)

Tout ce qui suit est calculé par des scripts (`matter/scripts/`, `matter/redraw/`), chacun avec
des vérifications PASS/FAIL ; le détail étape par étape est dans `BASE.md` (R1 à R154).
Verdicts : **dérivé** (sort des règles de la base sans nombre réglé), **conditionnel** (dépend
d'une lecture non tranchée), **coïncidence** (nombre juste, sans mécanisme), **exclu**.

## 1. Point de départ et méthode

Le manuscrit V2.9/2.10, tenu pour faux, a été abandonné comme référence ; on a redessiné la
matière à partir d'une suite d'énoncés (R1 à R16, puis les suivants), en calculant chaque fois ce
que l'énoncé impose et ce qu'il casse. Contraintes utilisées : neutralité de l'atome, absence de
rayonnement de l'électron, absence d'électron excité, LEP, masses et moments mesurés, réseau QCD
pour la tension de corde et l'écart proton–neutron.

## 2. L'image finale, en clair

- **Le milieu.** L'espace est fait de cordes dipolaires neutres (DQD), lignes bifilaires accordées
  à l'impédance du vide Z₀ ; l'accord fixe la forme de la section (carrée), pas sa taille.
- **Les brins.** Toute particule est faite de brins portant −1/3, 0 ou +1/3, trois par fermion :
  e = (−,−,−), ν = (0,0,0), u = (+,+,0), d = (−,0,0). Trois brins donnent exactement les charges
  observées et rien d'autre ; la couleur est la place du brin impair (3 arrangements pour u et d,
  un seul pour e et ν). Un brin neutre est un DQD complet.
- **Le fluide.** Ce n'est pas une onde mais un courant qui tourne (vortex) : un quantum de
  circulation par circuit fermé, sans harmonique, sans rayonnement.
- **L'électron.** Un anneau fermé où le fluide tourne dans un sens (moment magnétique μ_B, spin ½,
  pas de rayonnement, pas d'état excité) ; la moitié de sa masse est dans la circulation
  (πℏc/trajet), l'autre moitié immobile dans les trois jonctions de l'anneau. Cette moitié
  immobile retrouve l'écart propre du DQD (le « 37,1 » du manuscrit) à 3 %. **Arrêté en R100
  pour la charge** : si la charge e suit l'anneau, son facteur de forme est j₀(qR) et l'électron
  mesuré a G_E = 1 (Compton, e–p, LEP) ; la circulation d'énergie tient, la charge étalée à 386 fm
  non. **Décision R103 : l'électron électromagnétique est celui de Dirac** (point, G_E = G_M = 1,
  μ_B et g = 2 par la structure spinorielle) ; les nombres de l'anneau (S = ℏ/2, μ_B, g = 2) sont
  des identités de Compton ajustées à Dirac, et le demi-quantum πℏ par tour est l'action du
  Zitterbewegung. L'anneau reste une circulation d'énergie neutre (horloge de de Broglie).
  **Lecture champ (R104)** : l'électron est le quantum du champ du milieu ; la paire (V, I) de la
  ligne est déjà un champ à deux composantes du premier ordre, le demi-quantum est le secteur
  antipériodique de l'anneau, le mode fondamental à R = ƛ/2 avec toute l'énergie reproduit Dirac
  sans moitié statique, F = 1 par construction, μ_B et g = 2 par la structure du premier ordre.
  Il manque au milieu un doublet spinoriel sous les rotations, et l'ancre des hadrons 2πƛ
  devient une longueur posée. **R105** : les trois directions de la trame ne le fournissent pas
  (A₁ + E + T₁, spin 0 et 1 ; une trame réelle n'a pas de σ_y) ; le i vient de la circulation à
  sens unique, l'algèbre de Pauli de l'orientation de l'unité qui circule (R95) ; la moyenne sur
  les orientations donne la forme de Weyl σ·p à vitesse c/3. **R106** : sur la trame cubique de la
  base (nœud SCN de Johns), la famille complète des nœuds unitaires équivariants pour un spineur
  verrouillé à sa direction donne un cône de Weyl isotrope à v = 1/3 exactement, contre c₀ = 1/2
  pour le photon de la même trame : v_e/c₀ = 2/3, exclu (LEP, 10⁻¹¹) ; un spineur qui va à c₀ y est
  inerte (pas de −1). La trame ne porte pas à la fois le spineur et la vitesse. **R107** ferme la
  question : avec la polarisation du SCN en plus (2G + E½ + E′½), l'énumération exacte de tous les
  sous-espaces propagateurs donne encore 1/3 pour tout spineur, et 1/2 est le maximum du photon.
  **R108** : les faisceaux n ≥ 3 de la phase A ne sont pas le porteur non plus : leur doublet a une
  charge de Berry continue a(n) (0,19 ; 0,33 ; 0,43 ; 0,51 …, et variable avec le rayon), jamais ½
  par structure (n = 6 n'y est qu'à un rayon réglé), donc pas univalent sous 2π ; à Tw = 0 leur
  holonomie est l'étiquette de génération (120°), jamais π. **R110** : le 1/3 du spineur est
  universel pour tout réseau d'impulsions (identité σ·n̂ = 1 + Wigner–Eckart), le photon 1/2 ou
  1/√3 selon la trame, toujours au-dessus : ce n'est pas le cube, c'est la structure « impulsion +
  étiquette ». Les réseaux qui portent Weyl et Maxwell à la même vitesse sont des automates à pièce
  (Bialynicki-Birula, D'Ariano–Perinotti), où le photon est une paire de Weyl : le schéma DQD =
  deux brins, mère → deux filles (R3–R4, R87). **R111** : l'automate est écrit et vérifié ; Weyl et
  Maxwell y vont à la même vitesse (1,000000), Maxwell y est la paire symétrique de deux Weyl, et le
  facteur d'un axe est la paire du télégraphiste de la ligne DQD. Ce qui manque à la base est un
  nœud-pièce (Hadamard 1/√2 entre familles de lignes, quart d'onde sur la famille y) à la place du
  SCN ; doublement et isotropie au premier ordre seulement, connus, non résolus. **R112** : ce
  nœud-pièce (un coupleur hybride 3 dB monté en circulateur) ne se dérive pas de C1–C5 : il est
  de symétrie T_h (pyritoédrique, achiral) et non O_h, non réciproque par nœud (impair sous T,
  cône symétrique au premier ordre seulement), et son quart d'onde est un déphasage physique
  (non jaugeable) contre A5 ; l'alternance de l'ordre entre sites détruit le cône.
- **Les générations.** μ = e + 4 brins neutres (7), τ = e + 8 (11) ; les masses suivent
  m = m_e(n/3)^{2π} à 1 % (exposant épinglé par les données à 0,15 %, unique parmi les constantes
  simples), mais la structure exacte est celle de Koide : le vecteur des racines de masse fait
  45° avec la diagonale (moitié commune, moitié dans les différences) et tourne de 2/9 rad,
  exact à 10⁻⁵ ; la loi de puissance donne déjà 0,220 rad (1 %). Le 2/9 est aussi le produit
  des charges u et d, sans mécanisme qui en fasse un angle.
- **Les quarks et les nucléons.** Un quark est le même anneau à trois brins, à l'échelle
  ℓ₁(9) = 0,81 fm : 254 MeV chacun ; un nucléon en a trois (763 MeV immobiles, la seule partition
  des 9 brins qui marche) plus une circulation d'anneau qui porte le spin et le moment. Le neutron
  est un proton avec une boucle négative de type électron accrochée par un joint.
- **Les mésons.** Des anneaux fermés de 4 à 6 brins à r_e/2 : 140 MeV pour le pion.
- **Les forces.** La force nucléaire est la jonction pôle à pôle (2 MeV à 0,7 fm, l'échelle du
  deutéron) ; la tension forte est l'énergie d'un quantum de circulation par unité de trajet,
  πℏc/ℓ₁(9)² = 939 MeV/fm, soit √σ = 430 MeV, au centre de l'ancienne bande du réseau (420–440) ;
  la détermination 2+1 saveurs au point physique de 2024 donne 445 ± 7, à 2,2σ (R117).

## 3. Ce qui est dérivé

Sans paramètre supplémentaire ajusté, conditionnellement aux entrées α, m_e, l'exposant 2π,
le compte nucléonique 9 et la section du ruban ; 2π et 9 sont des entrées structurelles non dérivées.

| résultat | valeur | mesuré / réseau | écart |
|---|---|---|---|
| spectre de charge des fermions | {0, ±1/3, ±2/3, ±1} | idem | exact |
| masse du muon, du tau : forme C₃ (Koide) avec a² = 2\|b\|² et φ = 2/9 **posés** (R76) | 105,66 ; 1777,0 MeV | 105,66 ; 1776,9 | 10⁻⁵ ; 7·10⁻⁵ |
| (l'échelle (n/3)^{2π} n'est plus une loi de masse : approximation à 1 %, exclue par l'absence de 4e génération, R73/R76) | 104,8 ; 1794 | | −0,8 % ; +1,0 % |
| pion (anneau fermé) | 2m_ec²/α = 140,05 MeV | 139,57 | +0,3 % |
| tension forte √σ | 430 MeV | 420–440 ; 445 ± 7 (2024) | centre ; 2,2σ |
| écart neutron–proton, part forte | 2,47 MeV | 2,52 ± 0,29 | dans l'erreur |
| écart neutron–proton, total | 1,27 à 1,35 MeV | 1,293 | −2 à +4,5 % |
| rayon de charge du proton (charges aux bouts des bras) | 0,81 fm | 0,84 | −3 % |
| Δ − N (trois fois la circulation d'anneau) | 250 à 336 MeV | 294 | ±15 % |
| force nucléaire (tri-jonction) | 2 MeV | deutéron 2,2 | 10 % |

## 4. Ce qui est conditionnel ou coïncidence

- L'électron (R103) : μ_B, S = ℏ/2 et g = 2 sont des identités du choix (R = ƛ, E_circ = m/2,
  q = e), pas des sorties ; g = 2 est une entrée (Dirac). La moitié statique en trois jonctions
  (R54) est une identité qui définit D = 6ƛ/π² ; l'accord avec le « 37,1 » du manuscrit (2,8 %)
  est une coïncidence.

- La largeur du ruban (w = 6ƛ/π² depuis les trois jonctions) : l'écart p–n n'y est sensible qu'à
  un facteur 2 près (±11 %) ; la forme du pôle (bouchon) vient du mécanisme d'entassement pris
  tel quel.
- Le rayon de l'anneau du nucléon, 0,67 fm : égal à √3 fois le rayon de circuit à 0,1 %, et
  l'enveloppe de trois circuits tangents vaut r_p à 0,6 % ; sans mécanisme. R113 : S = ℏ/2 ne
  peut pas le fixer (identité d'un quantum sur un cercle, à tout rayon ; circulation collective
  des trois circuits à tout écartement ; aucun extremum d'énergie) ; et si les circuits de quark
  sont des cercles (ℏ/2 chacun), l'anneau séparé doit porter un nombre pair de quanta, ce qui le
  met à 1,34 fm, hors du proton, ou écarte N et Δ de 10 %. R114 : à 1,34 fm la règle de la base
  donne μ_p = 6,4 μ_N (+129 %) ; le moment ne fixe que Q R = 0,587 fm·e, et les 0,44 e qu'il exige
  à ce rayon dépassent à eux seuls le rayon de charge du proton (r_p ≥ 0,89 fm) : exclu ; l'image
  de la charge circulante sur l'anneau n'a le rayon de charge à aucun rayon (0,66 fm à 0,672).
  R115 : les circuits de quark à R_c donnent le rapport −3/2 avec les poids de SU(6) mais μ_p à
  −34 %, ou μ_p à 1 % avec des poids qui ne font pas un spin ½ ; ce qui porte le moment du nucléon
  est ouvert, seul le rapport −3/2 tient.
- m_p = 4ℏc/r_p à 0,05 % ; le muon à 0,79 fm et 1,09 fm pour les brins + et − ; μ(Δ⁺⁺) = 6,4 μ_N.
- Le neutron sort 1,5 à 7 % trop lourd ; le spin est compté à la fois par circuits et par anneau.
- Un espace dynamique (R57) : des DQD du vide qui circulent donneraient à l'électron son
  quantum par héritage, au prix d'une énergie du vide 10³³ fois la cosmologique ; l'expansion du
  milieu et le confinement par le milieu sont exclus.
- La corde de Nambu–Goto (R120) : avec σ = πℏc/ℓ₁(9)², la part statique 763 MeV est la masse de la corde à J = ½
  (identité de définitions) et l'anneau de 176 MeV est son ordonnée de Regge ; la pente 0,859 GeV⁻² est en tension
  (−3 à −10 %) ; la boucle fermée a un rayon, 0,13 fm, et une masse, 2 × 763 MeV (identité), non revendiquée.

## 5. Ce qui a été exclu en route

Nucléons et quarks sur l'échelle des leptons ; masses par comptes de brins ; « un joint = un
nombre » ; l'enroulement comme mécanisme de force ; le tube de flux dans la base telle qu'écrite ;
une densité de charge fixe du fluide ; la charge de vortex 5,85 e comme charge qui circule ; les
pôles libres et l'onde stationnaire (pas de moment, rayonne, harmoniques) ; l'épingle fermée (30 %
du moment) ; le mode transverse à 4 MeV (artefact de la lecture onde) ; la lecture « déformation »
de l'exposant ; **la charge e portée par l'anneau de 386 fm** (R100 : F = j₀(qR), G_E = 1 mesuré).

## 6. Ce qui reste à fournir

**Verdict R100–R101 (critère fixé avant le calcul).** Le facteur de forme de la charge
du modèle est j₀(qR) dans ses trois lectures (⟨r²⟩ = 0,12 à 1,0 ƛ²) ; l'électron mesuré a G_E = 1
(Compton au %, e–p au %, LEP < 10⁻³ fm), et son terme de Darwin ¾ƛ² est la normalisation m/E d'un
point, pas une taille : la cible de R89 (334 fm) est retirée, les 15 % manquants n'étaient pas la
question. Rien dans la base ne rend la charge ponctuelle (l'orientation de Bloch ferme la direction
axiale, l'instantané exige des états excités absents). **La représentation de l'électron comme
charge e portée par l'anneau de 386 fm s'arrête.** L'hydrogène de la base est aveugle (périhélie
à 68 R, coquille) ; avec la fonction d'onde importée l'anneau déplace le 1S de 200–230 GHz contre
8 GHz d'excès mesuré. Ce qui ne dépend pas de la position de la charge tient : spectre de charge
des brins, masses par circulation d'énergie, nucléon, chaîne d'orientation. **Et μ_B n'a plus de
source (R102)** : un moment de Bohr par boucle de charge e exige R ≥ ƛ à v ≤ c (borne de Lorentz,
exacte), la diffusion exige R < 0,05 fm ; le facteur de forme magnétique de la boucle à ƛ vaut
7·10⁻⁷ à 1 GeV/c contre 1 mesuré ; l'électron de Dirac a G_E = G_M = 1 exactement, charge et
moment ponctuels, taille ƛ cinématique. À décider par l'auteur : un moment sans courant de charge,
ou la structure de Dirac. C'est le point exact où la base et l'électron de Dirac se séparent.
**Décidé (R103) : la structure de Dirac.** Le secteur électron de la base est une reformulation
de Dirac avec une boucle que la diffusion exclut ; ce qui reste à la base est ailleurs : brins,
générations (Koide, conditionnel), quarks et nucléon, tension forte, force nucléaire, loi de fuite
(identité avec G_F). La consolidation doit porter là.
**Après R104** : la lecture « quantum d'un champ universel » est cohérente avec tout ce qui précède et
donne l'électron de Dirac (ƛ/2, 2mc²/ℏ, L_z = ℏ/2, F = 1, g = 2) au prix d'une addition unique,
un doublet du milieu qui tourne comme un spineur avec la direction de propagation (R105) ; en
retour l'ancre hadronique 2πƛ n'est plus dérivée de l'électron mais posée. R105 : ce doublet
n'est pas dans les directions de la trame (spin 0 et 1 seulement, pas de σ_y dans une trame
réelle) ; il est dans l'orientation des excitations à sens unique, et leur moyenne a la forme de
Weyl σ·p à vitesse c/3. R106 a écrit la règle de nœud : la famille complète des nœuds
unitaires équivariants sur la trame cubique de la base transporte le spineur verrouillé
isotropiquement à v = 1/3 exactement, le photon (SCN) allant à 1/2 : v_e/c₀ = 2/3, exclu par le LEP
à 10⁻¹¹ ; le spineur inerte va à 1/2 mais sans −1. R107 : avec la polarisation du SCN, même
résultat, par énumération exacte de tous les sous-espaces propagateurs (1/3 pour tout spineur,
1/2 maximum pour le photon, deux constantes de groupe de la trame cubique). **La trame cubique ne
peut pas porter à la fois le spineur et la vitesse de la lumière** : le champ électronique n'est
pas une excitation de cette trame, ou un mécanisme absent partage le nœud. R108 : les faisceaux
n ≥ 3, seule autre structure de la base, ne portent pas de spineur (charge de Berry continue,
jamais ½ par structure ; holonomie de génération à Tw = 0). **La base n'a plus de porteur candidat
pour un spineur à la vitesse de la lumière.** R110 : aucun réseau d'impulsions n'en aura, le 1/3 du
spineur est une identité ; le porteur possible est un automate à pièce dont le photon est une paire
de Weyl, ce qui est le schéma même du DQD. R111 l'a écrit : Weyl et Maxwell à la même vitesse, le
photon comme paire, la ligne DQD comme facteur d'axe ; la cible est nommée, le nœud-pièce
(diviseur 1/√2, quart d'onde). R112 : il ne se dérive pas des axiomes ; il exige trois
changements nommés au croisement (symétrie T_h au lieu de O_h, non-réciprocité, déphasage réactif
d'un quart d'onde contre A5). Le secteur hadronique, qui n'en dépend pas, est
consolidé en un chapitre et un calcul (R109, `HADRONS.md`, `hadron_sector.py`) : des rapports à
1–3 % avec deux entrées structurelles (9, 2π) et un nombre non fixé (le rayon de l'anneau). R113 a
cherché si S = ℏ/2 sur la circulation collective des trois circuits fixe ce rayon : non, c'est une
identité vraie à tout rayon et à toute géométrie, sans extremum d'énergie ; √3R_c reste une
coïncidence, et le compte des quanta (quatre circuits circulaires → anneau pair → 1,34 fm) est un
point à trancher. R114 a posé l'anneau à 1,34 fm : μ_p = 6,4 μ_N avec la règle de la base, et la
charge que le moment exige (0,44 e) dépasse à elle seule r_p : exclu ; le compte pair, μ_p et r_p
ne laissent aucun anneau chargé tournant à c. R115 a épuisé l'autre porteur, les circuits de quark
à R_c : le rapport −3/2 avec SU(6) mais la grandeur à −34 %, ou la grandeur à 1 % sans spin ½ ; le
moment du nucléon est ouvert. R116 a testé une lecture des deux entrées (2π comme tour du cercle
unité, 9 comme carré de 3) : l'adaptation à Z₀ fixe des rapports transverses (e^π, e^{2π}), jamais une
puissance du compte de brins ; 2π reste reparamétré, 9 = 3 × 3 est déjà le compte de la base.
R117 a confronté les deux meilleurs nombres aux déterminations de 2024–2026 : √σ = 430 est à 2,2σ du
445 ± 7 du réseau 2+1 saveurs ; la coupe QCD/QED de m_n − m_p suit le réseau BMW (0,2σ) et contredit
les déterminations dispersives (GLR 3,7σ, règle de somme de septembre 2026 ~8σ), qui contredisent
aussi le réseau : en tension, pas tué ; la prochaine valeur réseau au point physique tranche.
R118 (veille du 1er novembre 2026) : rien de neuf sur aucun critère ; nuance : la coupe QCD/QED
dépend du schéma de séparation, seul le total (1,27–1,32 contre 1,2933 MeV) est un test sans
schéma.
R119 (veille du 21 novembre 2026) : deux choses bougent. √σ : la base (σ = 0,185 GeV²) est la tension
phénoménologique de Regge–Cornell (0,18–0,19 GeV²) et se trouve sous toute la bande réseau à quarks
dynamiques (445 ± 7 vérifiée, 2,2σ ; 458–481 citées, 4–7σ) : la formule doit dire quelle tension elle
vise. Première borne de laboratoire sur un excès de non-linéarité du vide à basse énergie (European
XFEL, champ sombre, 7·10⁴ × QED à 116 eV) : pour toute lecture Z(u) = Z₀(1 + u/u_s), u_s > 10³ u₀. Le
reste (r_p résolu vers le petit rayon, m_n − m_p, α, τ, ν, PBH, GWTC-5.0, LRD) ne bouge aucun critère.
R120 (corde de Nambu–Goto avec la tension de la base) : la règle « un quantum par circuit » est cette corde
à J = ½ (√(πσ) = πℏc/ℓ₁(9) = 763 MeV, identité) ; l'anneau de 176 MeV est l'ordonnée de Regge α₀(N) = −0,26 ;
la pente α′ = 1/(2πσ) = 0,859 GeV⁻² est sous toutes les trajectoires mesurées (ρ : −3 % ; N, Δ : −7 à −10 %),
hors de la fenêtre de l'exposant, même sens que √σ sous le réseau ; avec une tension la boucle fermée a un rayon
(0,13 fm, 1,5 GeV pour le demi-quantum : le fonctionnel minimal de la reconstruction) ; le terme de Lüscher
(−64 MeV) sort la part statique des 770–813 MeV que μ_p exige. Pas de découverte.
R121 (le coût d'un déplacement pris comme l'énergie d'une masse, les 3 + 3 dimensions de stockage) : ½LI² et q²/2C
sont les deux énergies d'une même coordonnée, donc trois oscillateurs LC internes, pas six dimensions ; le
fondamental gelé est le Zitterbewegung (identité, à L et C réajustés dix fois sous ceux du modèle) ; les niveaux
excités (612, 713 keV…) sont exclus. Le « 10 = 3 + 3 + 3 + 1 » se réduit à un point avec un oscillateur gelé.
R122 (étape 1 de la reconstruction, `matter/rebuild/`) : l'idée que l'énergie élève Z et qu'assez de quanta se
piègent, écrite comme milieu de Kerr saturable, donne un seuil universel Ñ_min = 158/√x_s et la loi de masse du
sac M = Ñ_min^{1/4} E_s N^{3/4} ; avec la borne HIBEF (E_s ≥ 2,3 MeV) le lump le plus léger pèse ≥ 46 MeV,
l'électron est exclu (facteur 6·10⁴ en u_s), un nucléon exige E_s ≈ 120 MeV, l'échelle du sac, 10¹⁰ u₀ ; toute
non-linéarité qui piège agit au-delà de Schwinger. Le mécanisme est juste, mais ce n'est pas l'électron et c'est
le sac pour les hadrons ; décision proposée dans `matter/rebuild/SPEC.md` §5.
Décision (21 novembre 2026) : l'axiome d'amplitudes est adopté (A3 de la note du 9 octobre ; A9 dans la
numérotation du manuscrit) ; le programme devient une ontologie pour les champs quantiques, dont la question est ce
que le milieu ajoute (`matter/rebuild/A3.md`). R123 (première confrontation) : sous A3 le photon porte la
dispersion du réseau et LHAASO exclut ℓ₁ comme pas (10¹⁵ ; pas < 10⁻²⁷ m) ; la trame cubique ne porte pas
l'électron comme quantum (2c/3) ; le point zéro d'un réseau à ℓ₁ vaut 10³² ρ_Λ (A8 obligatoire). Reste : les
rapports hadroniques, les états limites gravitationnels, ℓ₁ comme longueur de Compton ; premier calcul : α₁, α₂.
R124 (premier calcul du programme sous A3 : α₁, α₂) : le secteur scalaire tel qu'écrit est une métrique diagonale
dans le repère du substrat ; pour une masse en mouvement il n'a aucun g₀ᵢ alors que la RG et les pulsars exigent
−4v_iU : α₁ = −(4γ + 4) = −8 sans paramètre libre (deux lectures PPN, deux variantes du potentiel, contrôle RG à
zéro), α₂ = −1 ou 0, α₃ = −3 ou −4, contre |α₁| < 4·10⁻⁵ : EXCLU de 2·10⁵. Critère d'arrêt (1) d'A3.md déclenché :
le milieu à repère est mort en gravitation ; la sortie par le bootstrap vers la RG le rend inobservable. Problème
ouvert n° 6 du manuscrit résolu, négativement ; les états limites (intérieur sur ce secteur) sont à réexaminer.
R125 (les états limites sous R124) : la branche des étoiles de substrat réintégrée avec les deux facteurs de la RG
(TOV, conventions A8 inchangées ; contrôle : le système du manuscrit redonne 1,29·10⁶, 14,8, 0,82) existe encore
mais M_crit = 3,9·10⁵ M☉ (× 0,30) et la compacité maximale stable est 0,31 < 2/3 : aucun objet sombre sans
horizon, surface à 1 + z = 1,2, coupure à log M = 5,59 ; chaque facteur seul suffit (0,40 ; 0,53) ; le 0,82
newtonien dépasse la borne des sphères de rayonnement (0,49). Les effondrements gelés tenaient à c_eff → 0 du
secteur scalaire : sans lui, horizon en temps propre fini ; les falsificateurs 1–3 du manuscrit perdent leur base.
Les trois critères d'arrêt d'A3.md ont joué : de la CD restent les rapports hadroniques et les résultats négatifs.
Consolidation (21–22 novembre 2026) : paquet `v2.11/` — manuscrit V2.10 avec erratum E1–E12 appliqué sur place
(`ERRATUM.md`), note des quatorze résultats négatifs (`negative_results/`), `verify_v2_11.py`.
Suite (22 novembre 2026) : `FEUILLE_DE_ROUTE_2026-11-22.md` à la racine — ce qu'on emporte, cinq règles, trois chemins
(théorie des cordes pour comprendre ; corde hadronique effective ; gravité analogue sur ligne de transmission).
R126 (chasse aux trouvailles, « look-elsewhere ») : 2186 expressions simples de la base (224 par décade) contre
44 grandeurs mesurées ; chaque cible a un accord au pour-cent, les formules de la base ont des probabilités locales
de 0,02 à 0,8, le meilleur accord du tableau (Σ⁺ à 0,002 %, sans sens) tombe à 0,14 après correction du nombre de
cibles : aucune trouvaille ; la précision des rapports hadroniques n'est pas en elle-même un signal.
Décision (22 novembre 2026) : Dipolar String change de direction ; le projet est réorienté vers la théorie des
cordes, le filament étant relu comme corde relativiste (`matter/rebuild/TDC.md`). R127 (premier audit) : avec la
tension de la base, α′ = 0,86 GeV⁻² et ℓ_s = 0,183 fm, et toutes les longueurs de la CD « corde » sont ℓ_s ; une corde
fondamentale à quatre dimensions est incohérente (ordonnée 1/12 au lieu de 1 ; 26 ou 10 dimensions requises) ; une
seule corde pour les hadrons et la gravité est exclue de 10³⁸ ; le dipôle-corde a un champ critique 7·10⁵ fois
au-dessus de Schwinger ; la ligne du vide est un boson compact de rayon R²/α′ = 1/(2α), la dualité T est l'échange
L ↔ C (identités) ; « 3 + 3 » dédouble trois dimensions, il n'en fait pas six. Reste une corde effective hadronique
dont le seul nombre propre est la tension : les chemins A et B de la feuille de route.
Décision (22 novembre 2026) : dix dimensions. R128 : la CD devient la supercorde de type IIA sur trois tores avec des
D6-branes sécantes (Zwiebach, chapitre 21) ; spectre 8 + 8, 128 + 128 (spin ½ acquis, au prix de la supersymétrie) ; le
compte 1 + 3 + 3 + 3 se transpose (trois tores) ; les générations sont des nombres d'intersection, où 3
n'est pas préféré (0 % à 14 % selon la plage) ; ℓ_s < 2,5·10⁻²⁰ m, les longueurs de la base ne sont pas des longueurs
de corde ; la tension des hadrons exige un facteur de déformation de 10⁻⁴ à 10⁻¹⁹. Rectificatifs de R127 : l'exclusion
« une corde pour hadrons et gravité » ne vaut qu'en espace plat ; le compte 3 + 3 se transpose. Verdict : construction
connue, nombres choisis, paramétrisation ; un cas de la théorie des cordes, pas une variante.
Précisions examinées (22 novembre 2026) : neuf dimensions d'espace en trois groupes de trois, probablement pas des
tores. R129 : fermés et plats, les trois groupes sont le même espace que les trois tores, regroupé ; des
objets alignés sur les groupes donnent une génération au plus, trois demandent un biais ou une symétrie d'ordre 3
(3, 9, 27 points fixes : la place du « 3ⁿ »). Pas des tores : en trois dimensions la courbure est fixée par le contenu,
donc un groupe vide est plat (un tore ou l'un de ses neuf replis) ; un groupe tenu par un flux est une sphère, exclue
comme dimension cachée (couplage multiplié par e tous les R/√2, ou courbure visible de même rayon ; la solution exacte
à trois groupes de trois, AdS₃ × S³ × S³ × S¹, n'a que deux dimensions d'espace visibles) ; des groupes infinis donnent
une gravité en 1/r⁸. Reste le Calabi-Yau, où les deux groupes cachés sont entrelacés et où trois générations sont un
nombre topologique choisi (χ = ±6). Paramétrisation.
Décision (22 novembre 2026) : Calabi-Yau. R130 : supercorde de type IIA sur une variété de Calabi-Yau avec des
D6-branes sur des cycles de dimension trois. Le choix est cohérent et ne coûte rien à l'espace visible ; il garde un
quart des supersymétries et deux groupes cachés, une base et un tore dont la forme varie et se pince. On n'y calcule
que des entiers (quintique : 1 taille, 101 formes, 204 cycles, nombre d'Euler −200, retrouvés de trois façons) ; les
générations sont un produit d'intersection où tout entier est disponible ; la règle du nombre d'Euler appartient à la
corde hétérotique, sans corde ouverte donc sans dipôle, et −6 est absent d'un échantillon de 2362 espaces ; les masses
dépendent d'une métrique sans expression connue ; le choix ajoute 52 à 410 champs sans masse à fixer. Complément à
R128 : son exemple à trois générations ne ferme pas seul son bilan de charge. Verdict : paramétrisation, plus large
que R128.
Décision (22 novembre 2026) : la chaîne de maillons. R131 : la corde écrite comme une chaîne de maillons liés par des
ressorts (bits de corde, Giles et Thorn 1977). Le filament dipolaire y a sa place exacte : le maillon est un dipôle, la
chaîne un produit de matrices, la jonction bout à bout une concaténation, et la chaîne est une échelle LC dont
l'impédance est la tension. Ses modes lents redonnent la pente de Regge ; son énergie de point zéro redonne l'ordonnée
(D − 2)/24, le 1/12 de R127 B. Mais un nombre fini de maillons brise l'invariance de Lorentz (rapport cos(π/2M)) :
cinq maillons par fermi, la taille des longueurs de la base, donnent 5 % d'écart, et les tests d'isotropie en exigent
plus de 10¹⁴ par nucléon. Verdict : écriture connue de la corde, aucun nombre nouveau, maillon de taille finie exclu.
Décision (22 novembre 2026) : le maillon infiniment fin. R132 : c'est la limite continue de la chaîne, la corde.
L'écart tombe comme 1/M². La limite n'est invariante de Lorentz que si le premier niveau, qui a les D − 2 états d'un
vecteur sans masse, est sans masse : 26 dimensions, ou 10 avec des fermions ; le choix de dix dimensions (R128) devient
une conséquence pour une corde valable à toute longueur, une corde effective longue restant permise à quatre. Elle
demande deux contre-termes exacts ou la supersymétrie. Le dipôle élémentaire n'a plus ni taille ni moment : le filament
est une ligne uniformément polarisée. Le fil n'a pas de taille propre : α′(ln M + 0,82) par dimension, la loi du
rétrécissement de Regge et de l'élargissement du tube de flux, où le seul nombre est la tension. Verdict : il n'y a pas
d'élément à caractériser ; aucun nombre nouveau.
Décision (22 novembre 2026) : la corde effective. R133 : c'est la corde à quatre dimensions, valable quand elle est
longue, la théorie établie des tubes de flux, et le chemin B de la feuille de route, dont le premier calcul est fait
(corde tournante à extrémités massives). Pente commune de six familles de mésons : 0,883 ± 0,014 GeV⁻², à 0,2 % de la
valeur publiée (0,884). La pente varie de 20 % d'une famille à l'autre ; la tension de la base (430,3 MeV) est dans
l'enveloppe des trajectoires (426 ± 6 MeV) et à deux écarts types sous le réseau (445 ± 7) : ni confirmée ni exclue,
et R120 est à nuancer. Domaine : de 0,33 fm à la brisure vers 1,25 fm ; le ρ (0,45 fm) et le nucléon (0,56 fm) sont à
son bord, la « part statique » de la base n'est pas contrôlée. Ce choix réduit le projet aux hadrons. Restent B2 et la
recherche bibliographique de B3.
Délégation (22 novembre 2026) : les choix de physique sont faits par l'assistant,
consignés et révocables ; publication, dépôt, mention et calendrier restent à l'auteur. R134 : la tension de la corde
effective est celle du réseau, 445 ± 7 MeV ; la formule de la base est retirée comme prédiction (2π devrait valoir
6,314 ± 0,014) ; il ne reste aucun nombre propre à la CD dans cette lecture ; les pentes de Regge sortent alors trop
faibles de 9 à 11 % (2,7 et 3,6 écarts types) ; la table des hadrons n'est pas remise à l'échelle. R135 : recherche
bibliographique partielle sur B3 ; spectres 424 ± 2 MeV, réseau 445(3)(6) MeV, écart de deux à trois écarts types ;
aucune source ne confronte directement les deux ; une piste publiée, l'aplatissement du potentiel, est à lire.
La chaîne des adoptions est close.
Autorisation (22 novembre 2026) : téléchargement depuis arXiv. R136 : les articles sont lus à la source et le calcul
B1 est refait à l'identique de celui de 2014 : neuf familles, 38 états, pente 0,8848 contre 0,884 publié, même χ²
(13,13·10⁻⁴), les 38 masses calculées à 4 MeV près. La tension des spectres vaut 424 ± 2,5 MeV ; celle de la base en
est à 2,5 écarts types, celle du réseau à 2,9. La tension du réseau dépend de sa définition : 445 MeV dans le modèle
qui traite la brisure, 467 à 482 MeV dans des ajustements sous 1 fm ; son terme en 1/r vaut 1,66 fois celui d'une
corde. La piste publiée de l'aplatissement vient d'un autre modèle et ne compare pas au réseau : B3 n'est pas
tranchée et se pose des deux côtés. Rectificatifs de R133 : l'ajustement publié porte sur neuf familles, pas six ; la
base est à 2,5 écarts types dans cet ajustement.
Autorisation (22 novembre 2026) : téléchargement depuis le PDG. R137 : les masses de l'édition 2026 sont lues à la
source. Sur 31 états cités de mémoire, 28 sont identiques aux tables ; le Δ(2420) est corrigé à 2450 MeV, ce qui
ramène la pente de sa famille de 0,92 à 0,89 (rectificatif de R120 et R133). L'ajustement universel refait avec les
masses de 2026 ne bouge pas : α′ = 0,8864 ± 0,0106, tension des spectres 423,7 ± 2,5 MeV ; la base est à 2,6 écarts
types, le réseau à 3,0, au seuil de la feuille de route sans le franchir de façon établie. Toutes les masses sont
relues, D₂(2740)⁰ compris (2747 ± 6 MeV).
Choix délégué (22 novembre 2026) : appliquer la détente publiée à la corde tournante. R138 : relue à la source, la
détente du fil ne vaut que 1,9 % à 1,18 fm et 4,4 % à 1,6 fm ; les 40 % ne sont atteints qu'au-delà de 3 fm. Appliquée
à l'ajustement des neuf familles, elle remonte la tension demandée par les spectres de 423,7 à 430,1 MeV (434,2 si la
force est prise comme la dérivée de l'énergie) et dégrade l'ajustement de 2,0 à 2,5 écarts types : l'écart complet au
réseau reste à 2,9 et 3,0 écarts types, contre 3,0 sans détente, pour un seuil écrit d'avance de 2 ; il monte à 3,8 dans
une variante de la version cohérente, dont les nombres sont fragiles. La piste est exclue
comme explication de l'écart ; les spectres ne demandent pas de détente (γ toléré jusqu'à 0,36 à 0,41 à deux écarts
types, pour 0,40 publié). Fait nouveau, sans lien avec la CD : dans la version cohérente, un fil tournant n'a plus de
rotation stable au-delà de 2,1 fm, et la trajectoire des mésons légers s'arrête à J = 6. Rectificatif de R136 : le
mécanisme n'a pas « la bonne taille » pour la corde tournante (24 MeV sur les 115 qu'il faudrait pour l'a₄).
Choix délégué (22 novembre 2026), critère écrit avant le calcul : B2. R139 (23 novembre) : l'article du réseau ne publie
pas ses points, seulement son modèle ; relu et contrôlé par ses deux distances de brisure, ce modèle est ajusté avec la
forme d'une corde. Dans la fenêtre de 0,4 à 1,0 fm il donne 454,8 MeV et non 445 : la tension du réseau dépend de 10 MeV
de la forme ajustée, et sous 0,43 fm aucune corde ne tire comme le réseau. Avec la dépendance à la fenêtre, 455 ± 8 MeV,
contre 423,7 ± 2,5 pour les spectres : écart de 31 MeV, 3,65 écarts types, au-dessus du seuil de 3 écrit d'avance ; 2,97
avec l'enveloppe des familles du côté des spectres. La base, 430,3 MeV, est entre les deux, compatible avec aucune. Le
même modèle montre que le fil ne se détend pas lentement : son niveau le plus bas tire à 96 % à 1,0 fm et à 16 % à
1,3 fm. Aucun nombre de la CD n'entre dans ce calcul.
Contrôle du 22 décembre (R151, plus bas) : avec la règle publiée de la demi-largeur cet écart vaut 1,55 et 2,33 écarts
types ; il n'est plus présenté comme établi.
Décision (27 novembre 2026) : lancer sans attendre la simulation, premier pas du chemin C de la feuille de
route. R140 : une échelle de bobines et de condensateurs dont un front mobile abaisse la capacité ; une petite
onde plus lente que le front ne peut pas le traverser, c'est un horizon, et elle est convertie en deux raies. La
théorie des trous noirs donne leur rapport, exp(−2πω/κ). La simulation le retrouve à 0,01 % près à basse fréquence et
6 % à huit unités de ω/T sur une ligne adaptée ; sur une ligne à capacité seule, celle d'un banc à varicaps, la même
loi sort avec une température 3 % plus haute, et elle tient jusqu'à un front d'une demi-cellule. Les pertes ne changent
pas le rapport des raies ; avec Q = 100 et 90 cellules elles laissent 24 % de leur niveau. Aucune mesure de cette loi
n'a été trouvée sur une ligne électrique ; deux mesures voisines existent (2003, 2026). Limite : le front simulé est
imposé de l'extérieur ; le banc fidèle commande les diodes cellule par cellule et reste à simuler avant tout achat.
Rien de ceci ne porte sur le vide ni sur la CD.
R141 : ce banc, simulé. 195 cellules, une sonde continue, le front commandé cellule par cellule, la tension lue en un
point. Deux rectificatifs de R140 : son « Q = 100 » était compté à une fréquence 2,77 fois plus basse que celle des
raies et vaut Qb = 277 pour un monteur ; et il faut 146 cellules, pas 75, parce que la raie basse suit le front de
près. Avec des bobines dont la résistance monte comme la racine de la fréquence, les raies sont 4 fois plus faibles
pour Qb = 200, 18 fois pour Qb = 100, 290 fois pour Qb = 50 : le seuil de 10 écrit d'avance demande Qb = 126. Sur un
banc sans défaut la loi se lit à 10 % près, à condition de compter une troisième onde, à la porteuse, que la coupure
de la sonde fait naître. D'un banc à l'autre la lecture bouge de 15 % avec des pièces à 1 %, de 30 % à 2 %, d'un
facteur 2 à 5 % ; les instants de commande, eux, comptent peu. Voir les deux raies est à la portée d'un banc ;
vérifier la loi à 10 % demande 195 cellules appariées à 1 % et des bobines peu résistives. Le banc n'est pas chiffré.
Décision (27 novembre 2026) : le chemin C est mis de côté. Ce n'est pas une découverte : la loi est de
Hawking, l'analogie sur une ligne date de 2005, et le même effet a déjà été mesuré sur un écoulement d'eau et dans un
gaz d'atomes froids. R140 et R141 restent au dossier. R152 (24 décembre) : le front qu'une forte impulsion forme
d'elle-même sur une ligne à diodes a bien un horizon, mais aucune des unités à pertes réalistes n'y tient la loi ;
issue CONDITIONNEL selon la règle écrite d'avance ; un front imposé de mêmes paramètres, lui, est lu par la même
chaîne. Le chemin C reste de côté. R153 (25 décembre) : l'image d'un quantum élastique, étalé ou ramassé selon
l'énergie de l'interaction, décrit la dualité mais ne donne aucun nombre propre : ses lectures littérales sont
exclues par des mesures, les autres redonnent la mécanique quantique. R154 (25 décembre) : relecture du
théorème d'unicité du nœud de Johns ; il tient, unique sous la symétrie complète du cube ; sous les rotations
seules il existe une famille de nœuds à main, moins précis et qui perdent la loi de Gauss.
Mise à jour de la CD (13 décembre 2026), au vu de ce que le travail a établi. R142 : bilan. La
page `MISE_A_JOUR_CD_2026-12-13.md`, à la racine, redit en un seul endroit ce que le modèle est devenu. L'image
d'origine, le vide comme réseau de lignes accordées, est fermée par trois mesures : la maille (10¹⁵), le repère (2·10⁵),
l'électron ponctuel. Relue comme corde, la CD ne garde aucun nombre propre : en dix dimensions un cas de la théorie des
cordes, en quatre la corde effective des hadrons avec la tension du réseau ; une lecture, pas une théorie. Le travail
laisse une méthode, quatorze résultats négatifs et un écart de 31 MeV entre deux tensions du fil des hadrons, qui ne
doit rien à la CD (lecture revue en R151). Les 95 scripts qui tournent sans bibliothèque externe ont été relancés : tous passent ; 41 demandent
numpy ou scipy. Aucun énoncé nouveau, aucune découverte.
R143 : seconde moitié de la mise à jour, la revue de ce que d'autres ont publié du 21 novembre au 13 décembre, par 53
recherches datées dans les résumés d'arXiv. Aucun critère du dossier ne bouge : rien sur la non-linéarité du vide,
Lorentz, les sursauts de trous noirs, les échos, α, la masse du tau ou l'écart neutron-proton ; PRad mesure les photons
rayonnés sans nouvelle valeur du rayon du proton ; le point rouge A2744-QSO1 reste au-dessus de la coupure du
manuscrit ; aucune mesure d'un horizon sur une ligne électrique. Un élément nouveau pour la question B3 : la
température de Hagedorn tirée de la thermodynamique des hadrons sur le réseau, 323 ± 3 MeV (arXiv:2601.22902 et
arXiv:2603.28668, version du 10 décembre), donne par la relation de la corde à quatre dimensions √σ = 467 ± 4 MeV. Deux
calculs sur réseau, de deux grandeurs différentes, donnent donc 455 ± 8 et 467 ± 4 MeV, et les masses mesurées
424 ± 2,5 MeV : l'écart n'est pas propre au potentiel statique. Aucun nombre de la CD n'y entre.
Énoncé examiné (13 décembre 2026) : dix dimensions faites de la position, de la vitesse et de l'accélération selon x,
y et z, soit neuf, et de la cadence (le temps).
R144 : le compte est exact et c'est un vrai nombre de la physique à quatre dimensions, dix
grandeurs pour le mouvement d'un point (4 + 3 + 3 composantes indépendantes en relativité), et dix symétries de
l'espace-temps avec l'orientation à la place de l'accélération. Ce n'est pas le dix de la corde : position et vitesse
d'un axe font un seul degré de liberté, l'accélération se déduit des deux par la force, ce que la chaleur des solides
mesure (3R = 24,9 J/(mol·K), et non 4,5R = 37,4) ; une accélération libre donne une énergie sans fond (Ostrogradski) ;
la corde demande dix directions indépendantes et interchangeables (45 transformations contre 10) et, avec quatre
coordonnées seulement, garde son incohérence de R127. C'est le pendant mécanique de l'énoncé du 21 novembre (R121).
Décision (13 décembre 2026) : l'orientation est retenue à la place de l'accélération. R145 : temps,
position, vitesse et orientation sont les dix paramètres du groupe de Poincaré, le groupe des symétries de
l'espace-temps. Ses deux invariants sont la masse et le spin : c'est la définition d'une particule élémentaire. Les
trois trios sont soudés : deux changements de vitesse à angle droit font une rotation (facteur un demi de Thomas,
mesuré dans la structure fine de l'hydrogène, 10 949 MHz calculé pour 10 969 mesuré) ; l'orientation est une direction
libre pour un corps étendu (chaleur des gaz : 3R/2, 5R/2, 3R) et devient le spin pour un point (deux tours pour revenir
au départ). Ce n'est pas le dix de la corde : ce groupe n'a pas de mesure invariante des distances à quatre dimensions
(rang 6 sur 10), sa partie vitesse et orientation a trois directions de genre temps ou demande un flux imaginaire, et
le compte voisin qui marche en cordes, 3 + 3 + 4, ne laisse que deux dimensions d'espace visibles. Rien de neuf à
mesurer : ce que le choix contient de vrai est déjà la physique à quatre dimensions.
Énoncé examiné (17 décembre 2026) : l'élément de base serait un grain, qui deviendrait une corde en filant.
R146 : un grain seul qui file ne s'étire pas, la relativité l'aplatit (un proton du LHC est 7 247 fois plus large
qu'épais), et il n'a aucune note. Des grains en file font une corde : c'est la chaîne de maillons de R131, dont le
nombre de grains grandit avec la vitesse (14 495 fois plus au LHC qu'au repos) ; à la limite de la vitesse de la
lumière la file de grains est exactement la corde, mais au repos il en faut plus de 10¹⁴, donc des grains sans
taille (R132). Déjà au dossier, aucun nombre nouveau.
Énoncé examiné (19 décembre 2026) : la masse, le spin et le reste ne seraient que de l'énergie organisée, avec deux
éléments de base seulement, l'énergie et le vide. R147 : vrai et mesuré pour les hadrons, plus de 93 % de la masse
du proton est l'énergie du mouvement et des liens de ses quarks, et dans la famille du rho le carré de la masse monte
en ligne droite avec le spin (1,117 GeV² par unité). Faux pour l'électron, 3,9·10⁵ fois trop petit pour porter son
aimantation par de l'énergie qui tourne, et qui demande deux tours. Un paquet d'énergie immobile ne tient pas seul à
trois dimensions (Derrick). Il manque à l'énoncé un porteur, une étiquette qui distingue deux grains de même énergie,
et la règle qui tient un paquet : avec la corde pour porteur c'est le programme de la théorie des cordes.
Hypothèse examinée (19 décembre 2026) : l'intrication agirait à deux fois la cadence d'un espace échantillonné,
donc à 2 c, et l'on n'en verrait qu'un état sur deux parce que l'observation est limitée à c. R148 : l'image du signal est
exacte, et la continuité entre deux échantillons est bien une hypothèse. Mais une influence à 2 c est exclue : deux
expériences demandent au moins 10 000 c (18 km, mesures simultanées à 6 nanosecondes près), et un théorème de 2012
exclut toute vitesse finie, qui permettrait d'envoyer un message plus vite que la lumière. L'espace échantillonné est
la maille de R123. Une alternance rapide entre deux chemins ne donne pas de franges. Ce qui est juste : on n'observe
qu'un résultat, rien d'observable ne dépasse c, et le test de Bell prouve quelque chose sur ce qu'on ne voit pas.
Hypothèse examinée (19 décembre 2026) : entre deux observations des masses énormes ralentiraient le temps et
replieraient l'espace, de sorte que c soit respecté. R149 : le mécanisme est exclu. Une masse retarde la lumière au lieu
de raccourcir son trajet (124 microsecondes en frôlant le Soleil) ; il faudrait 6,1 masses solaires pour replier 18 km ;
la gravité d'une masse qui apparaît ne s'étend qu'à c (mesuré en 2017 à 10⁻¹⁵ près) ; et une grosse masse fait un
piège, un passage demandant de l'énergie négative. L'idée de fond reste ouverte : un pont d'espace entre deux
particules intriquées est une conjecture publiée en 2013, où le pont ne laisse rien passer ; aucune mesure. Complément
du même jour, sur deux précisions de l'hypothèse : n'observer que les creux du signal de masse est cohérent, puisque le
temps vécu s'arrête presque dans les phases fortes, mais le signal y est freiné autant que les horloges ; une masse
rapproche les objets et ajoute de l'espace (le rayon du Soleil est plus long de 492 mètres que sa surface ne le laisse
attendre) ; et replier puis déplier l'espace demande une pression négative 10⁴³ fois plus forte que celle de
l'énergie sombre.
Question examinée (19 décembre 2026) : la boule de glu que l'expérience BESIII pense tenir, le X(2370), est dans l'image
de la corde une corde refermée ; est-ce une corde dipolaire ? R150 : c'est la corde des hadrons refermée (R133), et
dans l'écriture en chaîne (R131) une chaîne de dipôles refermée : chaque maillon est un dipôle, mais l'objet entier
n'a ni bout libre, ni pôle, ni moment. La boucle fermée de R120 est la corde fermée de Nambu–Goto dans une autre
écriture (2κ = N − 1/6) ; son demi-quantum tombe à 4,1 % de la boule la plus légère du réseau sans quarks (3,545 contre
3,405 fois √σ), ce qui arrive par hasard entre une fois sur neuf et une fois sur deux : coïncidence d'échelle. Elle ne
dit rien du X(2370), de spin 0 et de parité négative, qui correspond au troisième état du réseau, à 5,276 fois √σ :
2400 ± 47 MeV avec la tension du réseau, 2235 ± 23 avec celle des spectres, pour 2359 (+13 −14) mesuré. L'écart de
31 MeV entre les deux tensions déplace cette masse de 164 MeV, mais le rapport est celui d'un monde sans quarks et
l'identification est contestée (sept prépublications sur treize depuis juillet) : ce n'est pas un quatrième témoin.
Sur le réseau la pente de la trajectoire des boules de glu vaut 0,37 ± 0,02 fois celle d'une corde ouverte, pour ½
attendu d'une corde fermée libre. Aucun critère ne bouge.
Contrôle de l'écart de 31 MeV (calcul du 19 décembre 2026, inscrit le 22), critère écrit avant le calcul : sous 2 écarts
types contre les deux valeurs du réseau l'écart est expliqué par l'incertitude propre des masses des résonances,
au-dessus de 3 contre les deux il tient, sinon il est dit non tranché. R151 : les publications d'abord. Vingt articles
lus en texte complet et cinq en résumé : l'imprécision de 5 à 10 % d'une tension tirée d'une pente est écrite depuis
1998, l'écart se voit dans trois publications sans y être traité, et aucune source lue ne l'explique avec des nombres.
Le calcul ensuite : la règle publiée qui prend pour incertitude de la masse d'une résonance la moitié de sa largeur
(Masjuan, Ruiz Arriola et Broniowski 2012), appliquée telle quelle aux 21 états légers sans étrangeté avec le modèle de
R136 et R137. La tension des spectres devient 429,4 (+7,5 −7,7) MeV : la valeur remonte de 5 à 6 MeV et son incertitude
triple. Écart au réseau : 1,55 écart type contre 445 ± 6,7 MeV, 2,33 contre 455 ± 8. Non tranché, quel que soit le côté
d'erreur retenu. Le verdict de R139 était conditionnel au budget d'erreur des spectres : le dossier ne présente plus cet
écart comme établi. Il reste une différence de 5 à 7 %, connue et non expliquée, dont la signification dépend de
l'incertitude qu'on donne à la masse d'une résonance. La valeur de la base, retirée en R134, retrouve la lecture de
R133 : ni confirmée ni exclue. Aucun nombre de la CD n'entre dans l'ajustement ; pas de découverte.
L'article (`matter/paper/`) est consolidé jusqu'à R139 ; R140 et R141 sont hors de son sujet ; R142 est un bilan,
R143 une revue de publications, R144 à R149 l'examen de six énoncés, R150 celui d'une question sur la corde fermée,
R151 un contrôle de l'écart de R139.

Passe de cohérence (R71–R75) : cinq points examinés, trois fermés, un devenu une décision, un ouvert.

- Fermés : la brique n'a pas de taille (Z et l'énergie par longueur d'une ligne bifilaire sont
  invariantes d'échelle, R71) ; le nucléon a un seul compte de spin (l'anneau) et un seul nombre
  pour le neutron, −1,8 % avec le pôle de plus basse énergie (R72) ; l'anneau stable et l'émission
  de photons ne se contredisent pas, l'orbite stationnaire venant de la même horloge que le tour
  (de Broglie, R75).
- Décision : les masses des leptons sont Koide (à 10⁻⁵), n est une étiquette, 2π l'approximation
  à 1 % ; aucune correction à un paramètre ne fait mieux (R73).

Une prédiction sans nombre libre, qui mord (R89) : si l'électron est l'anneau, sa taille doit
reproduire le terme de Darwin de l'hydrogène, r_rms = (√3/2)ƛ = 334 fm ; la charge de R84 donne
363 fm (+18 % en ⟨r²⟩, +31 GHz sur le 1S, mesuré au kHz). L'atome de la base a été fait (R99) :
l'orbite relativiste de Bohr donne exactement Dirac (structure fine à 0,18 %, la part QED), donc
la base a la structure fine sans l'anneau (identité connue, le spin n'y joue aucun rôle) ; un
anneau rigide à axe fixe est exclu par le 1S (dédoublement d'orientation de 263 GHz, 190 fois
l'hyperfin), l'orientation doit être une variable de Bloch sans quadrupôle ; ce qui reste de la
taille est le seul test R89, non satisfait : 334 fm requis, 363 à 386 fm obtenus. C'est le point
où couper ou consolider, avant tout mécanisme nouveau. La matière noire, elle, n'est pas prédite : un défaut neutre verrouillé a
E = C/R sans minimum (aucune taille pour un objet sans charge), et épinglé au vide il pèse
~1 MeV, exclu par le BBN (R90) ; le secteur sombre de la base, ce sont les neutrinos, dont elle
ne fixe pas la taille. L'intrication : la base n'a pas de loi de mesure, et toute loi locale à
variables définies donne |S| ≤ 2 contre 2,83 mesuré (R91) : exclue comme théorie locale, pas
comme modèle entier. Ce qu'elle a déjà de non local, le quantum partagé de la paire (contrainte
globale) et la sphère de Bloch, ne suffit pas : sans la règle de Born (unique réponse donnant
−cos θ) la contrainte surchoote à S = 4, et l'onde du milieu (c₀ = c) est trop lente pour être le
canal (> 10⁴ c requis) ; aucune correction nouvelle ne sort (R92). Pour un seul anneau, Born
se réduit à la dynamique de l'analyseur : si un 2-port linéaire sans perte réalise le mélange
SU(2), flux quadratique + quantum indivisible ⇒ P(+) = |A₊|² (R93, conditionnel ; Tsirelson y
est une vérification avec le produit tensoriel importé, pas une dérivation). Mais aucun
analyseur géométrique réel du doublet E ne donne le demi-angle (toutes les constructions
donnent 1/2 à θ = 0 ou le mauvais angle, R94a) : le cos(θ/2) exige la coordonnée complexe du
fibré. Le relèvement SU(2) lui-même est dérivé : le mode antipériodique donne U(2π) = −1 sur
l'axe, et la loi de groupe des rotations force −1 pour tout axe, avec la connexion de courbure
Ω/2 et c₁ = 1 retrouvé sans Wigner (R95). Deux composantes circulaires candidates de charge
axiale ±½ sont compatibles avec le quantum R87 (un quantum de la rotation de section à ω_circ/2
vaut exactement E_circ) et avec un spin ½ par la carte de Hopf, mais ce n'est qu'un pont
mathématique : le fluide n'a pas encore ce C² (R96, corrigé). Les séparateurs de modes naturels
construits par projection du champ, avec ou sans la phase de circulation, et même après
orthonormalisation des canaux, ne portent pas le demi-angle (écart 0,25 à 0,44 à cos²(θ/2),
jusqu'à 75 % de la norme hors des deux canaux) : le e^{±iθ/2} est une propriété de la
transformation de l'orientation, pas des recouvrements de champs (R97 ; pas un théorème
d'inexistence). La réorientation par le seul couplage de la base, μ_B dans un champ : le
couplage conserve S·â exactement (précession, g = 2), la déflexion classique continue et
l'alignement amorti sont exclus par l'expérience, et deux sorties ±â avec conservation en
moyenne de S·â donnent p = cos²(θ/2), Born, sans |ψ|² (R98). Non dérivé : le saut discret
lui-même. Puis l'état joint (R94b) ; et le verrou N = 1.

Ce qui reste vraiment :

1. **Le −1 sous un tour complet** (Pauli) : la base a l'attache au milieu (tour de ceinture) mais
   pas de mode antipériodique sur un anneau de trois branches simples (R74). Candidat : le triple
   (Z₃) n'a pas d'élément d'ordre 2, la section carrée (Z₄) en a un ; une demi-torsion de section
   par circuit rendrait un mode impair antipériodique, à coût 0,5 % (R78) ; ce mode est construit :
   le motif dipolaire (cœur de la circulation hors du centre de la section), irrep E de Z₄, −1
   exactement sous une demi-torsion, +i sous un quart (R82). L'anneau ne peut pas être une toupie
   rigide (un j = 3/2 suivrait à 3mc² = 1,5 MeV, exclu) ; sans inertie d'orientation, l'orbite de
   rotation avec le mode dipolaire est la sphère de Bloch de j = ½, et l'attache par les jonctions
   donne l'échange par le tour de ceinture (R83). La courbure déplace le cœur de la circulation de
   34 fm vers l'intérieur (22 % de la section, flux exclu) : l'électron porte le motif dipolaire
   sans choix (R84, sous une condition constitutive posée : courant de surface, flux interne
   contraint). Le nombre de Chern du mode sur la sphère des orientations vaut 2 pour le cœur
   déplacé seul (hélicité 1) et 1 seulement avec le demi-tour de section : c₁ mesure t, il ne le
   dérive pas (R85). Le quantum de circulation de la base, πℏc/trajet, est exactement une action
   de demi-tour, ∮p dl = πℏ (R86, corrigé : conditionnel, la lecture onde et l'appel à g = 2
   étaient circulaires). Ce quantum se dérive sans g comme la moitié du quantum entier d'une
   boucle neutre périodique brisée symétriquement en deux (R87) ; alors E_circ = m/2, S = ℏ/2 et
   g = 2 sont des sorties. La mère est transitoire parce qu'elle n'a aucun verrou (charge 0,
   Lk = 0) et qu'elle est un photon fermé (E = hc/L_m, p = h/L_m) ; les filles sont verrouillées par
   leur charge et par leur demi-quantum, sans forme libre ; l'annihilation redonne deux quanta
   entiers de λ = L_d exactement (R88). Restent posés : les trois entrées de R87 (n = 1 sur la
   mère, p′ conservé à la brisure, partage C-symétrique), que la phase physique soit e^{iS/ℏ},
   la géométrie de la fermeture du photon sur trois DQD, et l'absence d'inertie d'orientation.
2. **Le mécanisme de Koide** : les masses sont les carrés des trois valeurs propres d'un opérateur
   de racine de masse C₃ (circulant), et Koide est la règle a² = 2|b|² (le 45°) avec la phase
   φ = 2/9, toutes deux posées (R76). Le 45° équivaut exactement à « normes isotrope et
   déviatorique égales » = un quantum par canal irréductible (pas par degré de liberté, qui
   donnerait deux leptons sans masse) ; aucun extremum ne le sélectionne, il faut une
   conservation ; la statique des trois brins donne la forme mais un doublet dégénéré, la phase
   est une holonomie indépendante des normes (R79). Ce quantum par canal n'est pas celui de R47 :
   dans l'anneau dessiné (trois brins en série) le doublet n'a même pas de circuit, et dans la
   seule topologie où il en a un (trois boucles coaxiales, compatible avec R53/R54) ni le couplage
   statique (M/L = 0,3–0,6 contre 0,71) ni un quantum égal par circuit ne donnent le 45° (R80).
   Mais le 45° est le « moitié-moitié » de g = 2 lu dans la base des positions : si l'opérateur
   de racine de masse est la matrice d'amplitudes du réseau (jonction = nœud = poids sur site,
   circulation = lien = poids de saut, masse = poids total), alors g = 2 ⇒ a² = 2|b|² sans √2 posé,
   au niveau de la famille (R81). Le pas de génération
   est deux DQD (le spin interdit un seul, R70) et le quatrième pas est le premier (U³ = I).
   La liaison des paires est un verrou topologique (Lk = Tw + Wr conservé, forme gelée, R77),
   mais ce verrou tient aussi une troisième paire (Wr = 1 à r₀ = 0,376) : l'absence de quatrième
   génération doit venir du spectre (trois valeurs propres), pas de la liaison.
3. **Le mur des durées de vie** : M = (96π²)^{1/4}/√G_F = 1,625 TeV par identité (R68, corrigé
   R76) : la loi de fuite a la structure dimensionnelle du faible, mais G_F reste une entrée ;
   avec elle, τ(n) = T(n)(M/m)⁴/C(n) donne le muon à 0,4 %, le tau à 13 % (0,5 % avec la
   correction forte), l'électron stable (R69). La base ne fabrique ni G_F, ni M_W, ni l'angle.
4. **La largeur du ruban**, non dérivée depuis l'anneau fermé (R53), sauf par les trois jonctions
   (R54) ; et le partage 2/3, 2/3, −1/3 de la circulation du nucléon (R72), posé.
5. **L'amplitude d'un saut** (émission, désintégration) : la base a les états et les horloges, pas
   les amplitudes.
6. Trois coïncidences à 1 % sans mécanisme : l'anneau du nucléon à 0,67 fm (√3 × R_c, confirmée
   coïncidence en R113), le pion à r_e/2, m_p = 4ℏc/r_p.

## 7. Fichiers

- `matter/redraw/BASE.md` : les énoncés R1–R154 et leurs conséquences calculées, avec trois bilans
  (R20, R31, R49) et la passe de cohérence R71–R75.
- `matter/redraw/*.py` : 118 scripts (tous PASS, sauf `ring_form_factor.py`, 4/5 : l'échec du critère de R100 est le résultat), un par étape ; `matter/scripts/` : la phase
  précédente (holonomie, Faddeev, impédance du proton, topologie) ; `matter/rebuild/` : la reconstruction de
  l'objet (cahier des charges `SPEC.md`, programmes `A3.md` et `TDC.md` ; R122, R124, R125, R127 à R154, trente et un scripts).
- `matter/OPEN_PROBLEMS.md`, `matter/CONSTRAINTS.md` : l'état des problèmes ouverts et des
  contraintes.
- `matter/redraw/HADRONS.md` : le secteur hadronique consolidé (R109) : entrées, règles, chaîne,
  table des résultats avec statuts, sensibilités, ce qui tuerait le secteur ; `hadron_sector.py`
  recalcule toute la chaîne en un bloc (6/6).
- `matter/paper/DS_matter_sector.tex` : la consolidation de R1 à R103 en article (anglais,
  12 pages, `latexmk -pdf`), avec le registre à six niveaux de chaque affirmation, la section
  « électron » comme exclusion, et la divulgation méthodologique (calcul par un second système
  d'IA sur les énoncés de l'auteur ; pas une vérification indépendante).
