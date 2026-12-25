# Redraw — la base du secteur matière

*(English: a fresh foundation for the matter sector, written from the constitutive statements of
the model as of 15 September 2026, independent of the V2.10 manuscript. Under each statement, the
one precision needed to compute with it. Nothing here is derived yet.)*

**Règle du jeu.** Le manuscrit V2.10 n'est plus la référence. Ses hypothèses écartées ici :
corde = conducteur ; fluide = charge répartie sur la corde ; jonction = contact ponctuel sans
angle ; « Γ_pole = 1/3 fixe e/3 » ; N_p = 27. Ce qui est gardé de la session : les outils de
calcul (électrostatique de lignes, modes d'anneaux, holonomies) et les bornes mesurées
(neutralité des atomes, PVLAS, coupure de Brillouin si elle survit).

## Les énoncés (R1–R8)

**R1 — La corde et son fluide.** Chaque corde renferme un fluide EM polarisé, dont le pôle + et
le pôle − sont à ses extrémités.
→ À préciser : le fluide a-t-il une charge nette (par corde), ou seulement ses deux pôles ?
Se déplace-t-il le long de la corde, à quelle vitesse, et qu'est-ce qui le retient aux pôles ?

**R2 — L'assemblage.** L'assemblage des cordes se fait sur la longueur, pôle + contre pôle −.
→ Calculé : bout à bout, une jonction lie dès que les pôles valent 0,3 de la charge nette ;
côte à côte seulement à charges opposées. À préciser : la jonction impose-t-elle un angle ?

**R3 — La mère.** Toute particule est issue d'un assemblage de DQD symétriques, de spin 1 ; la
mère est une chaîne ouverte de DQD, notée `=:=:=:=:=:=:=` ; trois DQD s'écrivent `===`.
→ À préciser : `=` est-il deux cordes parallèles liées côte à côte, ou une corde repliée ?
`:` est-il une jonction pôle à pôle ?

**R4 — La brisure.** Une seule action brise en deux une chaîne de 3 DQD et donne un positon et un
électron de rotations opposées, `(+)———   ———(−)`.
→ Calculé : si la mère porte un mode d'enroulement 1, chaque fille hérite d'un demi-enroulement
(même fréquence exacte). À préciser : « rotation » = circulation du fluide dans la corde, ou
rotation de la corde entière dans l'espace ?

**R5 — La charge active.** La charge active est créée par le fluide accumulé dans le pôle suiveur.
→ Contrainte mesurée : la charge ne peut dépendre du mouvement dans le substrat (neutralité des
atomes, 10⁻²¹). À préciser : « suiveur » par rapport à quoi (le mouvement de la corde, la
circulation du fluide, la rotation) ? et qu'est-ce qui empêche le fluide accumulé de repartir ?

**R6 — Le spin.** Le spin vaut la moitié du nombre d'axes de symétrie : deux axes pour `—` et `=`
(spin 1), un seul pour `———(−)` (spin ½).
→ À préciser : axes de symétrie de la forme au repos, ou du mouvement ? Que vaut la règle pour un
anneau fermé et pour un triangle ?

**R7 — La courbure.** Toute liaison de corde donne une masse de liaison, laquelle engendre une
courbure de déplacement, par simple conséquence mécanique.
→ À préciser en une ligne : quelle masse (celle de la jonction ?), quel déplacement (la corde qui
avance ? le fluide ?), et quelle force courbe la trajectoire.

**R8 — L'équilibre de charge.** L'interaction EM universelle force les quarks à tenir ensemble,
tout soliton devant s'équilibrer à la charge q.
→ À préciser : q = e exactement ? et par quel mécanisme un anneau à ±1/3 est-il instable seul
(dans un milieu linéaire il ne l'est pas).

## Ce que la base doit produire, dans l'ordre

1. **La charge** : où elle est, pourquoi e/3 par corde, pourquoi elle ne dépend pas du mouvement.
2. **Le spin** : pourquoi ½ pour la fille et 1 pour la mère, et le signe −1 sous un tour complet.
3. **La masse** : ce qu'elle est (mode du fluide ? masse de liaison des jonctions ? les deux ?) et
   le rapport m_p/m_e.
4. **La stabilité** : pourquoi la fille ne se referme pas en anneau et ne se dissout pas.

## Méthode

Chaque énoncé précisé devient un calcul avec un script et un verdict (DÉRIVÉ / CONDITIONNEL /
POSTULÉ / EXCLU), comme pour le reste du dossier `matter/`. Rien n'est repris du manuscrit sans
être re-dérivé de R1–R8.

---

## Premier calcul sur la base : R3–R6 en mécanique (`spin_rod.py`, 8/8)

Lecture adoptée, à corriger si fausse : « rotation » = rotation de la fille dans l'espace autour
du point de brisure ; « pôle suiveur » = le bout éloigné de ce point, où la force centrifuge
chasse le fluide. Barre rigide de longueur λ_C (trois cordes), masse m_e, fluide de charge −e.

| ce que cette mécanique donne | valeur |
|---|---|
| rotation pour un spin ½ (pivot au point de brisure) | ω = 2,9×10¹⁹ rad/s, bout éloigné à 0,24 c |
| force centrifuge sur le fluide / sa répulsion de Coulomb | 49 : le fluide s'accumule bien au pôle éloigné (R5) |
| indépendance de la charge au mouvement | vraie si l'accumulation est complète (neutralité des atomes, 10⁻²¹) |
| axes de symétrie | 1 pour la fille, 2 pour la mère (R6) |
| **facteur g** | **3** pour une barre uniforme avec la charge au bout ; 1 si la masse est au pôle avec la charge ; **2,0023 seulement si la moitié de la masse est au pôle et l'autre au pivot** |
| rayonnement de Larmor | 25 W : l'énergie de repos part en 3×10⁻¹⁵ s |

Ce que la base doit encore fournir : pourquoi la charge en rotation ne rayonne pas (un mode
stationnaire réactif, pas une forme), et le −1 sous un tour complet, qu'une rotation classique ne
donne pas. La condition sur g est la première prédiction que la base peut être tenue de vérifier.

**R9 — La particule de l'espace.** La particule stable de l'espace est le DQD.
→ À préciser : sa masse (nulle ?), sa rotation propre, et pourquoi il est stable là où la fille
ne l'est pas.

**R10 — La vitesse de rotation.** Le Z₀ de l'espace stabilise la vitesse de rotation.
→ Lecture calculée (`rod_z0.py`, 6/6) : le fluide est EM, il va à c₀ (c₀ et Z₀ viennent des mêmes
L₀, C₀), donc le pôle éloigné de la fille tourne à c₀. Avec S = ℏ/2 et la répartition de masse
que g = 2 impose (moitié au pôle, moitié au pivot), la fille mesure exactement ℏ/(m_e c) = 386 fm
et son moment vaut exactement un magnéton de Bohr : trois nombres de l'électron (spin, taille de
Compton, μ_B) sortis d'une seule barre, sans le manuscrit. Dette inchangée et plus aiguë : une
charge qui tourne à c₀ rayonne 3×10⁵ W classiquement (3×10⁻¹⁹ s) ; la stabilisation par Z₀ doit
vouloir dire « mode lié, non rayonnant », et c'est cela qu'il faut écrire.

**R11 — Le rayonnement.** À la vitesse c₀, le rayonnement propre est annulé pour un observateur
extérieur et s'éteint instantanément dans le référentiel propre.
→ Calculé (`no_radiation.py`, 6/6) : exact sous une condition. Une charge ponctuelle au pôle
tournant à c₀ rayonne sans limite (Larmor × γ⁴, 10⁻¹⁹ s) ; une onde de charge qui circule sur
l'anneau est une antenne boucle résonante et se vide en dix tours ; **une charge répartie
uniformément sur l'orbite avec un courant continu est une source stationnaire et ne rayonne
jamais**, en gardant μ = μ_B et S = ℏ/2 (moitié de la masse sur l'anneau à c₀). Donc R11 fixe la
lecture de R5 : à c₀ le fluide *est* toute l'orbite pour l'observateur extérieur, pas un point ;
et R6 doit être relu pour un anneau de courant (aucun axe miroir dans le plan, un axe de rotation).
Cohérent avec l'extinction dans le référentiel propre : un fluide guidé à c₀ n'a pas de temps propre,
il n'émet pas, il ne peut que fuir, et une source stationnaire ne fuit rien.

**R1, précisé — Un fluide sans masse** (pour le moment ; problème ouvert).
→ Calculé (`massless_fluid.py`, 8/8) : un fluide sans masse guidé à c₀ porte S = R·E_circ/c et
μ = e·c·R/2, donc **g = 1 si toute l'énergie de repos circule avec la charge, et g = 2,0023 si et
seulement si la moitié circule et la moitié est statique**. Alors S = ℏ/2 fixe R = ℏ/(m_e c)
= 386 fm exactement, μ = μ_B exactement, et le quantum qui circule (m_e c²/2) est le mode
d'enroulement ½ : l'ancrage R₃ de l'ancien manuscrit et l'anneau antipériodique sont un seul
objet. La moitié statique n'est pas l'énergie de champ de l'anneau (0,4 à 0,9 %) ; si c'est la
masse de liaison des jonctions (R7), il faut 128 keV par jonction pour deux jonctions ou 85 keV
pour trois, soit des pôles de 1,2 à 1,5 e. Tension avec R11 : un anneau stationnaire (ω = 0) ne
tient que ½LI² ≈ 2 keV ; la masse est donc dans un mode (ω ≠ 0), qui ne rayonne pas seulement
si son champ est confiné dans un guide fermé. **La base doit dire où vit l'onde : dans une paire
(le DQD, R9) ou sur la fille ouverte.**

**R7, précisé — pour n = 3, la masse est portée par deux liaisons.**
→ Calculé (`junction_mass.py`, 7/7) : 511/2 = 255,5 keV par jonction (260,5 × 2 = 521 keV
dépasserait m_e c² de 2 %). Une liaison de 255 keV pôle à pôle demande des pôles de ~2,1 e. Mais
une masse **statique** dans les jonctions ne tourne pas (S = 0, μ = 0) : cette énergie est celle
du **mode** aux jonctions, en partie circulante. Pour un fluide sans masse, g = (1 + ρ)/(1 − ρ)
avec ρ le rapport des puissances arrière/avant créé par les réflexions aux pôles : **g = 2 ⇔ les
pôles réfléchissent un tiers de la puissance** (|Γ| = 0,58 en amplitude). L'ancien Γ_pole = 1/3
en amplitude (ρ = 1/9) donnerait g = 1,25. Le rayon reste ℏ/(m_e c). Prédiction tenue par la
base : réflectivité des pôles 1/3 en puissance.

**R12 — La fille comme 3/4 de spire, et sa contribution.**
→ Calculé (`three_quarter_turn.py`, 7/7), image P2 : moitié statique de la masse dans les deux
jonctions (128 keV chacune, pôles ~1,5 e), moitié dans le mode qui vit sur l'arc et se réfléchit
aux deux pôles. S = ℏ/2 et la résonance du fondamental sur l'arc donnent **R = (4/3)·ℏ/(m_e c)
= 515 fm et une fraction circulante exactement 3/4** : pour un arc de fraction a, la fraction
circulante est f = a, le 3/4 de spire contribue 3/4. μ = μ_B et g = 2 tiennent (ils ne demandent
que f·R = ℏ/(m_e c) et la moitié statique). Les pôles doivent alors réfléchir **1/7 de la
puissance** (|Γ| = 0,38) ; l'ancien Γ_pole = 1/3 correspondrait à un 4/5 de spire. Deux images
restent en lice : P1 (toute la masse dans le mode aux jonctions, ρ = 1/3, R = ℏ/(m_e c)) et P2
(moitié statique, arc 3/4, ρ = 1/7, R = 515 fm). Elles diffèrent par le rayon et par la
réflectivité des pôles ; c'est là que la base doit choisir.

**Calibration sur plusieurs particules (muon et tau).**
→ Calculé (`lepton_calibration.py`, 7/7). Même objet mis à l'échelle : R = ℏ/(mc) donne 1,87 fm
pour le muon et 0,11 fm pour le tau. **L'image P2 avec des jonctions de Coulomb à contact fixe ne
suit pas** : la moitié statique demanderait des pôles de 22 e (muon) et 88 e (tau). Donc ce qui
est statique doit varier en 1/R comme le mode ; ce n'est pas une liaison de contact. L'image P1
(tout dans le mode) suit sans effort mais ne fixe aucun rapport : R est libre dans les deux.
Les données obéissent déjà à deux relations que toute calibration doit reproduire : Koide,
(m_e + m_μ + m_τ)/(Σ√m)² = 2/3 à 10⁻⁵ ; Barut, m_n = m_e[1 + (3/2α)Σk⁴], muon à 0,1 %, tau à
0,6 %, un anneau avec des quanta d'excitation interne et une auto-énergie magnétique en 1/α. Les
harmoniques du mode ½ donnent 3, 5, 7, pas 206,77. **La base doit fournir la règle de l'échelle
entre leptons** ; le 1/α de Barut est le rapport entre l'échelle du mode ℏc/R et l'échelle de
Coulomb αℏc/R, deux échelles que la base possède.

**Correction (moi) et R13 — Pas de jonction sans rotation ; un Z_pole intrinsèque.**
→ `g_bookkeeping.py`, 9/9. **Correction :** dans `junction_mass.py` j'avais écrit que réfléchir un
tiers de la puissance aux pôles donnait g = 2. C'est faux : une onde réfléchie réduit le courant
de charge et le moment cinétique dans la même proportion, donc **g = m c²/E_mode, indépendant de
la réflexion**. Les vérifications C et C' de ce script sont retirées. Ce que g = 2 exige, exactement :
la moitié de l'énergie de repos hors du mode et **sur l'axe de rotation**, tournant sur elle-même
sans orbiter, comme une jonction selon l'énoncé. Toute énergie neutre qui orbite ajoute du moment
cinétique sans moment magnétique et fait tomber g sous 1 (moitié de la masse en orbite : g = 0,86).
L'image de la barre tournant autour du point de brisure a ce pivot ; l'image de l'arc a un centre
vide et ne peut pas l'héberger. **Z_pole intrinsèque :** avec f = a (résonance sur l'arc), la
fraction d'arc fixe l'impédance du pôle : 3/4 de spire ⇔ Z_pole = 2,22 Z_corde ; Z_pole = 2 Z_corde
(l'ancien Γ = 1/3) ⇔ 4/5 de spire. Pour tout ρ, S = ℏ/2 et μ = μ_B tiennent à R = ℏ/(m_e c)/f.

**Contributions de masse des spires et des jonctions.**
→ `mass_contributions.py`, 6/6. Ce que la base fixe : pour l'électron, g = 2 partage la masse à
parts égales entre le mode sur la spire et le pivot ; avec 3/4 de spire et 2 jonctions, **340,7 keV
par tour complet (85,2 keV par corde d'un quart de tour) et 127,7 keV par jonction**. Loi additive
à un entier (n cordes, n/4 tours, n − 1 jonctions) : m(n) = 212,9 n − 127,7 keV ; les chaînes de
4 à 7 cordes pèsent 0,72 à 1,36 MeV, cent fois sous le muon ; le muon exigerait 497 cordes, le tau
8346. Comptes libres (spires et jonctions indépendants) : aucune solution à coefficients positifs
tant que le muon a moins de 156 spires et moins de 414 jonctions, puis des milliers au-delà : la
calibration ne sélectionne rien sans règle sur les comptes. **Verdict : des contributions additives
calibrées sur l'électron n'atteignent ni le muon ni le tau avec de petites chaînes ; il faut des
centaines d'unités, ou des masses unitaires qui varient en 1/R avec l'objet (le mode), ce qui
n'est pas additif.**

**R14 — L'échelle des leptons : e = 3, μ = 7, τ = 11 cordes ; l'électron serait spécial par sa
spire ouverte (impact exponentiel sur la masse de spire).**
→ `lepton_ladder.py`, 8/8. Une exponentielle en n passant par e et μ prédit le tau 12 fois trop
lourd ; passant par μ et τ (×2,02 par corde), elle place l'électron 12,3 fois sous la loi : la
suppression due à la spire ouverte serait e^{−2,5}, un nombre libre. **Une loi de puissance
m = m_e (n/3)^p** fait mieux : p ajusté sur le muon = 6,29, tau prédit à +2,2 % ; avec **p = 2π**,
sans paramètre ajusté, muon à −0,8 % et tau à +1,0 %. Parmi tous les triplets impairs (3, n_μ, n_τ)
avec n ≤ 15, (3, 7, 11) est celui qui prédit le mieux le tau depuis le muon ; le suivant manque
de 29 %. Sens physique sous m ∝ 1/R : R ∝ n^{−2π}, la boucle du muon est 205 fois plus petite et
ses cordes 480 fois plus courtes que celles de l'électron : les cordes n'ont pas de longueur
fixe, la fermeture fixe leur échelle. Réserves : trois masses, entiers choisis, un exposant ; le
tau à 1 % est le seul test passé ; Koide vaut 0,668 sur la loi contre 2/3 à 10⁻⁵ sur les données ;
un n = 15 pèserait 12,6 GeV, exclu par le LEP, donc l'échelle s'arrête à 11 ou 15 n'est pas un lepton.

**R15 — Une spire fermée vaudrait environ 150 MeV ; trois quarts de spire, presque rien.**
→ `closure_law.py`, 9/9. Les deux ancrages : fermer le dernier quart de tour multiplie la masse par
~290 et, sous m ∝ 1/R, rétrécit la boucle de 386 fm à 1,3 fm : l'électron est immense parce qu'il
est ouvert. Mais 150 MeV par spire fermée ne construisent pas μ et τ : en additionnant les spires
fermées, μ = 150 MeV (+42 %) et τ = 300 MeV (6 fois trop léger) ; en les multipliant par 290,
τ = 44 GeV ; une exponentielle en fraction de fermeture donne des TeV. Seule la loi de puissance
des chaînes ouvertes, (n/3)^{2π}, atteint μ et τ (1 %). **L'objet réel, une spire fermée d'environ
150 MeV, est le pion** : un anneau fermé de 4 cordes (2+, 2−) est neutre, c'est le π⁰ à 135,0 MeV ;
un anneau fermé de 5 cordes (1+, 4−) a la charge −1, c'est le π⁻ à 139,6 MeV ; parité de n et
charge concordent. La fermeture est donc la première variable : une chaîne ouverte de 5 pèserait
12,8 MeV sur la loi des leptons, un anneau fermé de 5 pèse 140 MeV. La masse n'est pas une fonction
de n seul. Deux lois à expliquer : chaînes ouvertes, m = m_e (n/3)^{2π} ; anneaux fermés, ~140 MeV,
presque indépendants de n entre 4 et 5.

**R16 — Ce qui fixe ~140 MeV pour l'anneau fermé.**
→ `closed_ring_scale.py`, 7/7. Dans les constantes de la base (e, ℏ, c₀, Z₀, m_e), une seule
longueur vaut 1,4 fm : **la moitié du rayon classique de l'électron, r_e/2 = α·ℏ/(m_e c)/2 =
1,409 fm**, dont l'énergie de mode est ℏc/(r_e/2) = **2 m_e c²/α = 140,05 MeV** : le π± à 0,34 %,
le π⁰ à 3,6 % (coïncidence connue, m_π ≈ 2m_e/α). Deux lectures dans la base : (a) Coulomb, r_e
est le rayon où l'énergie de champ de la charge e vaut m_e c², l'anneau fermé siège à la moitié ;
(b) impédance, Z₀ = 2α·R_K avec R_K = h/e², donc 2/α = 4 R_K/Z₀ = 274 : la masse de l'anneau
fermé est celle de l'électron × 4 (résistance quantique / impédance du vide), comme si l'anneau
fermé « voyait » h/e² là où la chaîne ouverte voit Z₀. Tests : l'énergie de Coulomb propre de
l'anneau donne le bon signe pour π± − π⁰ mais 0,36 MeV contre 4,59 mesurés (13 fois trop peu) ;
les hadrons ne sont pas des multiples de 140 MeV (K 3,5, η 3,9, ρ 5,5, p 6,7). **Statut :
identification de l'échelle, pas dérivation** ; le mécanisme qui épingle un anneau fermé à r_e/2
est ce que la base doit fournir.

**R17 — L'impédance Z₀ de l'espace fixe-t-elle la largeur de la nappe ?**
→ `sheet_matched.py`, 8/8. Pour une nappe (guide à plaques parallèles, largeur w, écart d),
Z = Z₀·d/w : l'adaptation à Z₀ impose **w = d, une section carrée** ; pour deux fils, le même
principe redonne D/r = 2 cosh π = 23,2. L'adaptation fixe donc la **forme** de la section, pas sa
taille. Conséquences sur un guide adapté à Z₀ : (1) la charge de pôle par quantum vaut
δ = √(4ℏ/πZ₀) = **e/(π√α) = 3,73 e**, sans réglage ; (2) l'énergie de Coulomb entre deux pôles
distants de s vaut δ²e²/(4πε₀s) = **ℏc/(π²s)** : α s'annule et une jonction a la forme d'un mode ;
si s suit la largeur et la largeur suit l'objet, **les masses de jonction varient en 1/R comme les
masses de mode**, ce que la calibration μ/τ exigeait et que le contact à rayon fixe ne donnait pas
(il fallait des pôles de 22 e et 88 e ; ici les pôles restent à 3,73 e et c'est l'écart qui change).
(3) Avec g = 2 et deux jonctions portant la moitié statique, 2ℏc/(π²w) = mc²/2 donne
**w = 4ƛ/π² = 0,405 ƛ** : 157 fm pour l'électron, 0,76 fm pour le muon ; avec R = 4ƛ/3, le rapport
**w/R = 3/π² = 0,30 est le même pour tous les leptons** (famille auto-similaire). (4) **Le prix :**
une nappe de largeur w a des modes transverses à ℏcπ/w, soit 3,96 MeV pour l'électron et 819 MeV
pour le muon ; un électron excité à 4 MeV n'est pas observé. Deux sorties : le fluide n'admet que
le mode TEM par axiome, ou le guide de l'électron est bien plus mince que 157 fm ; mais sous
6·10⁻³ fm (mode transverse au-delà de 100 GeV) la moitié statique des deux jonctions, ℏc/(π²w)
chacune, dépasse la masse de l'électron d'un facteur 2·10⁴ : **la nappe ne peut pas être à la fois
mince et porteuse de la moitié statique.** Verdict : DÉRIVÉ pour la forme carrée, δ = e/(π√α) et
ℏc/(π²s) ; CONDITIONNEL (g = 2 + deux jonctions statiques) pour w = 0,405 ƛ ; le mode transverse
à 4 MeV est un problème ouvert de la base.

**R18 — L'échelle de masse atteint-elle le proton et le neutron ? Table de masse des fermions, la
famille de l'électron.**
→ `fermion_table.py`, 9/9. Règle de parité : q = (n₊ − n₋)e/3 impose n impair pour ±1 et ±1/3,
n pair pour 0 et ±2/3. **Non pour les nucléons.** Proton (charge +1, n impair) : l'échelle offre
509 MeV (n = 9, −46 %) ou 1795 MeV (n = 11, +91 %) ; le n continu vaut 9,92, du côté pair. Neutron
(n pair) : n = 10 donne 986 MeV (+5 %), mais p et n diffèrent de 0,14 % alors que deux barreaux
voisins diffèrent de 82 % : la paire ne peut pas être deux chaînes. Lecture anneaux fermés : le
proton fait 6,70 anneaux de 140 MeV, pas un entier. Lecture composite (uud = chaînes 4, 4, 5) :
18,9 MeV, soit 2 % du proton ; 98 % de la masse du nucléon est de la liaison, dont la base n'a
aucun mécanisme. **Table des fermions** (meilleur n de la parité imposée par la charge) : e 3
(exact), μ 7 (−0,8 %), τ 11 (+1,0 %) ; u 4 (+44 %), d 5 (+169 %), s 7 (+12 %), c 10 (−23 %),
b 13 (+22 %), t 22 (−19 %) : les quarks dispersent de 12 à 169 %, l'échelle est une loi de leptons.
**Problème caché de la famille de l'électron** : q = −1 avec n impair contient aussi n = 5
(12,7 MeV) et n = 9 (509 MeV), des leptons chargés qui n'existent pas ; la famille doit donc être
n ≡ 3 (mod 4) : 3, 7, 11, puis 15 (12,6 GeV) et 19 (55,6 GeV), exclus par le LEP (> 102,8 GeV),
et 23 (185 GeV), premier membre permis. Pourquoi le pas de 4 cordes est la question ouverte.

**R19 — Un seul joint séparerait le neutron du proton : la calibration du nœud.**
→ `nucleon_joint.py`, 6/6. Deux lectures. (i) Neutron = proton + une corde + un joint : mais la
règle de charge q = (n₊ − n₋)e/3 fait varier q de 1/3 par corde, pas de 1 ; le proton + une corde
ne peut pas être neutre. (ii) **Neutron = proton + une chaîne d'électron (0, 3) attachée par un
joint** : charge +1 − 1 = 0 et parité (impair + 3 = pair) respectées ; c'est la lecture cohérente
avec la base. **Calibration** : (i) m_n − m_p = 1,293 MeV ; (ii) m_n − m_p − m_e = 0,782 MeV (le Q
de la désintégration β) ; soit 10,1 et 6,1 fois la jonction de l'électron (127,75 keV, R13).
**Ce que la base impose en plus** : (1) sur un guide adapté (pôles 3,73 e, R17) un joint de 1,29 /
0,78 MeV siège à s = 15,5 / 25,6 fm, 18 à 30 rayons de proton ; à l'intérieur du proton (s = r_p =
0,84 fm) le joint adapté pèse 24 MeV : la calibration n'est pas la jonction R17, sauf pôles de
0,87 e / 0,68 e. (2) La base porte l'énergie de Coulomb du proton (0,86 à 1,03 MeV à r_p) ou
l'attraction p–e (−1,71 MeV à r_p) : le joint brut vaut 2,2 à 2,5 MeV, 1,29 MeV est le net (réseau
QCD+QED : partie forte 2,52, partie EM −1,00). (3) **Le joint n'est pas un nombre unique** : dans le
propre décompte de la base, le π⁻ (anneau de 5) est un π⁰ (anneau de 4) + une corde + un joint, et
ce joint vaut 4,59 MeV, 3,6 fois celui du nucléon ; les paires d'isospin vont de 0,3 (B) à 8,1 MeV
(Σ). **Ce qui passe** (lecture ii comme image) : la boucle négative ajoutée, avec le μ = −ecR/2 de
la base, doit avoir R = 0,99 fm pour donner μ_n − μ_p = −4,71 μ_N ; le rayon de charge du neutron
(⟨r²⟩ = −0,1155 fm², cœur +e du proton + anneau −e) donne R = 0,91 fm : deux mesures indépendantes
concordent à 9 %, et le spin de la boucle (R·E/c < 0,02 ℏ) laisse le neutron à spin 1/2. Verdict :
calibration = un nombre, pas une dérivation ; l'image du neutron en proton + boucle d'électron à
~0,95 fm est CONDITIONNELLE et passe deux tests de taille.

**R20 — Une jonction vaudrait 2 MeV ; les quarks, eux, seraient ramifiés en étoile.**
→ `quark_star.py`, 6/6. **Le joint de 2 MeV** dans la loi de Coulomb de la base u = δ²K/s : avec
des pôles unitaires (e) il siège à s = 0,72 fm, la taille du nucléon ; avec les pôles adaptés de
R17 (3,73 e) à 10 fm ; avec le pôle d'une corde (e/3) à 0,08 fm. Il vaut 15,7 fois la jonction de
l'électron (127,75 keV) : ce n'est pas cette jonction remise à l'échelle 1/s (elle serait à 10 fm),
c'est une jonction à pôles unitaires à 0,7 fm. **L'étoile et la charge** : la règle q = (n₊ − n₋)e/3
ne voit pas la topologie ; une étoile à k bras a les classes de charge d'une chaîne de k cordes
(parité de k). +2/3 exige k pair, −1/3 exige k impair : une étoile à 3 bras ne peut pas être un u,
une étoile à 4 bras ne peut pas être un d. Étoiles minimales : d = 1 corde ou 3 bras (1+, 2−) ;
u = 2 cordes ou 4 bras (3+, 1−). **Budget de joints** : un proton dessiné comme étoile d'étoiles
(u, u, d avec leur centre + un centre Y) a 4 joints × 2 MeV = 8 MeV, 0,9 % du proton : la masse
n'est pas dans les joints. **Lecture de mode au rayon de charge** : ℏc/r_p = 234,7 MeV et le
produit mesuré r_p·m_p·c/ℏ = 3,998 ± 0,002 (PDG 2024) : le proton est 4 modes de son rayon de
charge à 0,05 %, un Y à 3 bras en fait 3 (−25 %) ; coïncidence à expliquer, pas une dérivation ;
le fluide à c sur r_p demande une charge circulante de 0,70 e pour μ_p (2/3 e : −4,6 %). **Signe du
confinement** : dans la base une corde deux fois plus longue est deux fois plus légère (mode et
Coulomb en 1/L) ; la corde Y du réseau (σ ≈ 0,89 GeV/fm) est deux fois plus lourde : signes
opposés. L'étoile de la base n'a donc pas de taille propre ; seul S = R·E/c = ℏ/2 la fixe, comme
pour l'électron, R = ƛ/f avec f = 1/4 pour le proton. **R6 sur l'étoile** (enregistré, non testé) :
étoile symétrique à 3 bras, 3 axes → spin 3/2 (Δ) ; un bras différent, 1 axe → spin 1/2 (N) : à
contenu égal, l'écart Δ − N de 294 MeV serait une différence de forme.

---

## Bilan au 16 septembre 2026 (R1–R20, 20 scripts, tous PASS)

**Ce qui tient (dérivé dans la base, script à l'appui).**
- Le fluide à c₀ sur une boucle de rayon R = ƛ/f donne S = ℏ/2 et μ = μ_B exactement ; g = mc²/E_mode,
  donc g = 2 ⇔ la moitié de l'énergie de repos est statique (rod_z0, massless_fluid, g_bookkeeping).
- Pas de rayonnement seulement pour un anneau stationnaire uniforme (no_radiation).
- La charge est la branche non appariée : q = (n₊ − n₋)e/3, la parité de n fixe la classe
  (ring_catalogue, fermion_table) ; la règle ne voit pas la topologie (quark_star).
- L'échelle des leptons m = m_e (n/3)^{2π} pour n = 3, 7, 11 : μ à −0,8 %, τ à +1,0 %, exposant
  non ajusté (lepton_ladder).
- L'anneau fermé pèse 2m_ec²/α = 140,05 MeV : π± à 0,34 %, avec la bonne parité de charge
  (closure_law, closed_ring_scale).
- Adaptation à Z₀ : section carrée, pôle e/(π√α) = 3,73 e, jonction ℏc/(π²s), famille
  auto-similaire w/R = 3/π² (sheet_matched).
- Neutron = proton + chaîne d'électron + un joint : la boucle négative doit avoir R = 0,99 fm
  pour μ_n et 0,91 fm pour le rayon de charge, deux tests indépendants à 9 % (nucleon_joint).
- Coïncidence enregistrée : m_p c² = 4ℏc/r_p à 0,05 % (quark_star).

**Ce qui ne tient pas (exclu par le calcul).**
- Nucléons et quarks ne sont pas sur l'échelle des leptons (quarks à 12–169 %, proton à 509 ou
  1795 MeV) ; la paire p–n (0,14 %) ne peut pas être deux barreaux (82 %).
- Les masses additives (spires + jonctions calibrées sur l'électron) n'atteignent ni μ ni τ.
- « Un joint = un nombre » : 1,3 MeV au nucléon, 4,6 MeV au pion, 0,3 à 8 MeV sur l'isospin.
- La nappe adaptée ne peut pas être mince et porter la moitié statique : mode transverse à 4 MeV
  pour l'électron, non observé.
- La corde s'allège en s'allongeant (mode et Coulomb en 1/L) : pas de confinement, aucune taille
  propre ; seul le spin fixe R.
- g = 2 ⇔ ρ = 1/3 : retiré (g ne dépend pas de ρ).

**Ce que la base doit encore fournir.**
- Pourquoi l'exposant 2π, pourquoi n = 3, 7, 11 et pas 5, 9 (pas de 4 cordes, LEP exclut 15 et 19).
- Ce qui épingle l'anneau fermé à r_e/2.
- Où vit l'onde (R11), le fluide sans masse, où siège la moitié statique.
- Un mécanisme pour les quarks et les nucléons : 98 % de la masse est de la liaison, et les
  « 4 modes de r_p » n'ont pas d'origine.
- Le −1 sous 2π (statistique d'échange) et la courbure de déplacement (R7).

**R21 — Un seul milieu, une forme par famille de particules ?**
→ Pas de nouveau calcul ; lecture de R1–R20. C'est ce que la base dit maintenant : un seul milieu
(le DQD, avec c₀ et Z₀) et une forme par famille :

| forme | famille | loi de masse trouvée | nombre propre à la forme | lien avec une autre famille |
|---|---|---|---|---|
| chaîne ouverte, n cordes | leptons | m_e (n/3)^{2π} | l'exposant 2π, les n = 3, 7, 11 | — |
| anneau fermé | pions | 2m_ec²/α = 140,05 MeV | le rayon r_e/2 | m_e et α : l'anneau est pesé par l'électron |
| étoile (Y) | quarks, nucléons | 4ℏc/r_p (coïncidence) | r_p | aucun : r_p n'est pas exprimé dans la base |
| nappe (section) | toutes | — | w = d par Z₀ | δ = e/(π√α) commun à toutes les formes |
| proton + boucle | neutron | joint 0,78 MeV net | — | R = 0,9–1,0 fm tenu par μ_n et ⟨r²⟩_n |

C'est l'image de Wen (un condensat, les particules sont des façons de nouer la même corde) ; Wen
non plus ne dérive pas les masses, ce sont les gaps de son hamiltonien. **Le critère** : tant que
chaque forme a son nombre propre, c'est un catalogue ; le milieu n'explique une famille que quand
une de ses grandeurs sort des constantes d'une autre sans nombre neuf. La base a un tel lien
(anneau ← électron, 0,3 %), un demi-lien (boucle du neutron ← proton, 9 %), et aucun pour l'étoile :
r_p (ou l'exposant 2π) exprimé avec m_e, α, Z₀ serait le test qui fait du milieu une théorie.

**R22 — Des quarks à n = 3 en Y : l'interaction forte comme tri-jonction, avec trois pôles libres
à 1/3 ?**
→ `quark_y.py`, 5/5. **La charge d'abord** : un Y de trois cordes porte q ∈ {±1/3, ±1} ; d, s, b
(−1/3) y tiennent, u, c, t (+2/3) n'y tiennent pas, +2/3 exige un nombre pair de cordes ; aucun
découpage du proton (6+, 3−) en trois Y(3) ne donne (2/3, 2/3, −1/3), seulement (1/3, 1/3, 1/3),
(1, 1/3, −1/3) ou (1, 1, −1). La proposition couvre la moitié des quarks. Ce que la parité permet :
u = 2 cordes (2+) ou 4 (3+, 1−) ; d = 1 corde (1−) ou 3 (1+, 2−) ; proton = 5 cordes (4+, 1−) ou
11 ; neutron = 4 (2+, 2−) ou 10. **La tri-jonction ensuite** : trois pôles en un point contiennent
au moins une paire de même signe (frustration) ; (+,+,−) lie exactement comme une paire, −Kδ²/s,
et (+,+,+) repousse. Une tri-jonction vaut donc une jonction : 2 MeV à 0,72 fm avec des pôles
unitaires (R20). C'est l'échelle de la force nucléaire résiduelle (deutéron 2,22 MeV), pas du
confinement (300 MeV par quark constituant, 0,9 GeV par fm de corde Y) : rapport 150 à 450. Avec
des pôles libres de e/3, le lien vaut K/(9s) = 0,16 MeV à 1 fm et n'atteint 2 MeV qu'à 0,08 fm,
14 fois trop faible pour le deutéron aux distances nucléaires. Enfin trois Y(3) exposent 9 pôles
libres, nombre impair : un pôle ne s'apparie jamais ; un méson (Y + anti-Y, 6 pôles) s'apparie
complètement. **Verdict** : la tri-jonction est une bonne image de la force nucléaire (MeV), pas
de l'interaction forte qui pèse le nucléon (centaines de MeV) ; et « n = 3 en Y » ne fait que les
quarks de charge −1/3.

**R23 — Le critère de R21 appliqué à l'étoile : r_p sort-il des constantes de la base ?**
→ `proton_radius_search.py`, 3/3. Expressions simples les plus proches de r_p = 0,8409(4) fm :
3r_e/10 (+0,5 %, 11 σ), 3r_e/π² (+1,9 %, le rapport d'aspect de la nappe), r_e/π (+6,7 %). Recherche
systématique (ƛ_e ou r_e × α^k × π^j × p/q × facteur d'échelle (n/3)^{2π}, 7590 candidats) : aucun
candidat à ±0,1 %, moins que les ~3 coups de hasard attendus. **r_p n'est pas dérivé ; l'étoile
garde son nombre propre.** Ce que la règle de parité dit du contenu : proton = (4+, 1−), les
cordes de l'anneau π⁺ ; neutron = (2+, 2−), les cordes de l'anneau π⁰. Mêmes cordes, forme
différente : m_p/m_π⁺ = 6,72, m_n/m_π⁰ = 6,96 ; dans les deux lectures de la base (anneau à r_e/2,
étoile à 4 modes de r_p) le rapport vaut 2r_e/r_p = 6,70, le même nombre ouvert que r_p. La
question devient : pourquoi les mêmes cinq cordes pèsent 140 MeV en anneau et 938 MeV en étoile.

**R24 — La masse de jonction : une inertie accordée par l'espace, croissante avec le nombre de
connexions ?**
→ `junction_valence.py`, 6/6. **La loi existe dans la base, mais elle est linéaire et plafonnée** :
dans la loi de Coulomb, une jonction équilibrée à k pôles lie comme ⌊k/2⌋ paires (k = 2 et 3 : une
paire ; 4 et 5 : deux ; 6 et 7 : trois) ; le pôle impair n'ajoute rien (frustration, R22). DÉRIVÉ.
**Ce qu'elle exclut** : la lecture à un seul centre (proton = 5 cordes sur un nœud, neutron = 4)
donne deux centres égaux, donc p = n + une corde + son Coulomb, le proton serait le plus lourd ;
observé : le neutron l'est de 1,29 MeV. **Ce qu'elle permet** : u = paire (2+, une jonction k = 2),
d = Y (1+, 2−, un centre k = 3, égal à k = 2 sous la loi) ; alors p = uud = 7 cordes (5+, 2−),
n = udd = 8 (4+, 4−), charges et parités justes, **et les anneaux de R15 ressortent du contenu en
quarks** : π⁺ = ud̄ = (4+, 1−), π⁻ = dū = (1+, 4−), π⁰ = uū = (2+, 2−). Le neutron a une corde de
plus que le proton : plus lourd, bon signe ; avec la part Coulomb du proton (~1,0 MeV) la corde
supplémentaire pèse 2,3 MeV à l'échelle du nucléon. **Ce qu'elle ne fait pas** : l'anneau du pion
(jonctions k = 2 seulement) pèse son mode, 140 MeV ; les ~930 MeV du baryon devraient siéger dans
son centre, alors que le centre Y du d, de même valence, pèse moins de 2,3 MeV : même k, masse 400
fois différente. À 2 MeV la paire, la loi linéaire demanderait ~930 connexions ; une jonction de
Coulomb n'atteint 930 MeV qu'à s = 1,5 am (pôles unitaires) ou 21 am (pôles adaptés). Et les
mésons légers atteignent la masse du proton sans aucun centre (η′ 958, a₀ 980) ; ρ/π = 5,55 à
contenu et topologie égaux, contre p/π⁺ = 6,72 : un facteur 5 à 7 naît dans une seule topologie,
donc le rapport anneau/étoile ne mesure pas une jonction. **Verdict** : la valence n'est pas la
variable, l'échelle l'est ; ce qui manque reste ce qui fixe la taille du centre.

**R25 — Ce qui fixe la taille du centre : le mécanisme de taille de la base (spin + moment)
appliqué au nucléon.** (suite de R24)
→ `nucleon_moments.py`, 5/5. Avec le fluide à c sur un anneau (S = R·E/c = ℏ/2, μ = qcR/2,
g = mc²/E_circ) : **la charge e entière sur un anneau**, μ_p fixe R = 2,79 ƛ_p = 0,587 fm (0,70 r_p)
et g_p = 5,586 signifie que 18 % de l'énergie du proton circule, 82 % est statique au centre
(électron : 50/50). **Le contenu de R24 sur deux anneaux** (cordes + à R₊, cordes − à R₋, mêmes
rayons pour p et n puisque même graphe) : μ_p et μ_n donnent R₊ = 3,75 ƛ_p = 0,789 fm (−6 % vs r_p)
et R₋ = 5,19 ƛ_p = 1,09 fm : les cordes négatives circulent à l'extérieur, comme la peau négative
du neutron l'exige ; deux données, deux inconnues, R₊ proche de r_p est le seul contenu. Les mêmes
anneaux comme charge statique échouent (r_p à 0,50 fm, ⟨r²⟩_n 6,5 fois trop négatif) : les moments
placent le fluide, pas la charge (R5 : charge aux pôles, courant sur l'arc). Le spin ℏ/2 sur
l'anneau + fait circuler 125 MeV, 13 % du proton. **Non fixé** : les 87 % statiques (~810 MeV) du
centre ; la moitié statique de l'électron venait de g = 2, le g du nucléon dit seulement combien
circule. La taille du centre reste le nombre manquant.

**R26 — Ce qui fixe les 810 MeV du centre ; piste : l'entreposage des bouts de deux cordes, qui
empêcherait leur séparation.**
→ `centre_search.py`, 5/5. Cible : E_s = m_p − E_circ = 813 MeV (R25). **Ce que la base offre tombe
en 1/L** : une cavité entre deux bouts entreposés (mode ℏcπ/ℓ) donne 813 MeV à ℓ = 0,763 fm = R₊
à 3 %, c'est le mode transverse de la nappe (R17) à la largeur du nucléon ; bonne échelle, mauvais
signe, car une énergie en 1/L baisse quand les bouts s'écartent (−461 MeV pour 1 fm) : elle ne
peut pas empêcher la séparation. Le coût d'une coupure (deux pôles adaptés neufs, 2ℏc/(π²w)) fait
813 MeV à w = 0,049 fm, sans rien qui fixe w. **La seule énergie qui croît avec la séparation** :
le flux du pôle confiné dans la nappe (tube de flux). Avec le pôle adapté δ = e/(π√α), la tension
vaut σ = δ²/(2ε₀A) = 2ℏc/(πA) ; pour un tube de rayon ƛ_p, **σ = 2(m_pc²)²/(π²ℏc) = 904 MeV/fm,
soit √σ = (√2/π)·m_pc² = 422 MeV, dans la fourchette du réseau (420–440 MeV)** ; 813 MeV est alors
0,90 fm de tube (σ·r_p = 760 MeV, −6,5 % ; ou un Y de trois bras de 0,30 fm) ; écarter les bouts
de 1 fm coûte +904 MeV. CONDITIONNEL : la ligne conductrice de la base étale la charge d'un pôle le
long d'elle (énergie en 1/L) ; garder le flux dans la nappe est une règle nouvelle (Wen,
supraconducteur dual), et le rayon ƛ_p est la longueur propre du proton, donc σ tiré de m_p est
une relation de cohérence, pas une dérivation de m_p. Réserve : un anneau de pion (140 MeV) paie
0,15 fm de tube, un tube de 0,9 fm en vaut six ; il faut une règle qui interdit la rupture (en
QCD la paire coûte ~1 GeV et la corde casse vers 1,2 fm). **L'entreposage, lu comme le maintien
dans la nappe du flux des deux bouts, a la bonne échelle et le bon signe.**

**R27 — L'entreposage comme entremêlage** (les bouts de deux cordes sont enroulés l'un autour de
l'autre, ce qui empêche leur séparation)
→ `entanglement.py`, 5/5. **Topologie** : le nombre d'enlacement de deux bouts entremêlés n'est
conservé que si les quatre bouts sont tenus (réseau fermé) ; une paire isolée se déroule par
rotation libre. Le verrou appartient donc au réseau, pas à la paire : un quark isolé ne tient
aucune torsade (cohérent avec « pas de quark libre »). **Énergie de mode** : pour une paire torsadée
à longueur axiale fixe 0,90 fm (le tube de R26) et rayon d'hélice ƛ_p, la longueur d'arc croît avec
les tours et le mode ℏcπ/s baisse (1 tour : −302 MeV ; 2 tours : −467 ; limite −690 = ℏcπ/ℓ) :
l'enroulement est spontané et le déroulement, nécessaire pour séparer, coûte jusqu'à 690 MeV.
Bon ordre de grandeur, mais c'est une **liaison** : la torsade tient les bouts, elle ne stocke pas
les 813 MeV. **Dual magnétique** : le fluide enroulé est un solénoïde de conducteur parfait, son
flux est conservé, et l'étirer à flux par tour fixe coûte σ_B = Φ₁²/(2μ₀A) ; avec un quantum h/e
par tour dans un tube de rayon ƛ_p, σ_B = (π²/4α)·σ_E = 338 × 904 MeV/fm = 306 GeV/fm ; pour
retrouver le réseau il faudrait un tube de 3,9 fm (plus grand que le proton) ou un flux de
0,054 h/e. Bon signe, mauvaise échelle : c'est le tube électrique de R26 qui tombe juste, et
σ_E = σ_B exige Φ = Z₀δ = (2√α/π)·h/e, qui n'est pas un quantum de flux. **Tresses** : trois bras
entremêlés sont une tresse à trois brins (Bilson-Thompson) ; BT donne à ses brins {−1/3, 0, +1/3}
et fait u = (+,+,0), d = (−,0,0), e = (−,−,−) avec trois brins ; la règle de la base (toute corde
±1/3) ne fait pas +2/3 à trois cordes (R22). **Une corde neutre** (la question ouverte de R1 : un
fluide à pôles sans charge nette) permettrait à la base de construire chaque quark comme une
tresse à trois brins, comme BT. Verdict : l'entremêlage verrouille (réseau fermé) et lie (mode
plus bas), il ne pèse pas ; les 813 MeV restent au tube de flux de R26.

**R28 — La corde neutre à l'essai : les quarks refaits à trois brins.**
→ `three_strand.py`, 7/7. Brins à {−1/3, 0, +1/3}, trois brins par fermion. **Ce que la corde neutre
achète** : (1) le spectre de charge exact, {0, ±1/3, ±2/3, ±1} et rien d'autre, alors que la règle
des chaînes autorisait ±4/3 (n = 4) et ±5/3 (n = 5), jamais observés ; (2) e⁻ = (−,−,−), ν = (0,0,0),
u = (+,+,0), d = (−,0,0), antiparticules par changement de signe ; **la couleur = la position du
brin impair** : u et d ont 3 arrangements, e et ν un seul ; (3) p = uud = (4+, 1−, 4×0) et
n = udd = (2+, 2−, 5×0), **tous deux 9 brins** (même compte, ce que p ≈ n exigeait) ; π⁺ = (3+, 3×0),
π⁻ = (3−, 3×0), π⁰ = (2+, 2−, 2×0), 6 brins ; Δ⁺⁺ = (6+, 3×0) = +2 ; un baryon est incolore quand
ses trois brins impairs occupent trois positions différentes (6 arrangements sur 27) ; (4) l'échelle
des leptons se relit : μ = e + 4 brins neutres (7), τ = e + 8 (11), **le pas de génération est
quatre brins neutres, deux DQD neutres**, la mère de R3. **Ce qu'elle coûte** : le neutrino (0,0,0)
à n = 3 pèserait m_e sous m = m_e(n/3)^{2π}, 10⁶ fois la limite KATRIN (0,45 eV, avril 2025 ; corrigé de 0,8 eV) ; seule la règle
des brins chargés porteurs du mode, le compte total fixant l'échelle, garde ν ≈ 0 avec e, μ, τ
inchangés (POSTULÉ). p et n ayant le même compte, l'argument de R24 (une corde de plus) tombe, et
m_d − m_u = (m_n − m_p) + 1,0 MeV (EM) = 2,3 MeV (réseau : 2,5) exige que le d, avec un seul brin
chargé, pèse plus que le u qui en a deux : la masse n'est pas un compte de brins. Tombent aussi la
règle de parité (u pair, d impair) et l'identité qui donnait à p les cordes du π⁺ (R23). Sous la
condition de spin de la base, un neutrino sous 0,45 eV mesure au moins 219 nm (corrigé de 123 nm). **Verdict** : la
corde neutre donne la structure (charges exactes, couleur, 9 brins pour p et n, générations en
DQD neutres) et ne donne toujours pas les masses ; R1 doit dire ce qu'est une corde sans charge.

**R29 — La règle du mode porté par les brins chargés ; ce qu'est le mode.**
→ `mode_rule.py`, 6/6. **Le mode** : le fluide court à c le long de la corde et se réfléchit aux deux
pôles ; l'onde stationnaire d'une demi-longueur d'onde entre les pôles est le mode, d'énergie
E = ℏcπ/ℓ_arc. Pour l'électron (3/4 de tour à R = 4ƛ/3) l'arc vaut 2πƛ = 2426 fm et E_mode =
m_ec²/2 exactement : la moitié qui circule (g = 2), l'autre moitié est statique aux pôles ; par
corde, 809 fm, le ℓ₁ = 2πR₃/3 de la base. Loi d'échelle tirée de l'échelle des leptons :
ℓ₁(n) = ℓ₁(3)(3/n)^{2π}, soit 3,94 fm au muon, 0,23 fm au tau, et ℓ₁(9) = 0,813 fm = r_p à 3 %
(coïncidence enregistrée). **La règle** : e, μ, τ inchangés (trois brins chargés, arc 3ℓ₁(n)) ; le
neutrino n'a pas d'arc chargé, donc pas de mode, m = 0 (< 0,45 eV, KATRIN 2025). Nucléons au compte n = 9 :
mode du proton sur 5 brins chargés = 153 MeV, du neutron sur 4 = 191 MeV ; la part de mode propre
à la base, m/|g|, vaut 168 (p) et 246 (n) MeV : −9 %, −22 %, et l'ordre n > p est bon ; les
~700–800 MeV statiques du centre sont hors de la règle. Pions au compte n = 6 : ℓ₁ = 10,4 fm et un
mode de 20 MeV pour le π⁺, contre les 140 MeV de l'anneau fermé (R16) : la fermeture fixe sa
propre échelle, la loi de compte ne vaut pas pour les anneaux. **Comme loi de masse** (chaque brin
chargé son mode) : à n = 3, u = 0,34 et d = 0,17 MeV, mauvais ordre (il faut m_d − m_u = +2,3 MeV) ;
à n = 9, p = 848 MeV (−10 %) et n = 678 (−28 %), mauvais ordre. **Verdict** : loi de mode à 10–20 %
(leptons, neutrino nul, part circulante des nucléons), pas loi de masse ; ce qui pèse le hadron
reste le centre statique.

**R30 — Creuser R1 : que fait le champ du pôle dans la nappe ? Le tube de flux de R26 est-il dans la
base ?**
→ `r1_field.py`, 5/5. **Ce que la base confine déjà** : la ligne bifilaire (D/r = 2 cosh π) garde
92 % de l'énergie de son champ transverse dans un rayon D et 99 % dans 3D, densité en 1/ρ⁴ au-delà :
le champ du fluide polarisé reste sur la ligne sans règle nouvelle, la ligne est sa propre nappe.
**Mais ce champ confiné ne donne une tension que si la charge par unité de longueur est fixe** :
avec e/3 par corde et une longueur libre, U = (e/3)²/(ε₀ℓ) = 4πK/(9ℓ) tombe en 1/ℓ, pas de
tension ; à la longueur fixée ℓ₁(9) = 0,81 fm, chaque corde stocke 2,47 MeV (la « corde de plus »
de R24/R29 à 2,3 MeV, +8 %), soit une tension de 3,0 MeV/fm, 300 fois sous le réseau. **Le pôle** :
un monopôle dans un tube conducteur de rayon ƛ_p est écranté, pas canalisé ; son champ décroît en
exp(−2,405 z/a), éteint en 0,09 fm, énergie locale ~Kδ²/a ≈ 95 MeV ; le flux ne parcourt jamais les
0,9 fm du tube de R26. **Ce qu'exigerait la tension du réseau** : une charge linéique fixe de
7,1 e/fm, c'est-à-dire des cordes de e/3 longues de 0,047 fm (19 par 0,9 fm), que l'échelle place à
n = 14 brins et non 9 ; ou un courant fixe de 4,8·10⁵ A, 13 fois le e·c/(2πƛ_p) de la base.
**Verdict** : la base ne peut pas tenir à la fois la règle de e/3 par corde de longueur libre et une
tension de tube de flux ; un fluide conducteur écrante le pôle au lieu de le canaliser ; R26 n'est
pas un mécanisme de la base telle qu'écrite. Les ~800 MeV du centre restent sans mécanisme ; la
seule piste chiffrée est une charge linéique fixe (R1 : le fluide aurait une densité de charge
propre, pas une charge par corde).

**R31 — La dernière piste chiffrée de R30 : un fluide à densité de charge linéique fixe.**
→ `fixed_density.py`, 4/4. La tension du réseau exige λ = 7,07 e/fm ; les cordes de l'électron
portent e/3 sur 809 fm, λ_e = 4·10⁻⁴ e/fm, 17 000 fois moins (tension 3·10⁻⁶ MeV/fm) : un seul
fluide ne peut pas avoir les deux densités, **la densité fixe est exclue par l'électron**. Une
densité qui suit l'échelle, λ = (e/3)/ℓ₁(n), donne σ = 4πK/(9ℓ₁²) = 3,0 MeV/fm au nucléon, 300 fois
trop peu, et n'atteint le réseau qu'à ℓ₁ = 0,047 fm, le n = 14 de l'échelle et non le 9 du proton.
Avec e/3 par corde et λ fixe, les longueurs seraient quantifiées à 0,047 fm : l'électron (3 cordes)
ferait 0,14 fm contre son arc de 2426 fm. **Verdict** : jonction de Coulomb (R24), mode (R29),
valence (R24), entremêlage (R27), tube de flux (R26/R30), densité fixe (ici) manquent tous les
~800 MeV du centre d'un facteur 100 à 300 ou par le signe : **le fluide de la base, une onde TEM à
c sur une ligne adaptée, n'a pas de tension.** L'interaction forte n'est pas dans l'électromagnétisme
de la base.

---

## Bilan au 19 septembre 2026 (R21–R31, ajouts au bilan du 16)

**Ce qui s'est ajouté au solide.**
- Trois brins à {−1/3, 0, +1/3} donnent exactement le spectre de charge observé et rien d'autre ;
  la couleur est la position du brin impair ; p et n ont 9 brins, les pions 6 ; les générations
  sont e + 4 ou 8 brins neutres (R28).
- Le mode est l'onde stationnaire entre les deux pôles, E = ℏcπ/ℓ_arc ; pour l'électron,
  m_ec²/2 exactement ; la règle du mode porté par les brins chargés tient comme loi de mode
  (leptons, neutrino nul, part circulante des nucléons à 10–20 %) (R29).
- Une jonction à k pôles lie comme ⌊k/2⌋ paires ; la tri-jonction à 2 MeV est l'échelle de la
  force nucléaire (R22, R24) ; μ_p et μ_n placent le fluide à 0,79 fm (+) et 1,09 fm (−) (R25).
- Le champ du fluide polarisé reste sur la ligne bifilaire par géométrie (R30).

**Ce qui s'est fermé.**
- r_p ne sort pas des constantes de la base (R23) ; la valence ne fait pas le GeV (R24) ;
  l'entremêlage verrouille et lie mais ne pèse pas (R27) ; le tube de flux n'est pas un mécanisme
  de la base, un fluide conducteur écrante le pôle (R30) ; une densité fixe est exclue par
  l'électron (R31) ; les comptes de brins ne sont pas des masses (R28, R29).

**Où on en est.** La base décrit charges, couleur, spin, moments, tailles, la force nucléaire et
les leptons ; elle ne pèse aucun hadron : les ~800 MeV du centre n'ont pas de mécanisme, et
toutes les routes électromagnétiques essayées manquent d'un facteur 100 à 300. Le fluide TEM à
c n'a pas de tension ; il faut soit un ingrédient non électromagnétique, soit un fluide qui n'est
pas une onde sur une ligne conductrice.

**R32 — Le fluide comme vortex plutôt que comme onde** (redessin de R1)
→ `vortex.py`, 5/5. **Ce que le vortex apporte** : sa circulation est un quantum conservé, pas une
charge libre de s'étaler ; un courant I stationnaire sur la ligne adaptée stocke Z₀I²/c par unité
de longueur, constant le long de la ligne, donc l'énergie croît avec la longueur : **le signe que
le centre exigeait (R26), sans règle nouvelle**. Deux lectures sur l'anneau de l'électron : l'anneau
de fumée (tourbillon poloïdal à c autour d'un cœur de rayon a, R/a = 37,1) s'auto-propulse à
0,073 c, ce n'est pas une particule au repos ; la boucle de courant (écoulement le long de
l'anneau, le R2/R4 de la base) est stationnaire et garde spin ℏ/2, μ_B et l'absence de rayonnement
(R11), mieux qu'une onde stationnaire : **le vortex, c'est la boucle de courant**. **Ce qu'il
coûte** : l'énergie d'écoulement d'une charge q à c sur un rayon R vaut 2Kq²/R ; pour q = e sur
l'anneau de l'électron, 7,5 keV, 1,5 % de m_e ; l'écoulement ne porte la moitié circulante
m_ec²/2 que si q = e/(2√α) = 5,85 e (la condition de spin réécrite en charge), le pôle adapté
3,73 e en porte 40 % ; la lecture « mode » de R29 est perdue. **L'échelle** : la tension de ce
vortex au rayon ƛ_p vaut ℏc/(4πR²) = 355 MeV/fm (réseau/2,5), le tube électrique de R26 donnait
904 ; les deux vont en m_p², le nombre est la longueur de Compton du proton, circulaire tant que R
n'est pas dérivé. **En plus** : deux lignes de vortex antiparallèles interagissent en
(μ₀I²/2π)·ln d par unité de longueur, potentiel logarithmique, force en 1/d, un confinement doux
entre lignes que l'onde n'avait pas ; au courant du réseau (3,4·10⁵ A), passer de 0,1 à 1 fm coûte
331 MeV par fm de ligne. **Verdict** : le vortex donne le signe (tension) et garde spin, moment,
non-rayonnement ; il perd la masse par mode et ne fixe toujours pas le nombre, qui reste ƛ_p.

**R33 — Un effet inductif amplificateur à chaque tour ?**
→ `inductive_winding.py`, 5/5. **Oui, et il est quadratique** : un brin chargé enroulé en hélice
(n tours par unité de longueur, cœur de rayon a) est un solénoïde, son champ vaut μ₀nI et son
énergie par unité de longueur est amplifiée de π(na)² par rapport au brin droit (10 tours/fm sur
ƛ_p : ×14). **La condition** : la charge par unité de longueur de trajet doit être fixe, chaque tour
portant son propre courant ; avec une charge totale e fixe, le courant par tour tombe quand le
trajet s'allonge et le gain s'annule exactement (u = K/(2ℓ²) = 0,9 MeV/fm quel que soit n). C'est
la circulation conservée du vortex (R32) qui autorise le gain. **Les nombres** : à la densité de
brin du nucléon (e/3 par 0,81 fm, brin droit 3,0 MeV/fm), la tension du réseau demande un gain de
297, soit na = 9,7 : 46 tours par fm sur ƛ_p, 42 tours dans le centre de 0,9 fm, 55 fm de corde,
68 brins de 0,81 fm et non 9. À la densité de l'électron (4·10⁻⁴ e/fm), la même tension demande
46 000 tours par fm, 54 000 fm de corde, 68 cordes d'électron : **l'exclusion de R31 tombe si le
nombre d'enroulement est libre, un seul fluide, enroulé ou non.** Seul le brin non apparié
s'enroule en solénoïde : torsader une paire bifilaire à courants opposés annule la composante
azimutale, les brins neutres sont inductivement inertes (cohérent avec R29). Le nombre
d'enroulement est la torsion Tw du brin (Lk = Tw + Wr, R27), un entier que la base possède ; la
valeur requise (~40 par nucléon à la densité de brin) n'est pas dérivée ; l'énergie électrique de
la charge enroulée (cylindre chargé écranté à r_p) ajoute un terme du même ordre ou plus grand et
abaisse les tours nécessaires à quelques dizaines par fm. **Verdict** : mécanisme réel, signe et
échelle atteignables avec le fluide de l'électron ; le nombre (la torsion) reste à fixer.

**R34 — Ce qui fixe la torsion Tw.**
→ `twist_search.py`, 5/5. Cinq candidats. **Topologie** : Tw = Lk − Wr ; Lk est un entier fixé à la
naissance (R4) et conservé, Wr vaut 0 pour un anneau plan ou un bras droit ; Tw est donc l'entier
avec lequel le brin est né : conservé, pas dérivé. **Énergie seule** : l'énergie du solénoïde croît
en Tw², un brin libre se déroule à Tw = 0 ; seule la conservation tient une torsion. **Quantification
du flux** : à la solution de R33 (46 tours/fm) le flux du cœur vaut 0,038 h/e ; un quantum entier
h/e donnerait 680 fois la tension du réseau ; le flux propre de l'anneau de l'électron,
(α/π)(ln(8R/a) − 2) = 0,0086 h/e, y tient 4,5 fois : pas d'entier naturel. **Adaptation à Z₀**
(R10 et R17 appliqués à la ligne hélicoïdale) : L′ = μ₀n²πa², C′ = 2πε₀/ln(b/a), Z = Z₀·na·√(ln(b/a)/2),
et Z = Z₀ fixe **na = √(2/ln(b/a)) = 1,20 (b = r_p) à 0,74 (b/a = 37,1) : environ un tour par rayon
de cœur, angle de pas 7 à 12°, Tw = 3 à 5 tours dans le centre de 0,9 fm**. C'est la seule règle
de la base qui fixe la torsion. **Conséquence** : le gain adapté π(na)² = 1,7 à 4,5 donne 5 à
14 MeV/fm à la densité de brin du nucléon, 66 à 170 fois trop peu ; la tension du réseau au pas
adapté exige une densité de trajet de 3,3 à 5,4 e/fm, des brins de e/3 longs de 0,06 à 0,10 fm
(le n = 13 de l'échelle) : **le nombre libre passe de Tw à la densité**. L'électron n'est pas touché :
son enroulement adapté sur son tube de 10,4 fm ajoute 0,03 MeV à 511 keV. Verdict : Tw est fixé
par l'adaptation à Z₀ à ~1 tour par rayon de cœur (DÉRIVÉ sous R10/R17) puis conservé ; ce qui
reste libre est la charge par unité de longueur de trajet du fluide.

**R35 — Ce qui fixe la densité de charge du fluide.**
→ `density_search.py`, 5/5. Fenêtre à atteindre (R34) : 3,3 à 5,4 e par fm de trajet. **Ce qui rate** :
la règle d'anneau avec l'échelle, λ = (e/3)/ℓ₁(9) = 0,41 e/fm, 11 fois trop peu ; la densité propre
de la boucle, e/(2πR₊) = 0,20 e/fm, 20 fois trop peu. **Ce qui tombe dans la fenêtre** : la charge
de pôle adaptée (R17, δ = e/(π√α) = 3,73 e) prise comme charge du fluide par brin, λ = δ/ℓ₁(9) =
**4,6 e/fm**. La tension du brin enroulé vaut alors 4πKλ² × gain, 660 à 1720 MeV/fm pour le pas
adapté avec une coupure b/a de 37 à 4 (0,7 à 1,9 fois le réseau), et exactement le réseau à
b/a = 14 : **aucun nombre posé à la main, δ vient de Z₀, ℓ₁ de l'échelle des leptons, le pas de Z₀.**
**Le test de cohérence sur l'électron** : la même règle donne à ses trois cordes de 809 fm une
énergie de ligne statique 3 × 2πKδ²/ℓ₁ = (9/π²)·m_ec² = 0,91 m_ec² (α s'annule) ; mais la base paie
déjà m_e avec mode + jonctions (R13), la règle surcompte de 466 keV, sauf si la moitié statique
(255 keV) est cette énergie de ligne, qu'elle manque d'un facteur 1,8 : CONDITIONNEL. **Sur les
nucléons** (enregistré, non revendiqué) : la même énergie de ligne par brin chargé à ℓ₁(9),
2ℏc/(πℓ₁) = 155 MeV, donne p = 5 × 155 + 153 (mode) = 926 MeV (−1,3 %) et n = 4 × 155 + 191 =
809 MeV (−14 %), mauvais ordre. **Verdict** : la densité est fixée si le fluide de chaque brin porte
la charge de pôle adaptée δ ; c'est la première fois que la tension du réseau sort des règles de
la base sans nombre libre, au prix d'un facteur 1,8 sur la moitié statique de l'électron et d'un
neutron trop léger de 14 %.

**R36 — Ce qui fixe la coupure b/a = 14.**
→ `cutoff_search.py`, 4/4. Avec λ = δ/ℓ₁(9) (R35), σ = (4ℏc/(πℓ₁²)) × 2π/ln(b/a). La bande du réseau,
√σ = 420 à 440 MeV (894 à 981 MeV/fm), correspond à b/a = 11,4 à 14,5. **Candidats de la base** :
la branche partenaire à la distance D, D/r = 2 cosh π = 23,2, donc ln(b/a) = π à 0,06 % près, gain
exactement 2, **σ = 8ℏc/(πℓ₁²) = 761 MeV/fm (−16 %)** ; le demi-écartement D/2r = cosh π = 11,6, gain
2,56, **σ = 976 MeV/fm (+8 %, dans la bande)** ; R₃/r = 37,1 → 661 ; r_p/ƛ_p = 4 → 1724 ; ℓ₁/ƛ_p →
1770 ; R₋/ƛ_p → 1453 ; (r_e/2)/ƛ_p → 1257. Seuls les deux rapports de l'adaptation à Z₀ approchent.
**Les deux lectures de l'adaptation encadrent le réseau** : 761 (b = D) et 976 (b = D/2), la bande
894–981 est entre les deux ; la coupure est donc fixée par la même adaptation qui fixe D/r, à
l'identification D ou D/2 près, soit ±15 % sur σ. **Forme fermée** avec ln(b/a) = π :
σ = 8ℏc/(πℓ₁(9)²) = (18·3^{4π}/π³)·m_e²c⁴/ℏc, **√σ = √(18/π³)·3^{2π}·m_ec² = 388 MeV** (réseau 420 à
440, −8 à −12 %) ; avec b = D/2, 439 MeV. La tension forte s'écrit avec m_e et l'exposant 2π seuls,
sans α ni Z₀ (ils s'annulent entre δ et l'adaptation). Verdict : DÉRIVÉ à 15 % près ; ce qui reste
est de dire si la charge enroulée voit sa partenaire à D ou à D/2.

**R37 — La charge enroulée voit-elle sa partenaire à D ou à D/2 ?**
→ `partner_distance.py`, 5/5. Tranché par l'électrostatique de la paire elle-même : deux fils ±λ de
rayon r à l'écartement D stockent (λ²/2πε₀)·arccosh(D/2r) par unité de longueur, soit par fil
(λ²/4πε₀)·arccosh(D/2r), la formule du cylindre seul avec ln(b/r) = arccosh(D/2r) = ln(D/r) à 0,06 %
près (D/2 serait 22 % à côté) ; la lecture par plan de symétrie donne la même chose, l'image d'un
fil à D/2 du plan est à D. **La coupure est D, sans ambiguïté.** Donc ln(b/a) = arccosh(D/2r) = π
exactement par l'adaptation (R10), gain 2, **σ = 8ℏc/(πℓ₁(9)²) = 761 MeV/fm, √σ = 388 MeV** ; le
réseau (420 à 440 MeV) est 8 à 12 % au-dessus en √σ, 16 % en σ. Le résidu n'est pas dans les
entrées : bande du réseau ±2,3 % ; l'exposant ajusté sur le muon (6,292 au lieu de 2π) déplace
ℓ₁(9) de 1,0 % (2 % sur σ) ; l'ancrage du muon 0,8 % ; le manque de 15 % est réel, le terme suivant
est l'écart entre l'hélice et un cylindre lisse (non calculé). L'adaptation de la double hélice
(coax + solénoïde), y = ln(b/a)/2π = 1/2, donne le terme solénoïde G′ = 1,5 et na = 0,69 tour par
rayon de cœur, cohérent avec R34. **Verdict** : DÉRIVÉ, la charge enroulée voit sa partenaire à D ;
la tension forte de la base est 8ℏc/(πℓ₁²), 15 % sous le réseau.

**R38 — L'écart entre l'hélice réelle et le cylindre lisse.**
→ `helix_vs_cylinder.py`, 5/5. Le modèle lisse (R34–R37) étalait la charge du brin enroulé le long
de l'axe à sa densité de trajet ; l'hélice réelle à n tours par unité de longueur sur un rayon a
met γ = √(1 + (2πna)²) unités de trajet, donc de charge, par unité d'axe : le fluide court à c le
long du fil, la densité axiale est γλ et la vitesse de phase axiale c/γ (ligne à onde lente). Au
pas adapté du modèle lisse (na = 0,69 à 0,80), γ = 4,45 à 5,1. **La correction est grande, pas
15 %** : pour une ligne adaptée le long de son trajet (Z = Z₀, R10), l'énergie par fm de trajet
vaut 4πKλ² = 380 MeV quel que soit l'enroulement ; par fm d'axe, γ fois plus. Au pas du modèle
lisse la tension réelle est donc 1690 à 1950 MeV/fm, et non 761 : le modèle lisse sous-comptait
d'un facteur 2,2 à 2,6 (+120 à +155 %) ; **le résidu de 15 % de R37 était un artefact du modèle**.
La tension s'écrit maintenant **σ = 4πKλ²·γ**, et le réseau (894 à 981, centre 904) exige
γ = 2,35 à 2,58 (2,376) : na = 0,34 à 0,38, angle de pas 25°, 2,4 fm de brin par fm d'axe ; avec
a = ƛ_p, 1,6 tour par fm et 1,5 tour dans le centre de 0,9 fm. L'adaptation « grossière » de R34
(L′ solénoïde + C′ coaxial), rendue cohérente avec l'onde lente (L′ = μ₀γ), donne na = 1,78,
γ = 11,2 et σ = 4270 MeV/fm, 4,7 fois le réseau : ce n'est pas un calcul d'hélice valable ; il
faut la théorie de l'hélice-gaine (Pierce) pour le pas, non faite. **Ce qui fixe le pas est
rouvert.** L'électron, non enroulé (3/4 de tour, γ = 1), n'est pas touché. Verdict : la tension
forte de la base est l'énergie de la ligne adaptée par unité de trajet (380 MeV/fm à la densité δ/ℓ₁)
multipliée par le rapport d'enroulement ; il manque la règle qui fixe γ ≈ 2,4.

**R39 — Ce qui fixe le pas γ ≈ 2,4.**
→ `pitch_search.py`, 5/5. **Correction à R38 d'abord** : la force n'est pas l'énergie par longueur
d'axe. Une ligne adaptée enroulée stocke E = u_trajet × s avec s = √(L² + (2πa·Tw)²) ; à Tw et cœur
fixes, dE/dL = u_trajet/γ ≤ u_trajet ; à trajet fixe, dE/dL = 0. L'enroulement ne peut pas fournir
une force au-delà de u_trajet = 380 MeV/fm (à λ = δ/ℓ₁(9)) ; le σ = 380γ de R38 est une énergie par
fm d'axe, pas une tension. Le 904 MeV/fm du réseau comme force exige u_trajet lui-même :
**« γ = 2,376 » est le rapport 904/380, pas un pas.** Aucune règle de la base ne fixe un pas de
toute façon (énergie plate en γ à trajet fixe, adaptation grossière qui surestime ; les
coïncidences tan ψ = 1/2, na = 1/3, 3π/4 ne viennent d'aucun mécanisme). **Ce qui ferme le facteur
sans enroulement** : l'autre charge de la base, la charge de vortex q = e/(2√α) = 5,85 e (R32, celle
qui porte l'énergie du spin ½) : (q/δ)² = (π/2)² = 2,467, à 3,8 % du 2,376 requis. Avec q par brin,
**u_trajet = 4πKq²/ℓ₁(9)² = πℏc/ℓ₁(9)² = 939 MeV/fm, √σ = 430 MeV, le centre de la bande du réseau
(420–440)** ; forme fermée √σ = (3/(2√π))·3^{2π}·m_ec², α et Z₀ s'annulant. **Le prix** : q par
brin sur les trois cordes de l'électron stocke 3πℏc/ℓ₁(3) = 2,30 MeV = 4,5 m_e ; dans l'électron, q
est la charge de l'anneau entier (2Kq²/ƛ = m_ec²/2 exactement) ; le nucléon en aurait besoin par
brin. Côte à côte : δ par brin → électron 0,91 m_e (×1,8 la moitié statique), nucléon 380 MeV/fm
(2,4 fois trop peu) ; q par brin → nucléon 939 (réseau), électron 4,5 m_e ; q par objet → spin ½
de l'électron, anneau du proton à 125 MeV, centre non couvert. **Verdict** : la base a le nombre
(πℏc/ℓ₁², √σ = 430 MeV) mais pas la règle qui dit quel brin porte la charge de vortex ; la route de
l'enroulement (R33–R38) se ferme comme mécanisme de force.

**R40 — La règle qui assignerait la charge de vortex.** (suite de R39)
→ `circuit_rule.py`, 5/5. Règle testée : **un quantum de circulation, de charge q = e/(2√α), par
circuit bifilaire fermé** (le fluide sort par une branche et revient par l'autre) ; une chaîne de
brins bout à bout est un seul circuit, une étoile a un circuit par bras (R20). **Électron** = un
circuit de trois brins (trajet 3ℓ₁(3) = 2πƛ) : l'énergie de ligne adaptée 4πK(q/trajet)² × trajet =
πℏc/(3ℓ₁) = m_ec²/2 exactement, la moitié circulante de R13, par la même formule que la tension du
nucléon ; μ et τ suivent par l'échelle. **Bras d'étoile** = un circuit d'un brin : tension
πℏc/ℓ₁(9)² = 939 MeV/fm, √σ = 430 MeV, dans la bande du réseau. Une règle, les deux secteurs, sans
nombre libre. **Mais** énergie = tension × longueur : un bras de ℓ₁(9) stocke 763 MeV ; cinq bras
chargés (proton à trois brins) pèseraient 3,8 GeV ; **un seul bras** donne 763 MeV, la part statique
du proton avec e sur un anneau (770 MeV, R25 A) à −0,9 % : le centre serait un circuit unique.
Parité de spin : ℏ/2 par circuit, nombre impair → spin demi-entier : leptons (1), quarks (3),
baryons (9) impairs, mésons (6) pairs ; cohérent, sans prédiction. **Verdict** : la règle des
circuits réconcilie la moitié de l'électron et la tension du réseau sans nombre libre ; elle ne
donne la masse du proton que si son centre est un seul circuit, contre le contenu à trois brins
(cinq bras chargés). Ouvert : quels brins se ferment en circuits.

**R41 — Quels brins se ferment en circuits ?**
→ `circuit_partition.py`, 6/6. Sous la règle des circuits, un circuit de k brins en série a un
trajet kℓ₁ et une énergie πℏc/(kℓ₁) ; la part statique du proton (770 à 813 MeV, R25) doit être la
somme sur ses circuits, soit Σ1/k_i = 1,01 à 1,07 en unités de 1/ℓ₁(9), avec πℏc/ℓ₁(9) = 763 MeV.
**Des 30 partitions des 9 brins, une seule a Σ1/k = 1 : {3, 3, 3}, trois circuits de trois brins,
les trois quarks, chacun un circuit à trois brins comme un lepton** ; elle donne 763 MeV (−1 % sous
770, −6 % sous 813). La bande est encadrée par {3, 3, 3} et {4, 3, 2} (13/12, 826 MeV, qui mélange
des brins de quarks différents et n'a pas de lecture) ; {8, 1} donne 858 ; tout le reste manque de
plus de 12 %. **Chaque circuit de quark stocke πℏc/(3ℓ₁(9)) = 254 MeV**, l'échelle du quark
constituant (m_p/3 = 313, −19 %) ; le quark est l'objet de l'électron (un circuit à trois brins) à
l'échelle ℓ₁(9), rapport d'énergie 3^{2π} = 996 exactement. Avec les parts circulantes (règle de
R29 153/191, base m/|g| 168/246) : p = 916 à 931 MeV (−2,4 à −0,8 %), n = 954 à 1009 (+1,5 à +7,4 %) :
bon ordre, écart p–n 30 à 60 fois trop grand. Le pion en deux circuits de trois brins fait 40 MeV à
ℓ₁(6) ou 508 à ℓ₁(9), jamais 140 : il reste l'anneau fermé de R16. Spin : trois circuits à ℏ/2
donnent ℏ/2 (↑↑↓), l'anneau + de R25 ne peut pas en porter un autre, il doit être la circulation
collective des circuits (ouvert). **Verdict** : les brins se ferment par quark, trois circuits de
trois ; la masse du nucléon en sort à 1 à 3 % (p) et 1,5 à 7 % (n) avec une règle et l'échelle des
leptons, sans nombre libre ; le quark constituant est un électron à l'échelle 9.

**R42 — La topologie finale en résumé ; ce qui fixe l'écart p–n.**
→ `pn_splitting.py`, 5/5. **Topologie finale (R28 à R41), en clair** : l'espace est un milieu de
cordes dipolaires neutres (DQD) adaptées à Z₀ ; tout fermion est trois brins portant chacun −1/3,
0 ou +1/3 (e = −−−, ν = 000, u = ++0, d = −00), la couleur étant la position du brin impair ; le
fluide de chaque brin est un vortex, pas une onde ; les trois brins d'un lepton forment un seul
circuit fermé (3/4 de tour) portant un quantum de circulation q = e/(2√α), dont l'énergie de ligne
πℏc/(3ℓ₁) est la moitié de la masse, l'autre moitié étant immobile aux deux pôles, avec l'échelle
ℓ₁(n) = ℓ₁(3)(3/n)^{2π} et n = 3, 7, 11 (chaque génération ajoute deux DQD neutres) ; un quark est
le même circuit à trois brins à l'échelle ℓ₁(9) = 0,81 fm (254 MeV), attaché en étoile ; un baryon
est trois circuits de quark (9 brins, 763 MeV immobiles) plus une circulation d'anneau à 0,8–1 fm
(125 à 170 MeV) qui porte le spin et le moment ; un méson est un anneau fermé de 4 à 6 brins à
r_e/2 (140 MeV) ; le neutron est un proton avec une boucle négative de type électron à 0,9–1,0 fm
accrochée par un joint ; la force nucléaire est la jonction pôle à pôle, 2 MeV à 0,7 fm ; la tension
forte est l'énergie de la ligne adaptée par unité de trajet, πℏc/ℓ₁(9)² = 939 MeV/fm (√σ = 430 MeV).
**L'écart p–n** : p = uud et n = udd sont les mêmes trois circuits et le même graphe de jonctions,
donc les 763 MeV immobiles et les joints s'annulent dans n − p ; ce qui diffère est le contenu des
brins, le neutron ayant un brin neutre de plus (5 contre 4) et un brin chargé de moins. Si le brin
neutre est un DQD complet (deux branches ±e/3, l'unité de l'espace, R9), son énergie bifilaire à
l'échelle du nucléon vaut (e/3)²/(ε₀ℓ₁(9)) = 4πK/(9ℓ₁) = **2,47 MeV = (2α/3)·3^{2π}·m_ec²**, la
part forte de n − p, contre 2,52 ± 0,29 sur réseau ; moins l'énergie de Coulomb du proton (0,86 à
1,03 MeV à r_p ; réseau 1,00 ± 0,16), **m_n − m_p = 1,44 à 1,61 MeV contre 1,293 : bon signe, +11 à
+25 %**, sans nombre libre (α, m_e, 2π, le compte 9). La même règle sur les pions rate (1,9 MeV
contre 4,59 avec uū, mauvais signe avec dd̄) : l'anneau du pion n'est pas fait de circuits. Le
résidu de 11 à 25 % est dans le terme de Coulomb du proton, dont la géométrie n'est pas fixée.

**R43 — Ce qui fixe la géométrie du terme de Coulomb du proton.**
→ `coulomb_geometry.py`, 5/5. Avec les charges de quark q_i = (2/3, 2/3, −1/3) pour p et
(2/3, −1/3, −1/3) pour n, E_C = S·Σq_i² + M·Σq_iq_j (S : une charge unité dans la géométrie d'un
quark ; M : deux charges unité à l'écartement des quarks). **Ce qu'il faut** : E_C(p) − E_C(n) =
2,474 − 1,293 = 1,18 MeV ; Σq² = 1 (p), 2/3 (n) ; Σq_iq_j = 0 (p), −1/3 (n) ; donc S + M = 3,54 MeV.
**Le terme mutuel est sans paramètre dans la base** : charge aux pôles (R5), bras à 120° dont les
bouts sont à ℓ₁(9) du centre, écartement √3·ℓ₁ = 1,41 fm : M = K/(√3ℓ₁) = 1,02 MeV ; le Coulomb
inter-quarks du proton s'annule exactement, celui du neutron vaut −0,34 MeV. **Le terme propre
demande la taille de la charge** : étalée le long du brin (barreau de 0,81 fm) avec pour épaisseur
la largeur de nappe de l'électron ramenée à l'échelle, w₉ = (4ƛ_e/π²)·3^{−2π} = 0,157 fm (R17) :
S = (K/ℓ₁)(ln(2ℓ₁/w) − 1) = 2,37 MeV, S + M = 3,39 MeV, **m_n − m_p = 1,34 MeV (+3,8 %)** ; la
constante du logarithme et l'écartement font varier le résultat entre 1,09 et 1,34 MeV (−16 à
+4 %) : la base fixe la géométrie à ±10 % près. La même géométrie donne le rayon de charge du
proton : charges à ℓ₁(9) du centre, √⟨r²⟩_p = ℓ₁(9) = 0,813 fm (−3,4 % contre 0,841) ; ⟨r²⟩_n = 0
contre −0,116 fm² (la peau négative demande la boucle extérieure de R19/R25). Sans l'épaisseur de
la base, les alternatives sont des ajustements : pôles ponctuels de rayon 0,29 à 0,34 fm, sphères
tangentes de 0,45 fm (d = 0,89 fm), sphère uniforme au r_p mesuré (+12 %). **Verdict** : le mutuel
est dérivé (0 pour p, −0,34 pour n), le propre l'est à ±10 % avec la nappe de R17 comme épaisseur ;
l'écart p–n sort à +4 % (1,34 MeV) avec α, m_e, 2π, le compte 9 et la largeur de nappe.

**R44 — Ce qui fixe la constante du logarithme.**
→ `log_constant.py`, 5/5. L'énergie propre d'une charge q étalée sur une longueur ℓ avec une taille
transverse a vaut (Kq²/ℓ)[ln(2ℓ/a) + c] : il y a la constante c et la coupure a à fixer. **Le −1 est
dérivé** : pour une charge linéique uniforme de longueur ℓ, potentiel pris à la distance a de la
ligne, c = −1 exactement (vérifié par intégration directe) ; pour un anneau fermé de même
longueur, c = −1 − ln(π/2) = −1,45 ; l'arc d'un circuit fermé est entre les deux. **La coupure est
la section** : le brin de la base est une plaque de largeur w (R17, w = d) ; une bande mince de
largeur w a la capacité d'un cylindre de rayon w/4 (classique), donc a = w/4 = 0,039 fm à
w₉ = 0,157 fm ; un carré plein de côté w donnerait 0,59w, un cylindre inscrit w/2 ; **le a = w de
R43 était un cylindre plus large que la nappe, pas une section de la base.** **La longueur** : la
charge d'un quark s'étale sur ses brins chargés (R28), deux pour u (2ℓ₁), un pour d (ℓ₁), donc
S_u ≠ S_d ; R43 prenait un barreau de ℓ₁ par quark. Les huit combinaisons vont de 0,52 à 1,60 MeV ;
**la paire propre à la base, plaque (a = w/4) et brins chargés, donne m_n − m_p = 1,32 MeV
(+2,4 %)** ; le 1,34 de R43 venait de deux choix hors base (a = w, un barreau) ; les variantes à
section carrée donnent 1,03 (−20 %) et 1,49 (+15 %). La fermeture en anneau (c = −1,45) donnerait
1,41 MeV (+9 %) : le reste est la lecture ouverte ou fermée de l'arc chargé du quark ; l'écran de la
plaque partenaire n'est pas calculé. **Verdict** : avec la section de R17 et le contenu de R28, la
constante est fixée et l'écart p–n sort à +2,4 % ; entrées : α, m_e, 2π, le compte 9, la largeur
de nappe (elle-même de g = 2 et Z₀).

**R45 — L'écran de la plaque partenaire.**
→ `partner_screening.py`, 4/4. **Comptabilité d'abord** (R42/R44) : un brin chargé est une branche
seule portant e/3 (la charge étant la branche non appariée), un brin neutre un DQD complet, deux
plaques conductrices flottantes ±e/3 à l'écart d = w. Un brin chargé n'a donc pas de plaque
partenaire propre ; ce qui l'écrante, ce sont les DQD neutres du même quark : un pour u = (+,+,0),
deux pour d = (−,0,0). Une plaque partenaire portant la polarisation ±δ ajouterait un terme croisé
2πKqδ/ℓ = 14 MeV par brin chargé et déplacerait m_n − m_p de ∓14 MeV : exclu, la comptabilité
« branche seule » est forcée. **Calcul** : méthode des moments en 2D sur la section ; bandes
conductrices de largeur w, la bande chargée porte λ, chaque plaque neutre porte zéro et flotte à
son potentiel ; le champ lointain étant le même avec ou sans voisins, les voisins ne changent que
le rayon effectif a_eff de la bande chargée. Validation : bande isolée, a_eff = w/4 à 0,2 %. **Résultat** :
à l'écartement de centres s = w (bandes qui se touchent), a_eff croît de 1,47 (u, un DQD) et 1,98
(d, deux DQD) ; à s = 2w, 1,05 et 1,10 ; à 3w, 1,02 et 1,05 : plus fort pour le d, grand seulement au
contact. **Sur m_n − m_p, les écrans de u et de d se compensent presque** dans (4/9)S_u − (1/9)S_d :
1,324 → 1,342 MeV au contact (+1,4 %), inchangé au-delà de 1,5w. L'écran change le résultat de
moins de 1,5 % ; **le +2,4 % de R44 tient.** Verdict : DÉRIVÉ ; le terme de Coulomb du proton est
fixé par la section de R17, le contenu de R28 et la géométrie en étoile, écran compris.

**R46 — Ce qui fixe la largeur du ruban.**
→ `ribbon_width.py`, 5/5. L'adaptation à Z₀ ne fixe que la forme (Z = Z₀·d/w = Z₀ ⇔ w = d, à toute
taille, R17 A). **La taille vient de g = 2** : les deux jonctions de pôles adaptés, ℏc/(π²w) chacune,
portent la moitié statique de la masse (R13, R17 D) : 2ℏc/(π²w) = mc²/2, donc w = 4ƛ/π² = 0,405 ƛ,
156,5 fm pour l'électron ; le rapport w/ℓ₁ = 6/π³ = 0,19 est le même à toute échelle, d'où
w₉ = w_e·3^{−2π} = 0,157 fm. Entrées : g = 2 (mesuré 2,0023), δ tiré de Z₀, et la lecture « écart
des pôles = largeur » (R17 C). **Rien de plus fondamental ne la fixe** : w/r = 15,0 (rayon de tube du
manuscrit), w/D₀ = 0,65 (écartement des fils), w/ℓ₁ = 0,19, w/ƛ = 0,405 sont des rapports sans
règle derrière. **L'écart p–n n'est qu'un test faible de w** : il y entre par un logarithme qui se
compense presque entre u et d ; w/2 donne −11 %, 2w +11 %, +10 % sur w +1,5 % : le +2,4 % de R44
fixe w à un facteur 2 près, pas mieux. **Le vrai test** reste le mode transverse de la nappe,
ℏcπ/w = (π³/4)·m_ec² = 3,96 MeV pour l'électron (R17 E), jamais observé ; la sortie « fluide TEM
seulement » reste un postulat. Verdict : w est fixée par le moment magnétique de l'électron (g = 2)
via l'énergie de jonction, CONDITIONNEL à la lecture des pôles ; c'est le nombre le moins testé
de la chaîne, et son test est un électron excité à 4 MeV qui n'existe pas.

**R47 — Ce qui interdit le mode transverse à 4 MeV.**
→ `transverse_mode.py`, 5/5. Le 3,96 MeV est la coupure TE₁ du guide de l'électron, ℏcπ/w avec
w = 156,5 fm : une notion d'**onde**. Dans la lecture « onde » (R29) rien ne l'interdit, et rien
n'interdit non plus les harmoniques du mode d'arc : des électrons excités à 0,766 et 1,02 MeV
(harmoniques) et à 4,47 MeV (transverse), tous exclus par l'expérience (aucune résonance dans la
diffusion Compton au MeV, échelle de compositeness au-delà de 10 TeV). **Dans la lecture
« vortex » (R32, R40) il n'y a pas d'onde** : le fluide est une circulation stationnaire portant un
seul quantum conservé q = e/(2√α), d'énergie πℏc/trajet fixée par le quantum et le trajet ; il
n'y a ni harmonique (un écoulement stationnaire n'a pas de n-ième harmonique) ni mode transverse
(pas d'onde, pas de coupure). Un second quantum doublerait la charge circulante (11,7 e) et
quadruplerait l'énergie (1,02 MeV) : un autre objet, pas un électron excité. **Les nombres ne
changent pas** : 4πKq² = πℏc exactement, donc l'énergie de circuit égale l'énergie du mode en
demi-onde pour tout trajet ; tout R29–R45 tient avec « mode » lu comme « circuit ». Ce qui reste
excitable, ce sont les formes et les topologies, pas les modes : les hadrons en ont (Δ − N = 294 MeV
contre un circuit de quark à 254 MeV, +16 %), les leptons n'ont qu'une forme. **Verdict** : le mode
à 4 MeV n'est pas interdit par une règle, il est absent ; c'était un artefact de la lecture en onde,
et R32 le supprime en même temps que les harmoniques de l'électron.

**R48 — Ce qui fixe la forme excitée Δ à +294 MeV.**
→ `delta_shape.py`, 6/6. Le Δ(1232) a le contenu du nucléon (Δ⁺ = uud) et le spin 3/2 ; R6 le lit
comme l'étoile symétrique (trois axes → 3/2) contre l'étoile asymétrique du nucléon (un axe → 1/2).
Dans l'image des circuits, les trois circuits de quark sont identiques dans les deux (763 MeV
immobiles) ; ce qui diffère est la circulation d'anneau qui porte le spin, S = R·E_circ/c (R25) :
**le nucléon a besoin de ℏ/2, le Δ de 3ℏ/2, donc E_circ(Δ) = 3·E_circ(N) au même rayon et
Δ − N = 2·E_circ(N)** : les circulations des trois circuits alignées (R41 F) au lieu de deux contre
une. Avec les deux lectures de l'anneau de R25 : 125 MeV (brins + à R₊ = 0,79 fm) → 250 MeV (−15 %) ;
168 MeV (e sur un anneau à 0,59 fm) → 336 MeV (+14 %) : **elles encadrent les 294 MeV mesurés.**
En inversant : E_circ(N) = 147 MeV, rayon d'anneau 0,671 fm (entre les deux rayons de R25) ; alors
N = 763 + 147 = 910 MeV (−3,0 %) et Δ = 763 + 441 = 1204 MeV (−2,3 %), tous deux à 3 % avec un seul
rayon. Test de ce rayon : le Δ⁺⁺ (uuu, charge 2e) avec toute sa charge à 0,671 fm a μ = 2(R/ƛ_p)·μ_N
= 6,4 μ_N, dans la fourchette mesurée 3,7 à 7,5 (enregistré). Une interaction spin-spin
électromagnétique entre circuits (l'analogue de l'hyperfin du modèle des quarks) vaut ~0,02 MeV :
exclue comme mécanisme ; l'écart est de la circulation, pas du magnétisme. **Verdict** : le Δ est
le nucléon avec trois fois sa circulation d'anneau ; DÉRIVÉ à ±15 % avec les rayons de R25 ; le
rayon exact (0,67 fm) n'est pas fixé par la base.

**R49 — Ce qui fixe le rayon de l'anneau à 0,67 fm.**
→ `ring_radius.py`, 5/5. Cible : R = ℏc/(2 × 147 MeV) = 0,671 fm ; dans le langage de la base,
R = ƛ_p/f avec la fraction circulante f = 0,313 (l'électron a 3/4), E_circ/m = f/2 = 0,157. **Les
longueurs de la base à l'échelle 9** contre 0,671 fm : le rayon de circuit R_c = 3ℓ₁/(2π) = 0,388 fm
est √3 fois plus petit (à 0,1 %), ƛ_p est π fois plus petit (1,6 %), le reste est sans rapport.
**L'étoile de trois anneaux-circuits** : passant par le centre, leurs centres sont à R_c et
l'écartement entre quarks vaut √3·R_c = 0,672 fm, le rayon cherché à 0,1 % ; mutuellement
tangents, leur enveloppe extérieure R_c(1 + 2/√3) = 0,836 fm est le rayon de charge du proton à
0,6 % (r_p n'est une entrée nulle part), centres à 0,448 fm, rayon quadratique 0,593 fm. **Aucun
mécanisme ne sélectionne √3·R_c** : un écoulement le long des arêtes du triangle des quarks porte
S = R_in·E/c avec le rayon inscrit R_in = R_c/2 (E_circ serait 508 MeV) ; le rayon propre du circuit
non apparié donne 254 MeV ; aucun des deux n'est 147. L'identification R = √3·R_c = (3√3/2π)·ℓ₁(9)
est une coïncidence à 0,1 %, pas une dérivation. Si on l'accepte, tout sort de ℓ₁(9) seul :
N = 910 MeV (−3 %), Δ = 1204 (−2,3 %), μ(Δ⁺⁺) = 6,4 μ_N, r_p = 0,836 fm (+0,6 %) ; mais μ_p exigerait
0,87 e en circulation à ce rayon, pas une charge propre (enregistré). **Verdict** : deux
coïncidences géométriques de la même étoile de circuits (0,672 et 0,836 fm) ; le rayon de
l'anneau n'est pas dérivé, il manque la règle qui dit sur quel cercle la circulation collective
des trois circuits tourne.

---

## Bilan au 19 septembre 2026, suite (R32–R49 ; 44 scripts, tous PASS)

**Le redessin qui a tout débloqué : le fluide est un vortex, pas une onde (R32).** Un courant
stationnaire portant un quantum de circulation par circuit fermé, de charge q = e/(2√α), dont
l'énergie 4πKq²/trajet = πℏc/trajet est identique à l'ancienne « note » en demi-onde (R47) : les
nombres de R29–R45 tiennent, les harmoniques et le mode transverse à 4 MeV disparaissent.

**Ce qui est dérivé (avec α, m_e, l'exposant 2π, le compte 9 et la largeur de nappe).**
- Le quark est l'objet de l'électron, un circuit de trois brins, à l'échelle ℓ₁(9) = 0,81 fm :
  254 MeV chacun ; le nucléon en a trois (763 MeV immobiles), partition unique des 9 brins (R40, R41).
- La tension forte : πℏc/ℓ₁(9)² = 939 MeV/fm, √σ = 430 MeV, au centre de la bande du réseau
  (420–440), α et Z₀ s'annulant (R39, R40).
- L'écart neutron–proton : le brin neutre de plus est un DQD dont l'énergie bifilaire vaut
  (2α/3)·3^{2π}·m_ec² = 2,47 MeV (réseau 2,52 ± 0,29), moins le Coulomb du proton fixé par la
  section de R17 (plaque, a = w/4) et le contenu de R28 (charge sur les brins chargés) : 1,32 MeV
  contre 1,293, +2,4 %, écran des voisins compris (R42–R45).
- Le Δ est le nucléon avec trois fois sa circulation d'anneau : ±15 % avec les rayons de R25 (R48).
- La tri-jonction à 2 MeV (force nucléaire), la loi ⌊k/2⌋ des jonctions (R22, R24).

**Ce qui est conditionnel ou coïncidence.**
- La largeur de nappe w = 4ƛ/π² vient de g = 2 via la lecture « écart des pôles = largeur » ;
  l'écart p–n n'y est sensible qu'à un facteur 2 près (R46).
- Le rayon de l'anneau du nucléon, 0,67 fm : égal à √3 fois le rayon de circuit à 0,1 %, et
  l'enveloppe de trois circuits tangents vaut r_p à 0,6 % ; sans mécanisme (R49).
- Le neutron à +1,5 à +7 % (R41), μ_p exigeant 0,87 e en circulation (R49), le spin compté par
  circuits et par anneau (R41 F).

**Ce qui est fermé.** L'enroulement comme mécanisme de force (R39), le pas d'hélice comme
variable (R38–R39), le tube de flux dans la base telle qu'écrite (R30), la densité fixe (R31),
les comptes de brins comme masses (R28, R29).

**Ce qui reste.** La règle qui dit sur quel cercle tourne la circulation collective des trois
circuits (le 0,67 fm) ; ce qui fixe le pion à r_e/2 ; pourquoi 2π et 3, 7, 11 ; où se range la
moitié statique de l'électron quand le fluide est un vortex ; le −1 sous 2π.

**R50 — Où se range la moitié statique de l'électron quand le fluide est un vortex** (point ouvert
du bilan R32–R49).
→ `static_half_vortex.py`, 3/3. Le circuit donne la moitié circulante exactement (R40 A) ; g = 2
exige l'autre moitié immobile et hors du circuit (R13). **Elle est aux deux pôles libres** du 3/4 de
tour, qui portent la charge adaptée δ = e/(π√α) (R17) : Kδ² = ℏc/π² exactement (α s'annule), et deux
pôles sphériques de rayon w/2 ont une énergie propre 2Kδ²/w = 2ℏc/(π²w) = m_ec²/2 exactement à
w = 4ƛ/π² : c'est le champ propre des pôles à la demi-largeur du ruban, identique à la lecture
« jonction à l'écart w » de R17 ; le vortex n'y change rien. La lecture n'est pas libre : des disques
de rayon w/2 donnent π/2 de plus (0,40 MeV, 0,79 m_e), le rayon de bande w/4 donne le double
(0,51 MeV, toute la masse) ; seule la sphère de rayon w/2 tombe sur la moitié. Total : circuit
255,5 keV + deux pôles 255,5 keV = m_ec² exactement, le partage 1/2 : 1/2 qu'exige g = 2, et les
deux parts vont en 1/ℓ₁, donc μ et τ gardent g = 2 sur l'échelle. **Verdict** : point fermé ; la
moitié statique est l'énergie propre des deux pôles, avec la même ambiguïté géométrique (sphère,
disque, bande : facteurs π/2 et 2) que celle de R44.

**R51 — Ce qui fixe la forme du pôle.**
→ `pole_shape.py`, 5/5. L'énergie propre du pôle vaut U = F·Kδ²/w avec F fixé par la forme de la
charge au bout du ruban à section carrée (R17, w × w) ; la moitié statique exige F = 1 (une sphère
de rayon w/2) à w = 4ƛ/π², toute autre forme rééchelonne w par F. Méthode des moments en 3D
(panneaux carrés, conducteur équipotentiel), validée : sphère c = 0,50 (F = 1,00), cube c = 0,659
(littérature 0,6607, F = 0,76), plaque carrée c = 0,362 (littérature 0,3667, F = 1,38), disque F = π/2.
**Le pôle propre à la base** : le fluide entassé au bout du tube par la force centrifuge (R5)
remplit la section carrée sur une longueur ~w, un **bouchon = cube de côté w, F = 0,76** ; des
bouchons plus longs (2w, 4w) donnent 0,58 et 0,42 ; la sphère n'est pas une forme de la base.
Conséquence : w = F × 4ƛ/π², soit pour le bouchon w_e = 118 fm (0,307 ƛ) et w₉ = 0,119 fm. Sur la
seule observable touchée, m_n − m_p (règle de R44) : bouchon 1,27 MeV (−1,8 %), sphère 1,32 (+2,4 %),
plaque 1,39 (+7 %), disque 1,41 (+9 %) : toute forme reste à 10 %, le bouchon fait le mieux.
**Verdict** : la forme est fixée par R5 (un bouchon qui remplit la section), pas par l'énergie (un
brin conducteur étalerait la charge, R30) ; elle ramène w à 0,76 de sa valeur et l'écart p–n à −1,8 %.

**R52 — Ce qui fixe le mécanisme d'entassement de R5.**
→ `pileup_mechanism.py`, 5/5. Trois lectures. **Barre** (spin_rod.py) : une barre tournant autour
de son point de brisure jette le fluide au bout, la force centrifuge bat l'étalement de Coulomb
par ~50, l'entassement est complet ; mais sur un anneau ou un circuit fermé la force centrifuge est
la même partout, rien ne s'entasse : il faut une asymétrie, un bout ouvert ou un coude. **Onde**
(R17 B) : un bout ouvert réfléchit le fluide, nœud de courant et ventre de charge ; l'amplitude de
charge d'UN quantum ℏω sur une ligne adaptée vaut √(4ℏ/πZ₀) = e/(π√α) = 3,73 e, quelle que soit la
fréquence : c'est ce qui a fixé δ ; l'entassement est le ventre, sa taille est fixée par le mode,
pas par un équilibre de forces. **Vortex** (R32) : les « pôles » sont les deux demi-tours de
l'épingle ; le flux de quantité de mouvement du fluide exige une force centripète u/r_b par unité
de longueur de coude, fournie, si le fluide est auto-confiné, par un champ transverse
λ/(ε₀r_b), c'est-à-dire des charges ±πwλ déplacées sur les parois externe et interne du coude :
avec λ = δ/ℓ₁, Q = π(w/ℓ₁)·δ = (6/π²)·δ = 0,61 δ (0,46 δ avec la largeur du bouchon), sur la taille
du coude ~w (le bouchon de R51) — **un dipôle, de charge nette nulle, pas un entassement**.
Conséquence pour la moitié statique (R50), qui exige δ entier à chaque pôle : avec le seul dipôle
de coude, l'énergie de pôle tombe à 0,28 (0,61² × 0,76) et la largeur devrait descendre à 44 fm
pour garder g = 2, ramenant m_n − m_p à 1,07 MeV (−17 %). **Verdict** : le mécanisme de R5 est fixé
dans la lecture onde (réflexion au bout ouvert, δ tiré de ℏ et Z₀) et pas dans la lecture vortex
(dipôle de coude de 0,6 δ, sans charge nette) ; la base doit dire si le circuit de l'électron est
ouvert (deux bouts réfléchissants) ou fermé (une épingle) : R40 et R50 ont utilisé les deux.

**R53 — Le circuit de l'électron est-il ouvert ou fermé ?**
→ `open_or_closed.py`, 5/5. Tranché par les quatre choses que la base revendique pour l'électron :
μ = μ_B (g = 2,0023), S = ℏ/2, pas de rayonnement (R11), pas d'état excité (R47). **Arc ouvert avec
onde stationnaire** (les pôles réfléchissants de R17) : une onde stationnaire est deux ondes qui se
croisent, courant net nul, donc μ = 0 ; ses charges de bout oscillent à 255 keV/ℏ = 3,9·10²⁰ rad/s
et rayonnent ; elle a des harmoniques : exclu trois fois. **Épingle fermée** (aller sur une branche,
retour sur l'autre, écart w = 0,30 R le long des 3/4 de tour) : les deux courants s'annulent sauf
sur la bande entre les branches, μ = (w/R)·μ_B = 0,30 μ_B : exclu par le moment. **Anneau fermé à
sens unique** : μ = qcR/2 = μ_B pour qR = eƛ (e à ƛ, ou les 3e/4 circulants de R12 à 4ƛ/3) ;
S = R·E_circ/c = ℏ/2 avec E_circ = m/2 (3m/8 à 4ƛ/3) ; stationnaire, pas de rayonnement ; vortex,
pas d'harmonique : la seule lecture qui passe les quatre. **Le circuit est fermé et à sens unique.**
Conséquences : (i) la charge qui circule est e (ou 3e/4), pas e/(2√α) = 5,85 e, qui donnerait
μ = 5,85 μ_B ; la « charge de vortex » de R32 est l'identité 4πKq² = πℏc, pas une charge, et
l'énergie de circuit πℏc/trajet est l'énergie de spin ½, ℏc/(2R), d'un quantum : les nombres de
R39–R45 tiennent tels quels ; (ii) pas de pôles libres : la moitié statique n'est pas aux pôles,
R50 et R52 tombent, et avec eux la dérivation de la largeur par deux jonctions de pôles (R17 D) :
**w = 4ƛ/π² est désormais un nombre sans dérivation** ; l'écart p–n garde sa sensibilité de ±11 %
par facteur 2 sur w (R46). **Rouvert** : ce qui fixe la moitié statique, « sur l'axe de rotation »
selon R13, le centre de l'anneau, où la base n'a pas encore d'énergie.

**R54 — Ce qui fixe la moitié statique au centre de l'anneau.**
→ `static_half_centre.py`, 4/4. La moitié doit ne porter ni courant (pas de μ), ni moment cinétique
(pas de S), et valoir m_ec²/2 (g = 2). L'énergie de champ propre de l'anneau, (1/2)LI², fait 0,6 keV,
0,1 % de la moitié : exclue. Une seconde circulation au centre (« tournant sur elle-même », R13)
porte ℏ/2 par quantum (R40 D) et doublerait ou annulerait le spin ; seule une paire
contra-rotative (S = 0) survit, sans règle pour sa taille : non fixée. **Les jonctions de
l'anneau** : un anneau fermé de trois brins a trois jonctions ; une jonction est statique (pas de
courant, pas de S, pas de μ) et porte l'énergie pôle à pôle Kδ²/D = ℏc/(π²D), avec δ = e/(π√α) et
D l'écart des brins (R17 C, R24). **Trois jonctions valent m_ec²/2 pour D = 6ƛ/π² = 0,608 ƛ =
235 fm** ; l'écart propre du DQD de la base, D₀ = 2cosh π × ƛ/37,1 (manuscrit) = 241 fm, donne
0,487 m_e, à 2,7 % : la moitié statique est les trois jonctions à l'écart du DQD, ce qui fixe le
rayon de tube à ƛ/38,1 (manuscrit : 37,1). Ceci remplace la largeur à deux jonctions de R17
(4ƛ/π²) par l'écart à trois jonctions 6ƛ/π² (×1,5), et la moitié statique ne se lit plus au centre
mais aux points immobiles de l'anneau. Conséquences : g = 2 conservé sur l'échelle (énergie de
jonction en 1/D ∝ 1/ℓ₁) ; à l'échelle du nucléon l'écart vaut 0,236 fm et m_n − m_p passe à
1,35 MeV (+4,5 %, pôle bouchon) ou 1,40 MeV (+8 %, pôle sphère). **Verdict** : DÉRIVÉ à 2,7 % près,
et la géométrie du DQD (le 37,1 du manuscrit) est retrouvée depuis g = 2.

**R55 — Ce qui fixe l'exposant 2π.**
→ `exponent_2pi.py`, 5/5. **Ce que les données disent** : avec (e, μ) seuls l'exposant vaut 6,2926,
avec (e, τ) seuls 6,2758 ; 2π = 6,2832 est entre les deux, à 0,016 % de leur milieu : p est fixé à
±0,15 % et 2π est dedans. Parmi ~1000 constantes simples à deux facteurs (entiers, fractions, π, e,
√2, √3, leurs produits, quotients et sommes), **seul 2π** tombe à 0,15 % du milieu ; les suivantes
sont à 0,8 % ou plus. **Koide** : l'échelle à 2π donne Q = Σm/(Σ√m)² = 0,6683 contre 2/3 mesuré à
10⁻⁵ (+0,25 %) ; l'exposant qui rendrait l'échelle exactement Koide avec (3, 7, 11) est 6,25, à
0,5 % sous 2π et hors de la fenêtre des données : **la loi de puissance et Koide ne sont pas le même
énoncé** ; Koide (exact à 10⁻⁵) est la structure la plus forte et l'échelle en est l'approximation
à 1 %, donc ce qui fixe « 2π » doit en fait produire Koide, dont la forme propre (√m_k = √m₀[1 +
√2·cos(θ + 2πk/3)], θ = 2/9) porte un 2π/3 et une structure à trois. **Ce que la base offre** :
rien qui le dérive. Ses deux exponentielles natives de π, l'adaptation D/r = 2cosh π = e^π (0,2 % ;
0,06 % sur le logarithme) et les énergies logarithmiques du vortex, rendent naturelle la forme
« exp(2π × log) » : l'échelle dit que le log du rapport des tailles vaut 2π fois le log du rapport
des comptes (une pente log-log d'un tour), mais aucune règle ne relie encore le compte à un tour.
**Verdict** : 2π est épinglé à 0,15 %, unique parmi les constantes simples, mais la structure exacte
est celle de Koide ; non dérivé ; la cible suivante est une règle qui fasse un tour par e-fold du
compte de brins et retombe sur Koide.

**R56 — L'exposant 2π lu comme un cercle ou une sphère : une forme sphérique imparfaite
(déformation, respiration) ?** (suite de R55)
→ `sphere_breathing.py`, 5/5. Lu comme « exposant = périmètre/rayon » : 2π est un cercle fermé, le
ring fermé de R53 ; un 3/4 de tour ouvert donnerait 3π/2 = 4,71 et mettrait le muon à 54 m_e
(mesuré 207) : le 2π de l'échelle est la signature du ring fermé. **Déformation** : toute
déformation plane à rayon moyen fixe augmente périmètre/rayon au-dessus de 2π (ellipse d'ellipticité
d : +3d²/4) ; le +0,15 % du muon serait une ellipticité de 4,5 %, mais le −0,12 % du tau ne peut pas
être une déformation : la lecture échoue sur le signe. **Respiration** : une respiration purement
radiale garde périmètre/rayon = 2π à chaque instant, elle ne déplace rien. **Sphère** : un anneau
classique de rayon ƛ porte un quadrupôle eR²/2 = 7,5·10⁴ e·fm², un spin ½ n'en a pas ; un anneau
culbuté sur toutes les orientations n'a plus de quadrupôle mais plus de moment non plus (il faut
μ_B) : la sphère n'est pas atteignable classiquement, le quadrupôle s'annule par l'algèbre du spin,
pas par la forme. **Où vit le cercle** : dans la forme exacte de Koide,
√m_k = A[1 + √2·cos(θ + 2πk/3)], les trois leptons sont trois points sur un cercle à 120° (en √m),
tourné d'un angle θ = 2/9 rad (Brannen) retrouvé ici à 0,002 % : un cercle imparfait par une petite
rotation fixe, exact à 10⁻⁵, là où la loi de puissance n'est qu'une approximation à 1 % (R55).
**Verdict** : l'idée du cercle est juste mais pas dans l'exposant ; elle est dans le cercle de Koide
et sa rotation de 2/9, que la base doit maintenant produire.

**R57 — Le dynamisme de l'espace** (énoncé examiné, lu comme : les DQD du vide ne sont pas
statiques)
→ `space_dynamics.py`, 5/5. Trois lectures chiffrées. **Vide en circulation** : un DQD de spin 1 (R3)
porte deux quanta de circulation sur son trajet fermé 2ℓ₁(3) = 1618 fm, E = 2πℏc/trajet = 0,77 MeV
= 1,5 m_e ; brisé en deux filles de spin ½ (R4), il donne à chacune son quantum : la circulation de
l'électron est héritée, pas créée, un mécanisme pour « un quantum par circuit » (R40). **Son prix** :
un tel DQD par cellule ℓ₁ × D₀² (D₀ = 235 fm, R54) fait une densité d'énergie de 1,7·10⁻⁸ MeV/fm³
= 2,8·10²⁴ J/m³, 5·10³³ fois l'énergie du vide observée (5,4·10⁻¹⁰ J/m³) : un milieu en circulation
ne doit pas graviter comme une énergie ordinaire, ou bien ses DQD sont statiques et le dynamisme
n'est que leur capacité à être excités. **Milieu en expansion** : si l'écart D₀ suivait l'expansion
cosmique (H₀ = 7·10⁻¹¹ par an) à taille de particule fixe, la moitié statique de l'électron (trois
jonctions à D₀, R54) et donc g dériveraient à 10⁻¹⁰ par an, contre une stabilité de 3·10⁻¹⁴ : exclu
de 4 ordres ; si tout co-expand, les rapports de la base sont invariants d'échelle (R17 A) et rien
ne change localement, mais toutes les masses dérivent à H₀ par rapport à G, contre Ġ/G < 10⁻¹³ :
exclu de 3 ordres. **Milieu superfluide** : une tension de ligne de vortex σ = ρΓ²ln(R/a)/(4πc²)
avec la densité ci-dessus et un cœur de ƛ_p vaut 3·10⁻⁹ MeV/fm, 3·10¹¹ fois trop peu : la
circulation propre du milieu est bien trop diluée pour confiner. **Verdict** : ce qui survit est le
mécanisme d'héritage du quantum (si l'énergie du milieu ne gravite pas) ; l'expansion du milieu
et le confinement par le milieu sont exclus. À préciser par l'auteur : quel dynamisme ?

**R58 — Ce qui produit la rotation de Koide 2/9.**
→ `koide_angle.py`, 5/5. **Géométrie de Koide** : avec v = (√m_e, √m_μ, √m_τ), Q = |v|²/(Σv)² = 2/3
signifie que v fait exactement 45° avec la diagonale (1,1,1) : la moitié de Σm est commune aux
trois leptons (la projection sur la diagonale), l'autre moitié est dans leurs différences ;
l'azimut de v autour de la diagonale est la rotation θ. **Les données** : angle polaire 45,000°
(Q = 2/3 à 10⁻⁵) et |θ| = 2/9 rad à 10⁻⁵ près, exact à la précision de la masse du tau : tout
mécanisme doit donner 2/9 exactement, pas 0,22 ± 1 %. **La loi de puissance** (n/3)^{2π} à 3, 7, 11
donne 45,07° et un azimut de 0,2200 rad, à 1 % de 2/9 : la structure des comptes place déjà l'azimut,
l'exactitude de Koide est le raffinement qui manque (R55). **Ce qui vaut 2/9 dans la base** : les
produits de charges de brins |q_u·q_d| = (2/3)(1/3) et 2·(1/3)² sont exacts ; aucun autre nombre de
la base (facteurs de Berry 0,186 à 0,507, rapport d'aspect 6/π³, fractions circulantes 3/4 et 0,313,
4/π², 1/2π) n'est à moins de 10 %. **Le 45°** : le partage moitié commune, moitié dans les différences
est l'analogue à trois leptons du partage moitié circulante, moitié immobile de g = 2 ; une analogie,
pas une dérivation. **Verdict** : 2/9 est exact et égal au produit des charges u et d, mais aucune
règle de la base ne transforme un produit de charges en azimut du cercle des générations ; le
mécanisme cherché doit produire à la fois le 45° et le 2/9.

**R59 — Ce qui produit le 45° et le 2/9.**
→ `koide_mechanism.py`, 5/5. **Le 45° traduit en inclinaison physique** : si un vecteur L incliné
de β par rapport à l'axe ternaire donne √m_k = L[cos β + sin β·cos(θ + 2πk/3)] (sa part axiale plus
sa projection sur le bras k), le vecteur des racines de masse fait avec la diagonale un angle de
tangente tan β/√2 ; le 45° de Koide est donc tan β = √2, **β = 54,74°, l'angle entre la diagonale
d'un cube et son arête** (cos β = 1/√3). La section de la base est un carré (w = d, R17) :
l'inclinaison « diagonale du cube » est native de sa géométrie. **Les azimuts** des trois leptons sur
le cercle de Koide : le tau à 12,73° = 2/9 rad du bras de référence, le muon à +120°, l'électron à
+240° : le lepton le plus lourd est décalé de 2/9 rad d'un bras. **2/9 rad n'est pas un angle
géométrique** : aucun arctan, arcsin ou multiple rationnel de π de petits entiers n'y tombe
(arctan(2/9) à −1,6 %, arcsin(2/9) +0,8 %, π/14 +1 %) alors que les données le fixent à 10⁻⁵ ; un
nombre rationnel de radians est une phase, dynamique, pas une forme. **Ce que la base offre pour la
phase** : |q_u·q_d| = (2/3)(1/3) = 2/9 exactement ; l'échelle (3, 7, 11, 2π) donne 0,2200 rad (1 %) ;
rien d'autre. Une phase égale à un produit de charges se lirait comme l'angle accumulé par un tour
d'une charge 1/3 entraînée par une charge 2/3 : une phrase, pas une règle. **Verdict** : le 45° a un
logement dans la base (un vecteur le long de la diagonale du cube du milieu à section carrée) ; le
2/9 est une phase dynamique que la base ne produit pas encore, numériquement le produit u × d.
Il manque deux règles, pas une : ce qui est incliné à la diagonale, et ce qui accumule 2/9 rad.

**R60 — Stratégie examinée : Koide comme loi principale, la puissance n^{2π} comme son
approximation ; 2/9 comme phase de Coulomb ; n_k = 3 + 4k ; cible : deux DQD neutres ajoutés
donnent U_génération = R(2π/3) sans ajustement géométrique.**
→ `generation_holonomy.py`, 6/6. **La règle de compte** : n_k = 3 + 4k donne n mod 3 = k ; ajouter
4 brins décale la position cyclique du triplet d'une unité (4 ≡ 1 mod 3), un tiers de tour par
génération ; le quatrième pas (n = 15, 12,6 GeV, exclu par le LEP) revient à la classe de
l'électron : exactement trois générations. **L'holonomie de la phase A** (step3b, vérifiée
numériquement) : H = R(2π[(1 − a)Lk + a·Wr]) avec Lk ∈ Z/3 ; un tiers de tour porté par le
**writhe** (Wr = Lk = 1/3) donne exactement R(2π/3) quel que soit a, sans ajustement ; porté par
la **torsion** (Tw = 1/3, Wr = 0) il donne (1 − a) × 120° = 97,7° à a(3) = 0,186. **La cible passe
dans le canal writhe seulement.** **Koide + θ = 2/9 + m_e** : √m_k = A[1 + √2·cos(2/9 + 2πk/3)] avec
(τ, e, μ) en k = (0, 1, 2) donne m_μ = 105,6594 MeV (+10⁻⁵ contre 105,6584) et m_τ = 1776,985 MeV
(+0,6 σ contre 1776,93 ± 0,09) : les nombres de la stratégie tiennent. **Le 2/9 comme phase de
Coulomb sur un temps de Compton** : θ = U·τ_e/ℏ avec τ_e = ℏ/(m_ec²) et U = q₁q₂·e²/(4πε₀r_e) =
q₁q₂·m_ec² (définition de r_e) : le produit u × d donne 2/9 ; **les deux DQD neutres ajoutés,
deux paires de branches (1/3)(1/3), donnent aussi 2/9**, avec des objets réellement présents dans
le lepton. Exact par construction ; le contenu est l'affirmation. Ouvert : le θ de Koide est un
décalage global unique, alors qu'une phase par pas s'accumulerait en (2/9)·k. Le 45° reste
l'inclinaison « diagonale du cube » de R59, l'égalité singulet/doublet à dériver. **Verdict** :
R(2π/3) par paire de DQD est exact dans le canal writhe avec la règle mod 3 ; Koide + 2/9 + m_e
reproduit μ et τ ; le 2/9 est une identité de phase de Coulomb à r_e. Il manque : pourquoi le
tiers de tour est du writhe et non de la torsion, pourquoi les DQD viennent par paires, le statut
global ou par pas du 2/9, et le 45°.

**R61 — Pourquoi le tiers de tour est du writhe.**
→ `writhe_or_twist.py`, 5/5. **Ce que les données exigent** : la forme de Koide place les trois
générations à exactement 120° sur le cercle (un ajustement à deux paramètres de trois masses,
résidu 10⁻⁵). Dans l'holonomie de la phase A, H = R(2π[Lk − a·Tw]), une fraction x du tiers de tour
portée par la torsion réduit l'espacement de 22,3·x degrés (a = 0,186) : le canal torsion (x = 1)
donne 97,7°, incompatible avec les 120° de Koide ; le canal writhe donne 120° exactement. **L'énergie
ne tranche pas** : sur une ligne adaptée l'énergie vaut u_trajet × trajet (R39 A), la même pour
toute répartition du tiers de tour entre torsion et writhe à trajet fixe. **Ce qui force Tw = 0 dans
la base** : l'arrangement des brins est celui du milieu, l'écart bifilaire D/r = 2cosh π est une
géométrie adaptée rigide (R10, R17) et les DQD du vide définissent le repère (R9), donc le repère
matériel ne tourne pas autour du trajet ; et les DQD neutres ajoutés sont hors du circuit chargé
(R29), qui doit s'enrouler autour d'eux : le lien va dans l'enroulement du trajet, le writhe. Une
règle de la base, pas une dérivation. **La forme que cela implique** (famille de courbes de la phase A,
Wr = 1/3 par recherche de racine) : une boucle à trois lobes avec r₀* = 0,18 du rayon moyen, un
trajet 14 % plus long que le cercle plan, une aire vectorielle de 102 % de celle du cercle, une
efficacité de moment 2A_z/s = 0,89 de la valeur plane ; g = 2 inchangé (μ et S varient ensemble).
**Verdict** : le writhe est exigé par les 120° de Koide et permis par l'énergie ; la base en donne
la raison par un verrouillage du repère sur le milieu (postulat cohérent avec R9/R10/R17), pas par
une préférence calculée.

**R62 — Suite de R59 (la stratégie de R60 étant mise de côté) : ce qui est incliné à la diagonale
du cube, ce qui accumule 2/9 rad.**
→ `cube_direction.py`, 5/5. **La lecture cubique** : la forme de Koide dit que les trois racines de
masse sont les trois composantes, sur trois axes orthogonaux, d'une seule direction unitaire u à
45° de la diagonale (1,1,1), d'azimut θ autour d'elle. Dans un milieu cubique (section carrée
w = d de R17, bouchon cubique de R51) les trois axes sont les arêtes de la cellule : les générations
seraient les composantes au carré d'une direction du milieu. La direction des données :
u = (0,0165, 0,237, 0,971), à 13,7° de l'axe τ, 76,3° de l'axe μ, 89,06° de l'axe e, et à 45,000° de
la diagonale. **Le 45°** est l'égalité des deux canaux Z₃ d'un système à trois brins (phase A : le
singulet A le long de (1,1,1), le doublet E₁ dans le plan) : |u_singulet| = |u_doublet|, la somme
des masses de la famille se partage à égalité entre le canal commun et le canal des différences.
**Aucune direction cristallographique** (h, k, l) avec |h|,|k|,|l| ≤ 8 n'est à 45° de la diagonale
(2(h+k+l)² = 3(h²+k²+l²) n'a pas de petite solution) : la direction n'est pas un vecteur du réseau ;
le 45° doit venir d'une règle sur les canaux, pas de la géométrie de la cellule. **La règle que la
base pourrait fournir** : un quantum de circulation dans chaque canal, le singulet et le doublet
portant chacun une unité (comme le DQD du vide en porte deux, R57 A, et en donne une à chaque
fille, R4) : des poids égaux donnent 45° exactement pour tout azimut ; l'azimut est alors la phase
du doublet, dynamique, et 2/9 reste à produire. **Verdict** : dans la lecture cubique le 45° revient à
un quantum dans le singulet et un dans le doublet (conditionnel), et les deux règles manquantes
se réduisent à une : ce qui fixe la phase du doublet à 2/9.

**R63 — Ce qui fixe la phase du doublet à 2/9.**
→ `doublet_phase.py`, 5/5. **L'invariant** : θ = 2/9 modulo le secteur Z₃ de 2π/3, soit 12,73°, ou
1/(3π) du secteur ; le signe et le bras de référence sont des conventions. **Route de Berry**
(phase A) : par pas de génération dans le canal writhe, la phase de Berry du doublet vaut a × 2π/3,
soit 0,390 rad à a(3) = 0,186 et 0,689 à a(4) ; 2/9 demanderait a = 1/(3π) = 0,106, qu'aucun compte
de brins ne donne (a(2) = 0, a(3) = 0,186) : exclue. **Route dynamique**, θ = E·t/ℏ sur les énergies
et les temps de la base : deux identités exactes, (i) **l'énergie d'une jonction, m_ec²/6 (R54 :
trois jonctions portent la moitié statique), pendant un radian d'orbite au rayon du 3/4 de tour,
t = (4ƛ/3)/c : (1/6)(4/3) = 2/9**, l'anatomie propre de l'électron ; (ii) l'énergie de Coulomb de deux
charges q₁q₂ à r_e pendant un temps de Compton, q₁q₂ = 2/9 pour u × d ou pour deux paires de branches
de DQD (R60, mis de côté mais listé). Toutes deux sont des rationnels exacts par construction ;
aucune ne vient avec une règle qui apparie cette énergie et ce temps ; le produit le plus proche
ensuite, la moitié statique pendant la traversée du ruban w/c, manque de 9 %. **Route des
longueurs** (un angle comme arc/rayon) : le rapport le plus proche est le rayon du 3/4 de tour sur
la circonférence, 2/(3π) = 0,212 (−4,5 %) ; rien à moins de 4 % : exclue. **Verdict** : la base peut
écrire 2/9 exactement comme l'énergie d'une jonction pendant un radian de l'orbite du fluide
ou comme un produit de charges ; elle n'a pas de règle qui fasse de l'une ou l'autre la phase du
doublet. La prochaine règle à trouver : pourquoi la phase du doublet est la phase dynamique d'une
jonction sur un radian.

**R64 — La durée de vie comme respiration du Z de la particule : adaptée en principe, celle-ci se
disperserait dès qu'elle respire.**
→ `breathing_lifetime.py`, 7/7. **Lecture testée** : un circuit fermé adapté à Z₀ ne perd rien ;
si son impédance respire, une fraction (ΔZ/2Z₀)² de l'énergie fuit à chaque tour, et τ = T/fuite
avec T = trajet/c. **Ce que les données demandent** (trajets du redessin) : fuite par tour de
2,5 (Δ), 3,5·10⁻⁷ (π⁰), 10⁻¹⁵ (π±), 8·10⁻¹² (τ), 1,8·10⁻¹⁷ (μ), 2·10⁻²⁶ (n) — 26 ordres de grandeur
pour une seule « respiration », soit ΔZ/Z₀ de 10⁻³ (π⁰) à 3·10⁻¹³ (n). **Le Δ se défait en moins
d'un tour** (0,4 tour) : ce n'est pas une fuite lente mais un anneau qui ne tient pas deux quanta
(R49). **Respiration semblable à elle-même** (tout suit ℓ₁(n)) : même fuite par tour pour μ et τ,
donc τ ∝ 1/m, ce qui met τ → eνν à 1,3·10⁻⁷ s contre 1,6·10⁻¹² mesuré : **faux de 5 ordres,
exclue.** Ce que μ et τ imposent : Γ ∝ m⁵ (à 0,3 %), donc avec T ∝ 1/m une fuite par tour ∝ m⁴ et
une désadaptation ΔZ/Z₀ ∝ m² (281 contre 283). **Cela exige une échelle fixe** : fuite = (m/M)⁴
avec M = 1,6 TeV, soit L = ℏc/M = 1,2·10⁻⁴ fm ; la plus petite longueur de la base (w₉ = 0,157 fm)
est 1300 fois plus grande, l'échelle ℓ₁(n) demanderait n ≈ 37 (objet sans rôle) ; m_e/α³ = 1,3 TeV
tombe à 19 % avec un préfacteur inconnu : coïncidence, pas un mécanisme. **Le neutron tranche
entre taille et énergie** : la même loi avec la taille de sa boucle (6 fm) donne 10⁻⁴ s (faux de
10⁷) ; avec l'énergie libérée Q = 1,29 MeV, 8000 s contre 878 (facteur 9, que le modèle standard
loge dans g_A et l'espace des phases) : c'est l'énergie libérée qui compte, pas la géométrie.
Les pions ne suivent pas (π± : facteur 21, l'anneau n'est pas un circuit de lepton, R42 ; π⁰ :
10¹⁰, fuite électromagnétique, autre mécanisme). **Verdict** : EXCLU tel qu'énoncé (une
respiration à l'échelle de la particule donne τ ∝ 1/m) ; CONDITIONNEL si la désadaptation croît
comme m² par rapport à une échelle fixe de ~1 TeV, que la base n'a pas : c'est la constante de
Fermi sous un autre nom. La règle à trouver : quel défaut fixe, mille fois plus petit que le ruban
du quark, désadapte un circuit en (L/ℓ₁)².

**R65 — Le défaut fixe de R64 serait le cas le plus probable, sauf résonance à Z ≠ Z₀.**
→ `resonance_mismatch.py`, 6/6. **L'alternative** : la particule instable serait une résonance
dont l'impédance propre diffère de Z₀, et non un circuit adapté avec un petit défaut. Quatre
lectures d'un Z ≠ Z₀, chacune confrontée aux 5,6·10¹⁶ tours du muon et aux > 2,6·10⁵⁶ tours de
l'électron (borne 6,6·10²⁸ ans). **(1) Résonance confinée par sa désadaptation** (fuite par tour
4ZZ₀/(Z+Z₀)²) : il faudrait Z/Z₀ = 4·10⁻¹⁸ ou 2·10¹⁷ ; à Z/Z₀ = 0,5 la fuite est de 89 % par tour,
à 0,01 encore 4 % (26 tours) : aucune impédance ne fait cela, exclue. **(2) Petite désadaptation**
(fuite (ΔZ/2Z₀)²) : ΔZ/Z₀ = 8,5·10⁻⁹ pour le muon, < 1,2·10⁻²⁸ pour l'électron ; à 10⁻⁸ près c'est
Z₀, c'est le défaut fixe de R64 et non une autre impédance. **(3) La calibration de v2.9**,
Z_e = 0,73 Z₀, lue comme impédance de l'anneau : 2,4 % de fuite par tour, 41 tours, 3·10⁻¹⁹ s
contre > 2·10³⁶ s mesuré : ce nombre ne peut pas être l'impédance du circuit ; l'adaptation
exacte de R10 est requise et l'électron est adapté à mieux que 10⁻²⁸. **(4) Résonance ouverte**
(onde stationnaire, R47) : elle rayonne en 3ℏ/(αmc²) = 2,6·10⁻²¹ s, le muon vit 10¹⁵ fois plus :
exclue pour μ, τ, n, π ; le Δ se défait 39 fois plus vite que ce temps de Larmor, c'est une
rupture, pas un rayonnement. **(5) Dispersion** (Z ≠ Z₀ ⇒ v ≠ c, le paquet glisse d'un ruban en
N tours) : 1 − v/c = 10⁻¹⁸, encore Z₀. **Verdict** : EXCLU ; toute résonance à Z ≠ Z₀ meurt en
moins de cent tours, et dès que l'écart est assez petit pour vivre, il est le défaut fixe de R64.
Le cas probable reste donc le seul : un circuit adapté à Z₀, une fuite ∝ m⁴ par un défaut fixe à
l'échelle du TeV. Gain de consistance : l'électron doit être adapté exactement, ce qui ferme
définitivement la lecture « Z_e = 0,73 Z₀ » de v2.9.

**R66 — Une respiration portée par le courant qui circule et qui ferait osciller l'impédance
intrinsèque.**
→ `current_breathing.py`, 6/6. **Lecture testée** : Z n'est pas une constante du milieu mais suit
le courant du circuit, Z(I) ; sur l'échelle, I = qc/(3ℓ₁(n)) est proportionnel à la masse (116 A
pour l'électron, 2,4·10⁴ A pour le muon, 4,1·10⁵ A pour le tau, 1,2·10⁵ A pour le circuit de
quark). **L'exposant est forcé** : μ et τ (canal e) donnent ΔZ/Z₀ ∝ I^p avec p = 1,985 ; une réponse
linéaire (p = 1) mettrait τ → e à 4,6·10⁻¹⁰ s, faux de 284. Donc **Z(I) = Z₀[1 + (I/I_c)²]**, la
première correction paire, celle qu'impose un milieu sans sens de circulation privilégié (R3) ;
la fuite par tour (I/I_c)⁴/4 et l'horloge ∝ m donnent le taux ∝ m⁵ : la forme de la loi de
Sargent est dérivée de la parité du milieu. **L'échelle ne l'est pas** : I_c = 2,6·10⁸ A (M = 1,15
TeV, l'échelle de R64 à un facteur √2 de convention), 635 fois le plus grand courant de la base.
**L'électron sous la même règle** : fuite 10⁻²⁶ par tour, τ_e = 9 jours contre > 10²⁸ ans : la
désadaptation seule ne fait pas décroître ; il faut un barreau plus bas où tomber, et n = 3 n'a
pas de paire de DQD à lâcher (règle d'état fondamental, requise ; elle rend l'électron immunisé
quelle que soit son adaptation, ce qui corrige la lecture (3) de R65 : Z_e = 0,73 Z₀ n'est pas tué
par la durée de vie mais par R10). **Le neutron** : le courant du parent (boucle à 0,95 fm,
4,7·10⁴ A) donne 7·10⁻⁸ s, faux de 10¹⁰ ; l'énergie libérée Q à la puissance 5 donne 8000 s
(facteur 9, R64) : le courant qui compte est celui de ce qui part, pas celui du parent.
**τ → μ contre τ → e** (une paire de DQD lâchée, 11 → 7, contre deux, 11 → 3) : mesuré 0,976 ;
lâcher paire par paire ferait e ≪ μ, exclu ; l'énergie libérée à la puissance 5 donne 0,737
(−24 %) ; le courant du parent seul avec le partage à trois corps donne 0,9726 (−0,3 %). Donc un
seul effondrement vers n'importe quel barreau inférieur, au taux du parent, et le partage de
l'énergie entre les trois corps est ce que la base n'a pas. **Verdict** : CONDITIONNEL ; la lecture
donne la forme (Z pair en I ⇒ m⁵) et deux règles nécessaires (état fondamental ; c'est le mode
qui part qui est désadapté), mais ni le courant critique I_c ≈ 3·10⁸ A ni le partage à trois
corps. La règle à trouver : ce qui, dans le milieu, sature à I_c.

**R67 — Des effets relativistes : une réalité ralentie ?**
→ `slowed_reality.py`, 5/5. Le manuscrit est de type éther de Lorentz : l'horloge interne d'une
particule est l'onde à c₀ qui ferme sa boucle, et elle bat à ω' = ω₀/γ en mouvement. Trois
lectures d'un ralentissement. **(1) Un γ global** (toute notre réalité ralentie, y compris le
Z(r) = Z₀ exp(2GM/rc₀²) du manuscrit : Terre 10⁻⁹, Soleil 2·10⁻⁸, Galaxie 2·10⁻⁶) : une durée de vie
se mesure avec nos horloges, ralenties du même facteur, qui s'annule ; les 26 ordres entre le Δ et
le neutron sont un rapport, invariant. **(2) Le γ de translation**, celui de la base : le muon de
l'anneau de stockage du CERN (γ = 29,33) vit 64,38 μs, la loi donne 64,44 (+0,09 %) ; l'effet
relativiste que la base contient est le standard, et au repos γ = 1, 2,197 μs est la durée propre :
la dilatation n'y ajoute rien. **(3) Un γ interne** (le fluide tourne à v < c₀ et se défait en un
tour propre) : γ_int = nombre de tours, 5,6·10¹⁶ (μ), 7·10¹¹ (τ), 4·10²⁵ (n), soit v = c₀ à 10⁻³⁴,
10⁻²⁴, 10⁻⁵² près ; γ_int doit suivre m⁻³·⁹⁹ de μ à τ, c'est-à-dire γ = (M/m)⁴ avec M = 1,62 TeV,
exactement l'échelle de R64 : la fuite réécrite en vitesse, et rien dans la base ne fixe une
vitesse à 10⁻³⁴ de c₀. **(4)** Le fluide à c₀ n'a pas de temps propre (R47) ; ce qui déclenche la
chute bat au repos, la moitié statique (R54), dont le tic ℓ₁(n)/c est la même horloge que le
tour : aucune puissance de m supplémentaire. **Verdict** : EXCLU comme source de la durée de
vie ; la relativité de la base est le standard (vérifié sur le muon en vol), un ralentissement
global est invisible, et un ralentissement interne est le mur du TeV de R64 sous un troisième
nom (défaut fixe R64, courant critique R66, vitesse à 10⁻³⁴ de c₀ ici).

**R68 — Le champ Z fournit-il l'échelle manquante ?**
→ `z_field.py`, 5/5. Deux sens, le boson Z⁰ (91 GeV, quantum du champ faible neutre) et le champ
d'impédance Z de la base. **Le tour est la période de Compton** : 3ℓ₁(n) = 2πƛ_e·m_e/m(n), donc
T = 2πℏ/(mc²) exactement sur l'échelle (0,8 % d'écart avec la vraie masse du muon, l'écart de
l'échelle à Koide, R59). **L'échelle manquante est la constante de Fermi** : avec Γ_μ =
G_F²m⁵/(192π³), la fuite par tour vaut ΓT = G_F²m⁴/(96π²) = (m/M)⁴ avec M = (96π²)^{1/4}/√G_F =
1,625 TeV ; R64 avait ajusté 1,62 (−0,3 %). Donc oui : l'objet qui manque à R64–R67 est le champ
faible, sans autre nombre que G_F. **Ce que ce champ demande en plus de α** : G_F = πα/(√2 M_W²
sin²θ_W) (−0,3 % avec α(M_Z), −7 % avec α), M_W/M_Z = cos θ_W : une masse (80–91 GeV) et un angle
(sin²θ_W = 0,231), deux nombres que la base n'a pas. **Aucun barreau de l'échelle** au W ou au Z :
n = 20 donne 76,8 GeV (W −4,5 %), n = 21 donne 104 GeV (Z +14 %), n exact 20,15 (W) et 20,56 (Z),
entre les barreaux appareillés 19 et 23 : le W et le Z ne sont pas des leptons lourds. **Le seul
objet neutre de spin 1 de la base est le DQD** (R3, R9) : son énergie bifilaire vaut 8 keV à l'écart
du vide (241 fm) et 2,47 MeV à ℓ₁(9) ; 91 GeV demanderait un écart de 2·10⁻⁵ fm, 37 000 fois sous
le quark ; la plus grande énergie de la base, ℏc/w₉ = 1,26 GeV, est 70 fois sous M_Z. **Verdict** :
DÉRIVÉ que l'échelle manquante est celle du champ faible (M = (96π²)^{1/4}/√G_F à 0,3 %) ; EXCLU
que la base la contienne (aucun barreau, aucune excitation neutre de spin 1 à 10² GeV). Le « champ
Z » de la base (l'impédance) et le Z faible ne coïncident que si l'impédance sature à I_c (R66) ;
ce qu'il faudrait dessiner : une excitation neutre de spin 1 du milieu à ~90 GeV, et un angle.

**R69 — Une relation entre n (et les propriétés liées) et la stabilité temporelle ; une fréquence
relativiste à attribuer, la vitesse de vibration modulant la durée de vie perçue.**
→ `stability_law.py`, 7/7. **La loi**, assemblée de R64–R68 sans ajustement : τ(n) = T(n)·(M/m(n))⁴/C(n),
avec T(n) = 2πℏ/(m c²) le tour (période de Compton, R68), M = (96π²)^{1/4}/√G_F = 1,625 TeV le mur,
et C(n) le nombre de barreaux inférieurs de même classe de charge (canaux), la couleur comptant 3
(position du brin impair, R42). **Électron** (n = 3) : C = 0, stable ; avec un canal il vivrait
10 jours. **Muon** (n = 7, C = 1) : 2,187 μs contre 2,197 (−0,4 % avec la masse vraie ; 2,275 avec
la masse de l'échelle, l'écart de 0,8 % à Koide monté à la puissance 5). **Tau** (n = 11) :
C = 1 (e) + 0,973 (μ, partage à trois corps) + 3 (barreau des quarks × 3 couleurs) = 4,97 donne
3,27·10⁻¹³ s (+13 %) ; avec la correction forte 1,2 sur les quarks (modèle standard, non
dérivée ici) C = 5,57 et 2,92·10⁻¹³ (+0,5 %) ; rapports de branchement e 20 % (mesuré 17,8), μ 19,6
(17,4), quarks 60 (64,8 ; 64,6 avec 1,2). **En n seul** : τ ∝ (3/n)^{10π}/C(n), exposant 31,4 ;
(7/11)^{10π} = 6,8·10⁻⁷ contre 7,4·10⁻⁷ mesuré (canal e contre canal e, −8 %). **Neutron** : la
même loi avec Q = 1,29 MeV donne 7960 s contre 878 (facteur 9 : g_A et le partage, hors de la
base). **La fréquence relativiste** : la loi en contient une seule, la fréquence de Compton
mc²/h, celle du tour ; un γ de vibration qui porterait la lenteur devrait valoir N = (M/m)⁴
tours, 5,6·10¹⁶ (μ) et 7·10¹¹ (τ), soit v = c à 10⁻³⁴ et 10⁻²⁴ près, et suivre n^{16π} = n⁵⁰ : une
vitesse réglée à 34 décimales, exclue ; la lenteur n'est pas une dilatation, c'est le compte
(m/M)⁴ par tour. Barreau n = 15 (12,6 GeV, exclu par le LEP) : il vivrait 10⁻¹⁷ s. **Verdict** :
DÉRIVÉ que la stabilité est une fonction de n par la masse et par le compte des barreaux
inférieurs (électron stable, muon à 0,4 %, tau à 13 % par simple compte, 0,5 % avec la
correction forte, branchements à 10 %) ; CONDITIONNEL au mur M, emprunté à G_F (R68) ; EXCLU que
la lenteur soit une dilatation relativiste. Restent au modèle standard : la correction forte
1,2, le g_A du neutron, et M lui-même.

**R70 — Le DQD comme brique naturelle fondamentale : rencontre, orientation et assemblage des
brins solitaires chargés** (énoncé de principe examiné)
→ `brick_assembly.py`, 5/5. Trois des quatre termes ne font que redire l'acquis : la brique à
branches de e/3 prise par trois est la seule (b, N) qui donne le spectre exact (N = 2 n'a pas de
charge 1, N = 4 a 4/3) ; la rencontre n'est pas due à Coulomb (0,2 keV entre brins solitaires, 431 fois
sous la jonction de 85 keV : c'est la fermeture qui assemble, et les trois brins naissent voisins,
R4) ; l'orientation est géométrique (le coût électrique de 120° contre 180° libre est 0,1 % du
circuit) ; l'assemblage : seul l'anneau fermé de trois est stationnaire et donne μ_B (R47, R53).
**Le seul point neuf** : un DQD est de spin 1 (R3) ; ajouté à un anneau de spin ½, il ne peut pas
garder ce spin seul (1 ne se réduit pas à 0), deux le peuvent (1 ⊗ 1 ∋ 0), trois aussi. **Donc
n = 5 est interdit** (12,7 MeV, absent), 7 (μ), 9 (quark, classe 0) et 11 (τ) sont permis ; 13 et
15 ne sont pas interdits par le spin, il faut encore la règle de classe mod 3 (R61). **Verdict** :
DÉRIVÉ pour la brique et l'assemblage par fermeture ; CONDITIONNEL pour les paires (le spin
explique l'absence de n = 5, pas celle de 13 et 15).

**Passe automatique de cohérence (R71–R75)** — ce qui manque de concret au secteur matière pour
être cohérent : cinq points, cinq scripts.

**R71 — Point 1, une brique, une seule taille.** → `brick_scale.py`, 4/4. Le DQD du vide (écart
241 fm, ruban 156 fm) et les brins du quark (0,16 fm) sont-ils la même brique ? **Oui, parce que
la brique n'a pas de taille** : par la méthode des moments 2D, la capacité par longueur de deux
conducteurs carrés (w, d) est identique à (100w, 100d) à 10⁻⁹ et ne dépend que de d/w ; donc Z et
l'énergie par longueur d'une ligne bifilaire sont invariantes d'échelle, et comprimer une branche
mille fois ne coûte rien. Les tailles appartiennent aux circuits : w/ℓ₁ = 6/π³ à tout barreau,
D₀ = 241 fm depuis g = 2 (R54), tout pend à l'ancre ƛ_e. L'électron enjambe 3,2 cellules du vide,
le quark tient dans 1/300 de cellule. **Verdict** : DÉRIVÉ, le point 1 est fermé.

**R72 — Point 3, un nucléon avec un seul compte.** → `nucleon_single_count.py`, 5/5. Les trois
circuits de quark sont statiques (πℏc/ℓ₁(9) = 763 MeV, R42) et un seul anneau porte le reste,
175 MeV (18,7 % de m_p, R25 disait 18 %) ; avec S = R·E/c = ℏ/2 pour l'anneau seul, R = 0,562 fm
(R25 : 0,587 par μ_p, 4 %). **Le spin est compté une fois.** Les moments demandent alors
Q_p = +1,045 e et Q_n = −0,716 e en circulation : la règle « la circulation se partage comme la
charge, 2/3 pour chaque quark de la paire, −1/3 pour l'impair » donne Q_p = 1 (+5 %), Q_n = −2/3
(+7 %) et μ_p/μ_n = −3/2 (mesuré −1,460, 2,7 %) ; « toutes les charges circulent » donne μ_n = 0,
« impair à contre-sens à égalité » donne −1,25 : exclus. **Le neutron n'a plus qu'un nombre** : la
forme du pôle est celle de plus basse énergie dans la section w × w (capacité maximale), le
bouchon (c = 0,661, contre 0,500 sphère, 0,367 plaque, 0,318 disque), la même que R5 : m_n − m_p =
1,270 MeV (−1,8 %). **Verdict** : DÉRIVÉ pour le compte unique et le nombre unique ; le partage
2/3, 2/3, −1/3 est une règle posée (celle de SU(6)), CONDITIONNELLE.

**R73 — Point 2, une seule échelle de masse.** → `ladder_vs_koide.py`, 3/3. L'échelle (n/3)^{2π}
donne μ à −0,8 % et τ à +1,0 % ; un décalage n → n + δ ajusté sur le muon met τ à +2,0 %, un
exposant p = 6,2925 ajusté sur le muon à +2,2 % : **un nombre de plus fait pire**, l'échelle n'est
pas une loi à corriger mais une approximation (Q = 0,6683 contre 2/3). Koide + 2/9 + m_e prédit μ
à +0,001 % et τ à +0,007 %. **Décision de cohérence** : les masses des leptons sont Koide ; n est une
étiquette ; 2π est l'approximation à 1 % ; le barreau des quarks garde l'échelle (3^{−2π}), dont le
1 % est sous les incertitudes du réseau (σ : 2 %, n − p fort : 12 %). Reste ouvert le mécanisme
de 2/9 (R63). **Verdict** : DÉRIVÉ que l'échelle ne se corrige pas ; le point 2 devient une
décision, plus une incohérence.

**R74 — Point 4, le −1 sous un tour complet.** → `exchange_sign.py`, 4/4. Ce que la base a : le
Z₂ de la phase A (step2, re-exécuté, passe) pour une **paire** de branches avec un nombre impair de
demi-torsions (mode différentiel antipériodique) ; le spin ½ du redessin, S = ƛ·(m_e/2)/c = ℏ/2
exactement, mais mécanique, muet sur le signe ; l'holonomie Z₃ du triple, 0, 2π/3, 4π/3 pour n = 3,
7, 11, jamais π : une étiquette de génération, pas le signe d'échange ; l'attache au milieu (trois
jonctions, R54), qui rend le tour de ceinture applicable (tourner de 2π tord les attaches, 4π se
défait, l'échange est une rotation de 2π). Ce qui manque : un mode antipériodique sur un anneau
de **trois branches simples**, que la phase A ne fournit que pour une paire. **Verdict** : OUVERT,
réduit à une question : qu'est-ce qui rend antipériodique un anneau de trois branches simples ?

**R75 — Point 5, ne pas rayonner et pourtant émettre.** → `photon_emission.py`, 6/6. Le courant
interne de l'anneau est stationnaire : puissance rayonnée nulle (R53). L'anneau en orbite, lu
classiquement, tombe sur le proton en a₀³/(4r_e²c) = 1,6·10⁻¹¹ s : il faut une règle d'orbite.
**La base l'a** : l'horloge interne est la période de Compton (R68) et bat à ω₀/γ en mouvement
(manuscrit, éther de Lorentz) ; vue du laboratoire c'est l'onde de phase de de Broglie, λ = h/(γmv),
et la fermeture de la phase sur l'orbite (2πa₀/λ = 1,000027) donne mvr = nℏ, Bohr, E₁ = −13,606 eV.
L'émission 2p → 1s : le photon (121,6 nm) voit l'anneau (7,7·10⁻⁴ nm) comme un dipôle ponctuel
(6·10⁻⁶) ; ce qui rayonne est le dipôle orbital pendant le saut, pas le courant interne ; avec
l'élément de matrice standard le taux vaut 6,26·10⁸ /s (mesuré 6,27). **Verdict** : DÉRIVÉ que
l'anneau stable et l'émission ne se contredisent pas (deux courants différents, une seule
horloge) ; CONDITIONNEL pour l'amplitude du saut, qui reste celle de la mécanique quantique.

**Bilan de la passe** : fermés, 1 (brique sans taille), 3 (compte unique, neutron à −1,8 %),
5 (deux courants, une horloge) ; devenu une décision, 2 (masses = Koide) ; ouvert, 4 (le Z₂ sur
trois branches simples).

**Correction de R68 (après relecture).** M = (96π²)^{1/4}/√G_F n'est pas une dérivation :
avec T = 2πℏ/m et Γ_μ = G_F²m⁵/(192π³), ΓT = G_F²m⁴/(96π²) = (m/M)⁴ est une identité, et le
« 0,3 % » de R68 compare deux fois le même datum (R64 avait ajusté M sur τ_μ, qui définit G_F).
Ce que R68 montre réellement : **la loi de fuite par tour a exactement la structure
dimensionnelle du faible** ; pour dire que la base dérive le faible, il faut obtenir
indépendamment G_F ou une excitation à M_W = 80,37 GeV, M_Z = 91,19 GeV. Le verdict de R68 passe
de DÉRIVÉ à IDENTITÉ ; l'EXCLU (aucun barreau, aucune excitation neutre de spin 1 à 10² GeV) tient.
**Reformulation** de « sans nombre libre », partout où il apparaît : *sans paramètre supplémentaire
ajusté, conditionnellement aux entrées α, m_e, l'exposant 2π et le compte nucléonique 9* ; 2π et 9
sont des entrées structurelles non dérivées.

**R76 — Fermeture C₃ des générations à partir des paires de DQD (fusion de R60, R61, R70, après
relecture).** Le test n'est plus d'expliquer 3, 7, 11 mais d'établir U_pair³ = I, U_pair ≠ I,
U_pair² ≠ I, avec U_pair l'ajout de deux DQD (4 brins ≡ 1 mod 3, un tiers de tour dans le canal
writhe, R61 ; le plus petit ajout neutre qui garde le spin ½, R70).
→ `c3_closure.py`, 6/6. **(A)** U_pair comme décalage cyclique des trois positions : U ≠ I, U² ≠ I,
U³ = I, U⁴ = U ; dans le canal writhe R(2π/3)³ = I. **(B)** Un opérateur de **racine de masse** Z₃-symétrique (λ_k = √m_k),
le circulant hermitien C = aI + bU + b̄U², a **exactement trois** valeurs propres a + 2|b|cos(φ +
2πk/3) : c'est la forme de Koide–Brannen ; Koide (45°) ⇔ a = √2|b| ⇔ |singulet| = |doublet| (30,685
= 30,685) ⇔ **a² = |b|² + |b|²**, le terme propre au carré égale la somme des deux sauts au carré :
c'est la règle que la dynamique doit produire ; avec φ = 2/9 et m_e : m_μ à +0,001 %, m_τ à
+0,007 %. **(C)** Quatrième application : U⁴ = U, le quatrième état est le premier, aucune valeur
propre nouvelle. Sur l'échelle (n/3)^{2π}, n = 15 serait un lepton chargé de 12,6 GeV vivant
10⁻¹⁷ s (R69), sous la borne du LEP (100,8 GeV) : **l'échelle comme loi de masse est exclue par
l'absence de quatrième génération**, ce qui force la décision de R73 ; le circulant la prédit
absente. **(D)** Trois secteurs : N_ν = 2,9963 ± 0,0074. **Ce qui manque** (le point dur) : U³ = I sur
le spectre ne dit pas encore que six DQD à holonomie nulle ne se lient pas. Lecture candidate :
six DQD fermés sans tiers de tour sont un morceau de vide (R3), ils ne portent rien et se
détachent à coût nul ; deux DQD portent un tiers de tour qui les verrouille, et la
désintégration est le défaire ((m/M)⁴ par tour, R69). Cela demande une énergie de liaison par
holonomie, non calculée. **Verdict** : DÉRIVÉ que le pas est 4 (R70) et que le spectre d'un
opérateur C₃ a trois états (le quatrième est le premier) ; CONDITIONNEL que n = 15 relaxe vers
n = 3 (liaison par holonomie à écrire). Les deux travaux les plus rentables restent : cette
liaison, et une dynamique qui donne à la fois a² = 2|b|² (45°) et φ = 2/9.

**R77 — La liaison par holonomie : pourquoi deux DQD avec un tiers de tour tiennent, et ce que
devient n = 15.** (suite de R76)
→ `holonomy_binding.py`, 5/5. Outils : la famille de courbes de la phase A (anneau à q = 3 lobes,
amplitude r₀), le writhe par intégrale de Gauss, et Lk = Tw + Wr (Călugăreanu–White–Fuller),
invariant tant que le ruban ne se traverse pas (une traversée change Wr de ±2). **Wr(r₀)** : 1/3 à
r₀ = 0,1785 (R61), **2/3 à r₀ = 0,275** (le tau : trajet +30 % du cercle, aire vectorielle 104 % ; le
muon : +14 %, 102 %), et Wr monte jusqu'à 2,05 à r₀ → 1. **Le verrou** : Tw = 0 est fixé par le milieu
(R61), donc Lk = Wr est conservé sous toute déformation ; comme dWr/dr₀ = 3,24 ≠ 0 à r₀*, la forme
est gelée : la paire enroulée ne peut pas se dégager sans reconnexion. **La liaison des deux DQD
est un verrou topologique du ruban, pas une énergie** : c'est ce qui rend le muon métastable (le
défaire coûte la reconnexion, (m/M)⁴ par tour, R69). **Ce que le verrou ne fait pas** : Wr = 1
(trois paires, n = 15) est atteint à r₀ = 0,376 dans la même famille, donc la troisième paire
s'enroule et se verrouille comme les autres ; et une traversée mène de Wr = 1 à −1 ou 3, jamais
à 0 (parité) : le retour de n = 15 dans le secteur de n = 3 n'est pas topologique. **La lecture
« six DQD = morceau de vide » de R76 E est exclue.** Avec plus de lobes (q = 6, 9) le writhe
disponible croît encore (jusqu'à 4,9 et 7,9). **Verdict** : DÉRIVÉ que la liaison des paires est
un verrou topologique (Lk conservé, forme gelée) ; EXCLU que ce verrou ferme les générations :
n = 15 serait un état verrouillé lui aussi, et son absence doit venir de l'opérateur de racine de masse
(trois valeurs propres, R76) ou d'une règle que la base n'a pas (un writhe maximal, ou une
reconnexion propre des paires neutres). La question ouverte se déplace : ce n'est plus la tenue des
paires, mais le fait que le spectre n'ait que trois états quand le verrou en admet plus.

**R78 — Le Z₂ sur trois branches simples : la section carrée comme porteuse.** (suite de R74)
→ `square_section_z2.py`, 5/5. R74 avait réduit Pauli à : qu'est-ce qui rend antipériodique un
anneau de trois branches simples ? La phase A obtient le −1 pour une **paire** (mode différentiel
impair sous l'échange des deux conducteurs, un élément d'ordre 2, plus une demi-torsion par tour).
**Candidat** : le triple n'a que Z₃ (ordres 1, 3 : aucun élément d'ordre 2, il ne peut pas porter
l'antipériodicité) ; mais chaque brin a une section carrée (w = d, R17), de symétrie Z₄ (ordres
1, 2, 4), dont la rotation de 180° est d'ordre 2. Un mode de section impair sous cette rotation,
avec une demi-torsion de section par circuit (t = ±1/2 parmi les torsions fermées k/4), est
antipériodique, ψ(φ + 2π) = −ψ, L_z ∈ Z + ½ : l'arithmétique de la phase A transposée à un brin.
**Jonctions** : trois brins à torsions k/4 sommant à 1/2 : 30 répartitions, 12 minimales (deux
jonctions tournées de 90°, une droite). **Coût** : inclinaison des faces atan(1/π²) = 5,8°,
variation de C' au second ordre 0,5 % : compatible avec Z₀ (R71). **Deux repères** : celui du
triple (Tw = 0, canal writhe des générations, R61) et celui de la section de chaque brin sont
indépendants ; muon et tau gardent les deux. **Ce qui manque** : montrer qu'un brin simple à
section carrée porte un mode impair sous 180° (pour la paire c'était un champ réel, le mode
différentiel) : un motif de circulation quadrupolaire dans la section, non calculé ; puis
l'échange par le tour de ceinture (R74 D2). **Verdict** : CONDITIONNEL ; le candidat est cohérent
avec la base (section carrée, adaptation, jonctions) et vide tant que le mode impair n'est pas
exhibé.

**Corrections sur R76 (après relecture).** (i) C est un opérateur de **racine de masse**
(λ_k = √m_k), pas de masse. (ii) R76 ne dérive pas Koide : la symétrie C₃ donne la forme
λ_k = a + 2|b|cos(φ + 2πk/3) ; **a² = 2|b|² et φ = 2/9 sont posés**. (iii) « Ajouter deux DQD ⇒ U »
est une **définition** de U (le décalage cyclique), pas une dérivation ; U³ = I est démontré
pour cette définition. (iv) RESUME.md était incohérent (en-tête à R58, BASE à R56, masses μ, τ
encore à l'échelle 2π) : nettoyé, les masses y sont désormais la forme C₃ avec ses deux entrées
posées, et l'échelle reléguée en approximation. R74 et R75 gardent leur portée exacte (Pauli non
résolu ; l'amplitude 2p → 1s est celle de la mécanique quantique).

**R79 — L'hamiltonien qui produirait a² = 2|b|² (après relecture : chercher l'hamiltonien physique
qui donne a² = 2|b|² à partir des énergies du canal commun et du doublet différentiel que la
géométrie à trois brins contient déjà ; le 45° serait dérivé si l'égalité des normes sortait d'une
minimisation ou d'une conservation, sans √2 mis à la main).**
→ `koide_hamiltonian.py`, 6/6. **Ce script ne dérive pas le 45°** ; il établit ce qu'un hamiltonien
doit satisfaire et ce qui est exclu. **(A) Identité** : pour tout opérateur de racine de masse C
hermitien 3 × 3, Q = 1/3 + (‖C_dev‖/‖C_iso‖)²/3 (partie isotrope (trC/3)I, partie déviatorique le
reste ; vérifié sur 200 matrices aléatoires à 10⁻¹⁶) ; donc **Koide ⇔ ‖C_iso‖ = ‖C_dev‖** (masses
mesurées : rapport 0,999991). **(B) Équipartition** : par degré de liberté (le doublet en a deux)
E_dev = 2E_iso donne Q = 1, le rang 1, deux leptons sans masse : exclu ; par **canal irréductible**
(singulet, doublet) E_dev = E_iso donne Q = 2/3 : chaque canal porte alors ‖·‖² = 941,5 MeV =
(m_e + m_μ + m_τ)/2, la moitié de la masse de la famille. **(C) Aucun extremum** : la fraction
isotrope s = 1/(1 + 2|b|²/a²) décroît strictement de 1 (masses égales) à 0 (rang 1), Koide est à
s = 1/2 sans point stationnaire : ni minimum ni maximum ne le sélectionne ; l'égalité doit être une
**contrainte de conservation**, pas un extremum. **(D) La forme quadratique statique des trois
brins** K = LI + M(U + U²) (M réel) est bien C₃-circulante et donne a² = 2|b|² pour M/L = 1/√2, mais
son doublet est dégénéré (m_e = m_μ, m_s/m_d = 67,9) : le dédoublement e/μ exige une phase de saut
complexe, φ = 2/9, qui donne 206,8 et 3477 sans changer les normes (rapport 1,000000) : la phase
est une holonomie, indépendante de l'égalité des normes. **Ce que l'hamiltonien doit satisfaire,
exactement** : (1) une symétrie C₃ (la forme) ; (2) une conservation « un quantum par canal
irréductible », pas par degré de liberté (le 45°) : le candidat de la base est R47, un quantum
par circuit fermé, si chaque canal est un circuit fermé, non démontré ; (3) une holonomie de saut
φ = 2/9 (le dédoublement), sans mécanisme (R63). **Verdict** : NON DÉRIVÉ ; le √2 n'est pas mis à
la main, il est montré équivalent à (2) ; (2) et (3) restent les deux règles à produire, et elles
sont indépendantes (la phase ne touche pas les normes).

**R80 — Les canaux C₃ (singulet, doublet) sont-ils des circuits fermés portant chacun un quantum ?**
(le point à démontrer laissé par R79)
→ `channel_circuits.py`, 4/4. **(A) La topologie dessinée** (R42, R54 : un anneau fermé de trois
brins en série, trois jonctions) est un triangle : espace des cycles de dimension 1, invariant sous
Z₃ : **un seul circuit fermé, le singulet ; le doublet n'a pas de circuit**, et R47 (« un quantum
par circuit fermé ») ne peut rien lui donner. Dans cette topologie l'énoncé est impossible.
**(B) La topologie où il a un sens** : trois boucles fermées coaxiales (une par brin), chacune
refermée sur sa propre jonction pôle à pôle : espace des cycles de dimension 3, caractère (3, 0, 0)
= singulet + doublet ; trois boucles de −e/3 à c sur R = ƛ donnent μ = μ_B et S = ℏ/2, et les trois
jonctions de R54 (la moitié statique) sont conservées : compatible avec R53 et R54. **(C) Même
alors**, le couplage magnétique statique des trois boucles, L = ln(8R/r_g) − 2, M = ln(8R/d) − 2,
donne M/L = 0,55 (brins qui se touchent), 0,32 (écart de jonction), 0,16 (d = 2w) contre 1/√2
requis ; 1/√2 demanderait d = 0,75 w, des brins qui se recouvrent. **(D)** Un quantum égal par
circuit donne E_s/E_d = (L + 2M)/(L − M) = 2,4 à 4,7, jamais 1 : la conservation « un quantum par
canal » de R79 n'est **pas** celle de R47, et l'égalité des normes n'est pas une égalité
d'énergies de circuits. **Verdict** : EXCLU que le 45° vienne de R47 appliqué aux circuits de
l'anneau, dans les deux topologies ; CONDITIONNEL que l'électron soit trois boucles coaxiales
(seule topologie où les canaux sont des circuits, sans rien casser de R53/R54). La règle « un
quantum par canal irréductible » reste à inventer, ou le 45° vient d'ailleurs.

**R81 — Le 45° comme conservation : X_singulet = X_doublet (après relecture : une quantité X
conservée à la formation du fermion, à raison d'un quantum par représentation irréductible ; Koide
commencerait à être dérivé si elle sortait de la rupture du DQD mère ou du partage
circulation/jonctions déjà utilisé pour g = 2).**
→ `koide_from_g2.py`, 5/5. **X est l'énergie, et le partage est celui de g = 2.** (A) Pour un
circulant (diagonale constante), ‖C_iso‖² = Σ_i|C_ii|², le poids **sur site**, et ‖C_dev‖² =
Σ_{i≠j}|C_ij|², le poids **de saut** : le canal singulet est ce qui reste sur une position, le canal
doublet ce qui passe d'une position à l'autre ; exact. (B) tr C² = m_e + m_μ + m_τ : la masse de la
famille est le poids total du réseau ; exact. (C) g = 2 pour chaque lepton (R53, R54 : moitié
statique aux jonctions, moitié en circulation ; g_e = 2,00232, g_μ = 2,00233) sommé sur la
famille : E_stat = E_circ = Σm/2 = 941,51 MeV. (D) **Appariement** : statique ↔ sur site (les
jonctions sont aux positions), circulant ↔ saut (la circulation passe entre positions). Alors
a² = E_stat/3 = 313,84 MeV et |b|² = E_circ/6 = 156,92 MeV, soit **a² = 2|b|² par g = 2**, sans √2
posé ; le a² de Koide + 2/9 + m_e (R76) vaut 313,86 (−0,007 %, c'est Koide à 10⁻⁵ restaté). (E)
**Portée** : l'appariement est familial, pas par particule (m_e/2 = 0,26 MeV contre a² = 314 : la
partie sur site contribue a² à chaque génération, alors que g = 2 donne m_k/2 ; seule la somme sur
la famille s'accorde) ; il ne touche pas φ = 2/9 ; pour une fraction statique f quelconque il
donne Q = 1/(3f) (f = 1/2 : 2/3 ; f = 0,81, le partage du nucléon R72 : 0,41). **Verdict** :
CONDITIONNEL, et c'est un vrai pas : le 45° de Koide est le « moitié-moitié » de g = 2 lu dans la
base des positions, à une condition près, que l'opérateur de racine de masse soit la matrice
d'amplitudes du réseau à trois positions (jonction = nœud, circulation = lien, masse = poids
total). R80 lisait les canaux comme deux circuits : mauvaise lecture ; les canaux sont nœud contre
lien, et le doublet **est** la circulation de l'anneau.

**R82 — Le mode impair de la section carrée, construit explicitement (suite de R78, après
relecture).**
→ `square_odd_mode.py`, 5/5. (A) Modes de Dirichlet du carré, ψ_mn = sin(mπx/w) sin(nπy/w) : le
fondamental (1,1) est pair sous toute rotation du carré (+1 à 90°) ; la paire (1,2), (2,1) porte la
représentation E de Z₄ : la rotation de 90° est la matrice [[0, 1], [−1, 0]], celle de 180° est −1
(caractère −2). Physiquement c'est **le déplacement du cœur de la circulation hors du centre de la
section** (motif dipolaire), l'analogue du mode différentiel de la paire (phase A). (B) Transport le
long du circuit avec une torsion de section t par tour : l'amplitude du motif dipolaire revient
multipliée par la rotation de 2πt : t = 1/2 donne exactement **−1** (ψ(φ + 2π) = −ψ, ψ(φ + 4π) = +ψ,
L_z ∈ Z + ½) ; t = 1/4 donne ±i (quart de période, anyonique, exclu comme signe de Pauli) ; t = 0, 1
donnent +1 : la base doit choisir t = 1/2. (C) Le fondamental reste +1 pour toute torsion : le −1
n'existe que si la circulation porte le motif dipolaire. (D) Coût : en lecture onde ce serait un
mode transverse excité ((1,2)/(1,1) = 2,5 fois la coupure, exclu par R47) ; en lecture vortex c'est
un cœur déplacé de w/4 tournant d'un demi-tour par circuit, trajet allongé de 0,13 %, sans mode ni
coupure : compatible avec R47 et R53 dans la lecture vortex seulement. **Verdict** : DÉRIVÉ qu'un
mode impair sous 180° existe sur la section carrée et qu'une demi-torsion de section le rend
antipériodique ; CONDITIONNEL que la circulation de l'électron porte ce motif (cœur hors centre)
plutôt que le fondamental centré ; restent le passage de L_z = ½ à j = ½ et l'échange par le tour
de ceinture (R74 D2). C'est la première route explicite du dépôt vers le spineur.

**R83 — De L_z = ½ à j = ½ : la toupie rigide est exclue, l'orbite de rotation reste.** (suite de
R82)
→ `spin_half_rotor.py`, 5/5. R82 donne K = ½ autour de l'axe de l'anneau ; comment en faire une
représentation j = ½ sans tour d'états excités ? **(A) Toupie symétrique rigide** (axe libre, K = ½) :
le fondamental est bien j = ½ à deux états, mais j = 3/2 suit à ℏ²[j(j+1) − ¼]/(2I_⊥) avec
I_⊥ = mR²/2 : **+3 mc² = 1,533 MeV** pour R = ƛ (0,862 MeV pour R = 4ƛ/3), puis j = 5/2 à 4,1 MeV : un
électron excité de spin 3/2 au MeV, exclu (aucune résonance Compton, compositeness > 10 TeV, R47).
**L'anneau n'est pas une toupie rigide : son orientation n'a pas d'inertie propre.** **(B) L'orbite** :
sans inertie d'orientation, tourner l'anneau n'est pas un mouvement mais la même configuration
vue tournée (éther de Lorentz du manuscrit) ; l'espace des états est l'orbite SO(3)/stabilisateur,
le stabilisateur étant la rotation autour de l'axe ; avec le mode antipériodique un tour complet
change le signe, donc l'orbite est SU(2)/U(1) = S² à un signe près, la sphère de Bloch, les états
cohérents de j = ½ : deux états, pas de tour. **(C) Comptage** : le motif dipolaire est l'irrep E de
Z₄, de dimension 2 = 2j + 1 pour j = ½ ; le fondamental centré, l'irrep A, un scalaire. **(D)
L'échange** : l'anneau est attaché par ses trois jonctions (R54) ; échanger deux objets attachés est
isotope à tourner l'un d'eux de 2π (tour de ceinture, R74 D2) ; avec le −1 de R82, Pauli ; topologie,
la seule entrée calculée est le −1. **Verdict** : EXCLU (toupie rigide, par le tour à 3mc²) ;
CONDITIONNEL (orbite de rotation sans inertie + mode dipolaire + attache ⇒ j = ½ et −1 d'échange).
**Ce qui reste** : (i) que l'électron porte le motif dipolaire ; candidat : la courbure de l'anneau,
w/R = 4/π² = 0,405, déplace naturellement le cœur radialement, et le demi-tour de section par
circuit fait tourner ce déplacement dans le repère de la section ; (ii) que l'orientation soit
sans inertie, ce que l'éther de Lorentz affirme et que le muon en vol vérifie pour l'horloge (R67).
La chaîne vers Pauli est maintenant écrite de bout en bout, avec ses deux maillons conditionnels
nommés.

**R84 — Le cœur de la circulation est-il hors du centre de la section ? (le maillon (i) de R83)**
→ `core_displacement.py`, 5/5. **Modèle** : l'anneau de l'électron comme ligne adaptée sans perte
(conducteur parfait, flux exclu), R = ƛ, section carrée w = 4ƛ/π² (w/R = 0,405), courant total I le
long de l'anneau ; le courant de surface se répartit sur le périmètre de la section pour rendre le
flux poloïdal ψ = rA_φ constant sur la surface ; filaments coaxiaux (inductances mutuelles par
intégrales elliptiques), ψ_i = ΣM_ij I_j = const, ΣI_j = I. **Résultat** : le centroïde du courant est
à r_c = 352,3 fm, soit **δ = R − r_c = 33,9 fm vers l'intérieur, 21,7 % de w** (8,8 % de R) ; face
interne/externe = 4,1 ; convergé à 0,3 % (20 → 60 filaments par côté), robuste au rayon effectif
des filaments à 1 % (h/2, h/4, h/8 : 34,2 ; 33,9 ; 33,7 fm) ; z_c = 0 (purement radial) ; tous les
courants positifs. **Échelle** : l'estimation K ∝ 1/r donnerait w²/(12R) = 5,3 fm ; le flux exclu
concentre le courant sur la face interne six fois plus, exposant en w de 1,76 (w² corrigé par
ln(8R/w)) : à w/R = 0,1 et 0,2, δ = 3,0 et 10,1 fm. **Fil résistif** (courant uniforme) : δ = 0 ; le
déplacement est propre à la ligne sans perte, la lecture de la base. **Sens** : le déplacement est
radial, fixe dans l'espace ; avec le demi-tour de section par circuit (R78, R82) il tourne de −π par
tour dans le repère de la section : c'est le motif dipolaire antipériodique, d'amplitude δ/w = 0,22.
**Verdict** : DÉRIVÉ que la courbure met le cœur hors du centre (l'électron porte le motif dipolaire
sans qu'on le choisisse, avec une amplitude de 22 % de la section) ; reste posé le demi-tour de
section par circuit (t = ½, R78), qui fait le signe. La chaîne vers Pauli n'a plus qu'un maillon
posé de ce côté, plus l'absence d'inertie d'orientation (R83 ii).

**Corrections sur R84 (après relecture).** (i) La robustesse au rayon effectif des filaments
(h/2, h/4, h/8) était annoncée dans le texte mais non calculée dans le PASS : elle est désormais
calculée et vérifiée (34,20 ; 33,94 ; 33,69 fm, écart 1,5 %, `core_displacement.py` 6/6). (ii)
« Conducteur parfait ⇒ flux exclu » confondait conducteur parfait et effet Meissner ; le modèle
est reformulé comme **condition constitutive posée pour le DQD** : ligne sans perte, courant sur
la surface du brin, flux poloïdal interne contraint (ψ = rA_φ constant sur la surface). Le mot
« dérivé » de R84 porte cet astérisque : dérivé de cette condition constitutive.

**R85 — Le nombre de Chern du mode transverse sur la sphère des orientations (test fixé avant le
calcul : A = i⟨ψ|dψ⟩, F = dA, c₁ = (1/2π)∫F ; si le mode déplacé de R84 donne |c₁| = 1, le −1
sous 2π est une propriété globale du fibré, pas une règle de torsion choisie).**
→ `chern_number.py`, 4/4. **Méthode** : états sur S² par rotation rigide de l'anneau, ψ(n̂) =
D(R_n̂)ψ₀ avec ψ₀ de charge axiale k (e^{ikα} sous la rotation de l'anneau autour de son axe) ;
courbure de Berry par plaquettes (Fukui–Hatsugai–Suzuki), invariante de jauge, sommée sur la
sphère (60 × 120). **(A)** k = 0, ½, 1 (matrices de Wigner) : c₁ = 0,0000, +1,0000, +2,0000 :
**c₁ = 2k**. **(B) Le cœur déplacé de R84**, un vecteur du plan ⊥ n̂ tournant avec la circulation à
sens unique (R53), calculé directement sur le champ (polarisation circulaire) : c₁ = +2 (hélicité
+1) ou −2 (hélicité −1) : **le cœur déplacé seul est un objet d'hélicité 1, pas un spineur.**
**(C)** Avec le demi-tour de section par circuit (t = ½), le mode a la charge axiale ½ dans le repère
de section : c₁ = 1, le fibré de spin ½, et le −1 devient global. **(D)** Donc c₁ = 2t' mesure la
charge axiale du mode, il ne la dérive pas ; le −1 exige t = ½. **Le candidat de la base pour
t = ½** : la brisure R4 (`spin_from_breaking.py`, phase A, re-exécuté, 8/8 : le partage du spin
1 → ½ + ½ est exact comme arithmétique d'ondes, une fille de trois brins à la fréquence de la mère
porte l'enroulement ½). **Verdict** : DÉRIVÉ que le mode déplacé seul a |c₁| = 2 et qu'avec t = ½ il
a c₁ = 1 ; le test de Chern ne fait pas émerger t = ½, il le mesure. **Le prochain test décisif** :
que l'enroulement 1 de la mère se partage à la brisure en deux demi-torsions de **section** (une
par fille), et non en deux demi-enroulements du triple ; si oui, t = ½ est hérité, pas posé.

**R86 — Le demi-tour est déjà dans la base : le quantum de circulation est une demi-onde.**
(suite de R85)
→ `half_wave_quantum.py`, 5/5. **(A)** Le quantum de circulation de la base (R32, R47, R53) vaut
E_circ = 4πKq²/trajet = πℏc/trajet = (hc/2)/trajet = 0,25550 MeV pour l'anneau de rayon ƛ, soit
exactement m_e/2 : c'est l'énergie d'un mode de longueur d'onde λ = 2 × trajet, **une demi-onde sur
l'anneau** (R47 le notait sans le lire : « l'énergie de circuit égale l'énergie du mode en
demi-onde pour tout trajet ») ; l'onde entière donnerait 0,511 MeV. **(B)** Une demi-onde ne se
referme sur un anneau que si le mode est antipériodique : avance de phase k × trajet = π par tour,
ψ(φ + 2π) = −ψ, ψ(φ + 4π) = +ψ ; enroulement ½ ⇒ L_z = ℏ/2 = R·E_circ/c : **le spin mécanique de R53 et
l'antipériodicité sont le même énoncé.** **(C) g tranche** : anneau antipériodique (E_circ = m/2,
S = ℏ/2, μ = μ_B) ⇒ g = 2 ; anneau périodique (onde entière, E_circ = m, S = ℏ) ⇒ g = 1, exclu par
g = 2,00232. **Donc t = 0 est exclu et t = ½ est requis par g = 2 via le quantum de la base : il
n'est plus posé.** **(D)** Le porteur de l'antipériodicité sur trois branches simples est le motif
dipolaire avec demi-tour de section (R82, holonomie exactement −1 = e^{iπ} de la demi-onde ; la
paire de la phase A n'est pas disponible pour l'électron) ; avec la charge axiale ½, c₁ = 1 (R85),
le fibré de spin ½. **(E)** Origine : la brisure R4 donne aux filles la longueur d'onde de la mère,
enroulement ½ (`spin_from_breaking.py`, phase A, 8/8). **Verdict** : DÉRIVÉ, à partir du quantum de
la base et de g = 2, que l'anneau de l'électron est antipériodique et que le demi-tour de section
est requis, non choisi. La chaîne vers Pauli : quantum demi-onde (R32) + g = 2 (R53) ⇒ Ψ(2π) = −Ψ
(R86) ; porteur géométrique (R82) avec amplitude dérivée (R84) ; pas de toupie (R83) ; c₁ = 1 (R85) ;
attache et tour de ceinture (R74, R83) ⇒ −1 d'échange. **Reste posé** : l'absence d'inertie
d'orientation (R83 ii), et le quantum lui-même, 4πKq² = πℏc (R32), qui est la définition de la
charge de vortex.

**Correction de R86 (après relecture).** Deux fautes : (1) R32/R47 avaient écarté la lecture onde
(le fluide y est un vortex, pas une onde) ; avoir l'énergie d'une demi-onde n'implique pas d'en
être une ; (2) circularité : q = e/(2√α) a été fixé (vortex.py, « spin condition
restated ») pour que E_circ = m/2, d'où S = ℏ/2 et g = 2 ; g ne peut pas servir une seconde fois. Et
`spin_from_breaking.py` suppose l'enroulement ½ dans sa lecture onde : pas une dérivation
indépendante. **Formulation retenue** (`half_wave_quantum.py` réécrit, 5/5) : avec p = E_circ/c,
l'action du quantum autour du circuit vaut ∮p dl = E_circ L/c = πℏ pour tout L ; si la phase physique
est e^{iS/ℏ}, l'holonomie vaut e^{iπ} = −1. **Verdict de R86 corrigé : CONDITIONNEL.** Établi : le
quantum R32 correspond exactement à une action de demi-tour πℏ. Non établi : que R32 dérive
l'antipériodicité. Cible : dériver 4πKq² = πℏc de la structure du DQD, indépendamment de g.

**R87 — Dériver le quantum 4πKq² = πℏc de la structure du DQD, sans g.**
→ `quantum_from_breaking.py`, 7/7. **(A) Ce qu'est l'identité R32**, en quatre formes équivalentes :
q = e/(2√α) = 5,853 e = **q_Planck/2** (q_P = e/√α, Kq_P² = ℏc) ; **q²Z₀ = πℏ = h/2** ; **E_circ·L/c = πℏ
pour tout L** (action de demi-tour) ; et ce qu'elle n'est pas : le flux propre électromagnétique de
l'anneau vaut 1,7·10⁻¹⁷ Wb = (h/e)/241, son énergie magnétique 1 keV contre 255 : le quantum n'est
pas électromagnétique (R53, R54). **(B) Dérivation candidate, sans g** : (i) la mère (R3, R4) est une
boucle neutre fermée de 3 DQD = 6 branches en série, périodique (Tw = 0, R61), portant un quantum
entier : Bohr–Sommerfeld, ∮p dl = h (n = 1) ; (ii) la brisure est locale et instantanée, la densité
de quantité de mouvement p′ le long des brins est conservée ; (iii) la brisure est symétrique
(conjugaison de charge) : deux boucles de 3 branches, chacune de longueur L_m/2. Donc chaque fille
porte ∮p dl = h/2 et E_d = p′c = (h/2)c/L_d = πℏc/L_d : **le quantum R32 est la moitié du quantum
entier de la mère.** **(C) Conséquences, en sorties** : avec R = ƛ depuis μ = ecR/2 = μ_B (m_e et μ_B,
pas g), E_circ = πℏc/(2πƛ) = m_ec²/2 exactement, la moitié de la masse circule ; S = RE/c = ℏ/2 ;
g = 2 (mesuré 2,00232). Énergie à fournir de l'extérieur : 2m_e − E_mère = 2 × 0,511 − hc/L_m =
0,7665 MeV, le « 0,77 MeV from outside » de la phase A. **(D) Ce qui reste** : les trois entrées
nommées (n = 1 sur la mère périodique, p′ conservé à la brisure, partage C-symétrique), aucune
n'étant g ni q : la circularité de R86 est levée ; l'interprétation « holonomie −1 si la phase
physique est e^{iS/ℏ} » ; et un caveat : une mère à quantum entier pèse hc/L_m = 0,26 MeV, aucun
boson neutre de 0,26 MeV n'existe libre, donc la mère doit être transitoire (l'intermédiaire de la
création de paire), ce que la base ne dit pas encore. **Verdict** : CONDITIONNEL, à trois entrées
physiques nommées ; si elles tiennent, 4πKq² = πℏc n'est plus une calibration mais la moitié du
quantum d'une boucle neutre, et E_circ = m/2, S = ℏ/2, g = 2 en découlent ; alors toute la chaîne
R82 → R86 change de statut, ce que visait la correction de R86.

**R88 — Pourquoi la mère à un quantum n'est pas un état libre (le caveat de R87).**
→ `mother_transient.py`, 5/5. **La mère** : boucle neutre périodique à un quantum entier,
E_m = hc/L_m = 0,2555 MeV, p = h/L_m : exactement les relations d'un photon de longueur d'onde
L_m = 4πƛ ; aucun verrou (charge 0, Lk = Tw + Wr = 0 : boucle plane à repère fixe, R77 ne
verrouille que Lk ≠ 0) ; sous le seuil de paire (E_m < 2m_e), elle ne peut pas se briser seule ;
sans verrou, elle se rouvre. **La mère est la forme fermée, transitoire, d'un photon sur un
anneau ; pas un boson neutre de 0,26 MeV libre**, cohérent avec l'absence d'un tel boson. **Les
filles** : action h/2 ; en onde libre ce quantum aurait λ = h/p = 2L_d, il ne tient pas sur la boucle
L_d, et un demi-quantum n'a pas de forme libre (un photon porte h par longueur d'onde) ; plus la
charge ±e conservée : verrouillées deux fois. **Annihilation** : e⁺e⁻ → 2γ de 0,511 MeV, λ_γ =
hc/m_ec² = 2πƛ = L_d exactement ; les deux demi-quanta et les deux moitiés statiques redonnent deux
quanta entiers, un par photon (2 × (0,2555 + 0,2555) = 2 × 0,511). **Spin** : 1 → ½ + ½, puis ½ + ½ →
deux photons. C'est la version de la base du contraste entre un photon libre et sans masse et un
électron massif et stable : boson = action entière, fermion = action demi-entière avec verrou de charge.
**Verdict** : CONDITIONNEL ; le caveat de R87 est levé au niveau des règles (pas de verrou ⇒
transitoire) ; restent la géométrie de la fermeture (où un photon se ferme sur trois DQD) et la
cinématique réelle de la création de paire (noyau, seuil 1,022 MeV).

**R89 — Une prédiction de la base ? La matière noire comme DQD ?** Matière noire : non, pas comme le milieu
(le DQD est l'espace, uniforme ; la matière noire s'agglomère) et pas comme objet, la structure ne
fixant la taille d'aucun objet neutre (R28, R88 : seuls les anneaux verrouillés sont stables, les
neutres verrouillés sont les neutrinos, légers). **Mais une prédiction existe, et elle mord** :
→ `hydrogen_darwin.py`, 5/5. Un électron étendu déplace le 1S de l'hydrogène comme un noyau
étendu, δE = (2π/3)αℏc⟨r²⟩|ψ(0)|² ; dans Dirac le terme de Darwin (mesuré, structure fine) vaut
(π/2)αℏc ƛ²|ψ(0)|². Si l'électron **est** l'anneau, sa taille doit reproduire Darwin : **⟨r²⟩ = (3/4)ƛ²,
r_rms = (√3/2)ƛ = 334,4 fm**, sans nombre libre. Les lectures actuelles de la charge : anneau fin à
R = ƛ (R53) : ⟨r²⟩ = 1,00 ƛ² (+33 %) ; distribution de R84 (charge = courant, section carrée,
concentrée vers l'intérieur) : **0,883 ƛ² (+18 %), soit +31 GHz sur le 1S** ; trois charges aux
jonctions à r_J = D/√3 = 136 fm (R5, R25) : 0,12 ƛ² (−84 %). Le 1S est connu à ~10 kHz : l'écart de
R84 est exclu par 3·10⁶ ; pour tenir, ⟨r²⟩/(¾ƛ²) = 1 à 6·10⁻⁸ près. **Caveat** : |ψ(0)|² est celui de la
mécanique quantique, et l'atome de la base est une orbite de Bohr (R75) ; la base doit produire
son propre calcul atomique. L'ordre de grandeur ne dépend pas de la lecture : une taille de 10² fm
se voit au meV, l'hydrogène est mesuré au neV. **Verdict** : PRÉDICTION (r_rms = 334 fm) et
TENSION (363 fm pour R84, +8,5 % en rayon) ; premier test qui mord ; il exige un calcul atomique
propre à la base et il tranchera. Même remarque pour la diffusion Møller au MeV, où un anneau de
charge répartie aurait un facteur de forme que le point de Dirac n'a pas.

**R90 — Matière noire = défaut neutre verrouillé du milieu DQD ? (hypothèse examinée ; critère
fixé avant le calcul : énumérer les plus petites boucles neutres à Lk ≠ 0, calculer E(R) par les
règles établies sans ajuster de masse, exiger un vrai minimum, poser m_DM = E_min/c², puis moments
EM et sections efficaces.)**
→ `dark_defect.py`, 4/4. **(A) Énumération** : un DQD fermé avec une demi-torsion est interdit (la
branche + se raccorderait à la branche −) ; un DQD avec une torsion entière (lien de Hopf des
branches ±e/3) est neutre mais porte un dipôle ~ (e/3)R = 33 e·fm à R = 100 fm, pas sombre (la
matière noire dipolaire est exclue) ; **trois DQD avec writhe 1/3 (Z₃)** : neutre, dipôle nul par
symétrie, quadrupôle et polarisabilité non nuls : le candidat X ; l'anneau 000 à writhe k/3 (les
neutrinos) a le même statut. **(B) E(R)** par les règles de la base (circulation h/2 ou h par
trajet, Coulomb des paires, pas de jonction faute de bout chargé) : **E·R = 89,4 MeV·fm constant de
R = 10 fm à 10⁵ fm, E = C/R, dE/dR < 0 partout, aucun minimum** ; raison dimensionnelle, la base
n'a que ℏc, α et l'ancre ƛ_e, un objet sans charge n'a pas de taille. **(C) Le seul ancrage**, épingler
X à l'écart du vide D₀ = 241 fm comme les jonctions de l'électron (R54) : L = 3D₀, m_X = 0,88 MeV
(h/2) ou 1,74 MeV (h) ; polarisabilité ~ R³ = 1,5·10⁶ fm³, section Rayleigh à T = 1 MeV de 129 barn
(Thomson 0,67), Γ/H = 2·10²⁰ au BBN : thermalisé, ΔN_eff ~ 1 contre N_eff = 2,99 ± 0,17 : **exclu** ;
et aucun neutre stable de 0,9–1,7 MeV dans les données e⁺e⁻ ou nucléaires. **(D)** Le nombre
examiné : ρ_DM c²/u₀ = 8,8·10⁻⁵/4,64·10²³ = 1,9·10⁻²⁸ ; avec A8 (u₀ ne gravite pas), une
surdensité du substrat n'est pas un mécanisme. **Verdict** : EXCLU comme prédiction. Un défaut
neutre verrouillé n'a pas de masse dans la base ; épinglé au vide il pèse ~1 MeV et le BBN
l'exclut. Le secteur sombre de la base, ce sont les neutrinos, dont elle ne fixe pas la taille.
Une prédiction de matière noire demanderait une constante nouvelle fixant la taille des boucles
neutres, ce que R28 réclamait déjà (« ce qu'est une corde sans charge »).

**R91 — Ce que la base prédit sur l'intrication.**
→ `bell_pair.py`, 5/5. La base n'a pas d'espace d'états : une configuration à la fois (éther de
Lorentz), pas de superposition, pas de règle de Born ; le manuscrit v2.9.2 a lui-même retiré son
mécanisme d'intrication faute d'équation (lignes 1164, 1212). **Ce qu'elle prédit malgré elle**,
comme modèle local à configurations définies, se calcule. **(A)** La paire de la brisure (R87) : deux
anneaux de circulations opposées, S₊ = −S₋ le long de l'axe de la mère, axe aléatoire : le singulet
classique. **(B)** Corrélation de spin E(a,b) : (i) projection de signe, E = −(1 − 2θ/π), CHSH = 2
(Monte-Carlo à 1 %) ; (ii) réponse de Malus sur la sphère de Bloch de R83/R85, E = −(a·b)/3, CHSH =
2√2/3 = 0,943 ; mécanique quantique E = −a·b, CHSH = 2√2 = 2,828. **(C)** Expériences sans faille :
Hensen 2015 (spins NV à 1,3 km) S = 2,42 ± 0,20, photons ~2,70 ± 0,05 : la borne locale 2 est
dépassée. **Verdict** : la base prédit CHSH ≤ 2 (0,94 avec sa propre mesure de Bloch) : **EXCLU
comme modèle local.** Une extension viable doit être non locale par le milieu (le repère
privilégié de l'éther le permet en principe, comme l'onde pilote) ou porter des superpositions
de configurations ; aucune équation dans la base. C'est, avec R89, la seconde prédiction qui mord,
et celle-ci mord déjà.

**Reformulation de R91 (après relecture).** La base n'a aucune loi de mesure ; le vrai
résultat est général : **pour toute loi locale A(a,λ), B(b,λ) à variables définies, Bell impose
|S| ≤ 2**. Les valeurs 2 (projection de signe) et 0,943 (réponse de Malus) sont deux réalisations
illustratives, pas des prédictions uniques. La paire de la brisure n'est pas un « singulet
classique » (le singulet est l'état quantique (|↑↓⟩ − |↓↑⟩)/√2) mais un **ensemble isotrope de
paires anti-alignées à axe caché n̂** ; Bell est l'expérience qui les distingue. Statut : **EXCLU
comme théorie locale à variables définies**, pas « DS entier exclu ». `bell_pair.py` réécrit en
conséquence (5/5).

**R92 — Peut-on dériver E(a,b) = −cos(a − b) avec ce que le milieu a déjà, sans le mettre en
entrée ?** (test fixé avant le calcul, cinq contraintes : marges ½, E = −a·b, S_max = 2√2, pas de
signalisation, pas de dépendance observable au repère de l'éther)
→ `bell_nonlocal.py`, 5/5. **(A) Lois locales** : scan de P(+|a,n̂) = f(a·n̂) (signe 1,999 ; Malus
0,943 ; rampes 1,92 et 2,00 ; cubique 0,32) : max S = 2 au signe, |S| ≤ 2 pour toute f. **(B) Ce que le
milieu a déjà de non local** : le quantum partagé (R47, R87 : les deux filles portent les deux
moitiés d'un seul quantum, une contrainte globale de conservation) et la sphère de Bloch comme
espace d'états (R83, R85). Si la mesure de A réoriente l'axe partagé vers ±a (contrainte globale,
instantanée dans le repère de l'éther) : avec la réponse signe, E = −sign(cos θ), **S = 4**,
super-quantique, exclu par l'expérience ; avec une réponse p(θ), E = −(2p − 1), et **E = −cos θ ⇔
p = cos²(θ/2), la règle de Born sur la sphère de Bloch, unique**. La base a la sphère et la
contrainte globale, pas la mesure : **−cos θ n'est pas dérivé**, et sans Born la contrainte globale
surchoote. **(C) Vitesse du canal** : la seule vitesse du milieu est c₀ = c ; Salart et al. 2008
(18 km, repères balayés sur 24 h) bornent le canal à > 10⁴ c : une onde sur le milieu est exclue
comme canal, seule une contrainte globale instantanée convient. **(D) Signature de repère** :
contrainte instantanée ⇒ les statistiques ne dépendent pas de l'ordre des mesures, δE = 0, aucune
prédiction nouvelle ; canal à vitesse finie ⇒ chute vers |S| ≤ 2 pour des détections simultanées
à L/v près, non observée, déjà bornée. **Verdict** : sortie honnête n° 1 du test : **−cos θ n'est
pas dérivé ; secteur quantique absent, squelette présent** (une contrainte globale, le quantum
partagé ; un espace d'états, la sphère de Bloch) ; la règle de Born, unique réponse compatible,
doit être ajoutée ; aucun δE ne sort. La base a construit de la cinématique quantique (S = ℏ/2,
g = 2, c₁ = 1, ψ(2π) = −ψ) sans la dynamique quantique (superposition, Born, états joints).

**Corrections de R92 (après relecture).** (1) Le quantum partagé de R47/R87 est une cause
commune de préparation, ce que Bell autorise ; ce n'est pas une non-localité ; la « réorientation
globale » de R92 B est une dynamique nouvelle, pas une propriété démontrée du quantum partagé. (2)
« Born est unique » ne vaut que dans l'ansatz E = −(2p − 1) ; Bell + non-localité + non-signalisation
ne sélectionnent pas Born (les boîtes PR existent, S = 4 en est l'exemple) : c'est la linéarité des
amplitudes qui sélectionne Tsirelson. (3) « Instantané ⇒ δE = 0 » n'est pas automatique ; il faut
montrer que les dépendances à l'ordre et à l'orientation s'annulent. Inscrites dans
`bell_nonlocal.py`.

**R93 — Born peut-elle émerger du flux quadratique d'un spineur DQD ?** (test fixé avant le calcul :
spineur physique + linéarité SU(2) + énergie quadratique + quantum indivisible, sans |ψ|² en entrée)
→ `born_from_flux.py`, 5/5. **Ingrédients déjà présents** : c₁ = 1 (R85) ⇒ un état local est un
spineur à deux composantes ; le doublet E de la section (R82) fournit deux amplitudes ; le
demi-tour de section par circuit (R82, R86) fait que tourner l'anneau de θ tourne le vecteur E de
θ/2 ; le réseau est linéaire et sans perte (théorème 4, nœud de Johns, diffusion unitaire) ;
l'énergie de ligne est quadratique ; le quantum est indivisible (R47, R87). **(A) Demi-angle** :
θ = 60° → E tourne de 30° ; θ = 2π → E → −E. **(B) Analyseur selon a = 2-port linéaire sans perte** :
puissances dans les canaux ±a = cos²(θ/2) et sin²(θ/2), somme 1 ; avec un quantum indivisible, la
conservation de l'énergie **en moyenne** sur un ensemble impose P(+) = |A₊|²/(|A₊|² + |A₋|²) =
cos²(θ/2) : **Born, sans postulat probabiliste** ; toute autre règle P ∝ |A|^{2k} (k = ½ : écart
0,116 ; k = 2 : 0,150) viole la conservation canal par canal ; entrées nommées : spineur physique,
2-port linéaire sans perte, énergie quadratique, quantum indivisible, conservation moyenne.
**(C) Tsirelson** : avec des amplitudes linéaires et Born, S ≤ 2√2 (singulet : 2,8284) ; le S = 4 de
R92 est exclu par la structure linéaire, pas par la non-localité. **(D) La paire de R87** (mère de
spin 1, circulations opposées le long d'un axe aléatoire n̂) est l'état triplet m = 0 le long de n̂ :
E = a·b − 2(a·n̂)(b·n̂) (vérifié sur l'état), moyenne sur n̂ = (a·b)/3, **S = 0,94 : pas de violation,
même quantique**. Le spin 1 de la mère va dans la paire (J = 1), comme en photoconversion ; un test
de Bell exige une préparation J = 0 (singulet), que la base n'a pas dessinée. Ce caveat est
confirmé et chiffré. **(E) Ordre des mesures** : pour le singulet et le triplet, la loi
jointe est identique dans les deux ordres (écart 0) : aucune dépendance à l'ordre privilégié ;
l'orientation n'entre que par l'axe de préparation ; ce qui n'est pas montré, c'est une dynamique
d'éther qui réalise ces projections. **Verdict** : CONDITIONNEL ; Born sort du flux quadratique
avec quatre entrées nommées et Tsirelson suit de la linéarité ; mais la paire de la base est un
triplet à axe aléatoire, sans violation, et **l'état joint de deux anneaux n'est pas une paire de
configurations : la superposition à deux corps reste le trou.** Ce que la base a gagné : pour un
seul anneau, l'espace des configurations (S²) est exactement l'espace des états purs d'un spin ½,
et la règle de comptage du détecteur découle de l'énergie ; ce qu'il lui manque : les états joints.

**Corrections de R93 (après relecture).** (1) Le demi-angle ψ = θ/2 était **imposé**, pas
dérivé : R85 vérifie c₁ = 1 avec un état de Wigner j = k = ½ en main ; que la rotation physique du
DQD agisse comme e^{−iθσ/2} n'est pas montré. (2) Born n'est établi que **si** l'analyseur DQD réalise
le mélange SU(2) (énergies moyennes Ē± ∝ |A±|² avant discrétisation) ; le nœud de Johns est un nœud
de réseau, pas un analyseur dérivé pour le doublet E ; la conservation totale seule ne donne que
P₊ + P₋ = 1. (3) La section C importe σ, ⊗ et le singulet : vérification de cohérence, pas
dérivation de Tsirelson par la linéarité DQD. (4) Mère de spin 1 ⇏ triplet m = 0 : deux spins
opposés le long de n̂ peuvent être |↑↓⟩, (|↑↓⟩ + |↓↑⟩)/√2 ou le singulet selon la cohérence et la
phase ; le moment orbital et l'environnement de création portent aussi du moment angulaire. (5) La
section E vérifie l'ordre-indépendance de la MQ importée, pas celle d'une dynamique d'éther.
Inscrites dans `born_from_flux.py`. Acquis nets : c₁ = 1 donne une structure spinorielle
candidate ; flux ∝ |A|² vient de la ligne linéaire ; le quantum indivisible transforme une fraction
d'énergie en fréquence d'événements ; Born est réduite à la dynamique de l'analyseur. Deux trous
distincts : R94a (l'analyseur SU(2) du Johns/DQD), R94b (l'espace d'états conjoint).

**R94a — Dériver le vrai analyseur SU(2) du doublet E, sans matrice de Pauli.** (test fixé avant le
calcul : le doublet E de R82/R84, une géométrie d'analyseur tournée de θ, les deux puissances
doivent sortir en cos²(θ/2), sin²(θ/2))
→ `analyzer_su2.py`, 4/4. Le champ E de l'anneau d'axe ẑ : d(φ) = cos(φ/2) r̂(φ) + sin(φ/2) ẑ
(demi-tour de section, d(2π) = −d(0)) ; un anneau d'axe n̂ = Rẑ porte Rd(φ). Trois constructions
d'analyseur selon â = ẑ, l'anneau incliné de θ, puissances = carrés de projections ou de
recouvrements **réels** : **(i)** projection du déplacement sur â moyennée le long de l'anneau :
P = 0,50 ; 0,53 ; 0,25 ; 0,10 ; 0,50 à θ = 0, 60, 90, 120, 180° (Born : 1 ; 0,75 ; 0,5 ; 0,25 ; 0) ;
**(ii)** recouvrement des champs après rotation rigide : (1 + 3cos θ)/4, négatif au-delà de 109°, ni
cos(θ/2) ni une puissance ; **(iii)** projection dans le plan de section au point de couplage sur â
projeté : 0,50 ; 0,79 ; 0,50 ; 0,21 ; 0,50. **(i) et (iii) donnent 1/2 à θ = 0 au lieu de 1 ; (ii)
donne 1 à θ = 0 mais le mauvais recouvrement angulaire : aucune ne porte le demi-angle de
l'axe.** **Ce que l'échec dit** : le cos(θ/2) est le recouvrement de deux
états du fibré c₁ = 1 (R85), qui exige la structure **complexe** : le doublet E combiné à la phase
de circulation (A = d_x + i d_y co-tournant, R53) et transporté avec la connexion du fibré ; un
analyseur qui ne voit que le déplacement réel ne peut pas donner Born ; il doit être sensible à
la phase de circulation. Non dessiné. **Verdict** (corrigé sur relecture) : **les trois
analyseurs réels naturels testés échouent** ; pas « tout analyseur réel ». Le no-go général est
représentationnel : un doublet réel à deux composantes qui transforme linéairement sous SO(3) a
D(2π) = I, alors que le spineur exige U(2π) = −I, donc le relèvement SU(2) ; nuance, le demi-angle
planaire peut être réel (cos θ/2, sin θ/2), c'est la totalité des rotations 3D qui exige SU(2)
(deux composantes complexes) ; et c₁ = 1 (R85) est déjà une donnée de fibré complexe. R94a se
réduit à : d'où vient physiquement la coordonnée complexe du fibré, et quel élément du réseau y
couple ? (R95.)

**R95 — Dériver le relèvement SU(2) depuis la phase de circulation, sans Pauli ni Wigner.** (test
fixé avant le calcul : Ψ(n̂) → Ψ(Rn̂), vérifier U(R₁R₂) = U(R₁)U(R₂), U(2π) = −I, U(4π) = I)
→ `su2_lift.py`, 6/6. **Entrées** : (1) le mode antipériodique de l'anneau (demi-tour de section,
R82 ; action πℏ, R86/R87) ; (2) les rotations physiques composent (loi de groupe) ; rien d'autre :
les rotations sont des matrices 3 × 3 réelles, suivies par continuité le long d'un chemin avec des
quaternions de Hamilton construits pas à pas depuis les matrices. **(A) Axial** : la rotation de α
autour de l'axe agit sur la section antipériodique par tirée en arrière, A(φ − α) = e^{−iα/2}A(φ)
pour la composante co-tournante (calculé sur le champ : α = π/2, π, 2π, 4π) : **U(2π) = −1,
U(4π) = +1**, une action qui n'est pas celle de SO(3), où 2π est l'identité. **(B) Suivi par
continuité** : tout tour complet, quel que soit l'axe (z, x, (1,1,1)/√3, π puis π autour de x),
ramène q = −1 ; deux tours, +1 ; les suivis composent (|q(g₂g₁) − q(g₂)q(g₁)| = 6·10⁻¹⁴). Donc une
loi de transformation qui compose (entrée 2) et vaut −1 sur le tour axial (entrée 1) est une
représentation du double revêtement : **U(2π) = −1 pour tout axe ; le −1 transverse est forcé,
pas choisi.** **(C) La connexion** : pour un lacet d'orientations de l'axe, le suivi rend une
rotation de retour d'angle égal à l'angle solide enclos et le mode de charge ½ prend e^{iΩ/2} ;
octant : angle de retour 1,5708 = π/2, w = cos(Ω/2) = 0,7071 ; grand cercle (Ω = 2π) : −1 ; intégrée
sur la sphère, (1/2π)(4π/2) = 1 = c₁ : **R85 retrouvé sans état de Wigner.** **(D) Ce qui reste** :
(i) la réalité des deux quadratures (doublet E × phase de circulation ; l'entrée 1 fixe la charge
½, pas l'existence physique des deux quadratures) ; (ii) l'analyseur couplé à cette amplitude
(R94a) ; (iii) l'état joint (R94b). **Verdict** : DÉRIVÉ que le mode antipériodique transforme sous
le double revêtement et que sa connexion a la courbure Ω/2, c₁ = 1 ; CONDITIONNEL à la loi de
groupe (une consistance, pas une dynamique) et à la réalité des deux quadratures. La structure
spinorielle de R85 n'est plus seulement mathématique : elle suit du demi-tour et de la composition
des rotations.

**R96 — La réalité des deux quadratures : que sont physiquement les deux composantes complexes du
spineur ?** (le reste (i) de R95)
→ `two_quadratures.py`, 5/5. **Candidat** : les deux polarisations circulaires (hélicités) du motif
E porté par le quantum de circulation, dans le repère de section à demi-tour. **(A) Identité** : vu
par le fluide qui circule à c, le repère de section tourne à ω_⊥ = ω_circ/2 ; un quantum de cette
rotation vaut ℏω_⊥ = ℏc/(2R) = πℏc/L = E_circ = m_e/2 pour R = ƛ (0,25550 MeV, exact) : **le quantum
indivisible de la circulation (R47, R87) est un quantum de la quadrature circulaire à
demi-fréquence.** **(B) Lecture mécanique exclue** : un oscillateur transverse du cœur de masse m/2
à ω_⊥ aurait une amplitude à un quantum √(ℏ/(m_circ ω_⊥)) = 2ƛ = 772 fm = 4,9 w, plus grande que
l'anneau ; et l'énergie classique du cœur déplacé de 34 fm tournant à ω_⊥ vaut 246 eV, mille fois
sous le quantum : les quadratures ne sont pas un déplacement mécanique mais **les deux hélicités
du quantum lui-même**, comme les polarisations d'un photon ; R47 (aucun mode transverse) tient.
**(C) Un quantum partagé** entre les deux hélicités, (a₊, a₋) avec |a₊|² + |a₋|² = 1 : espace des états
de dimension 2 ; l'application de Hopf (sans Pauli) l'envoie sur la sphère des orientations de
l'anneau (R83) : tout en a₊ → n̂ = +ẑ, tout en a₋ → −ẑ, partage égal → équateur ; |n̂| = 1 et
l'équivariance axiale (e^{∓iα/2} sur a± ⇔ n̂ tourné de α) vérifiées sur 200 tirages ; la phase
globale est la fibre, celle qui porte le −1 de R95 ; **quantum en a₊ = spin +½ sur l'axe.** **(D)**
N = 2 quanta donnerait trois états (spin 1) à E_stat + 2E_circ = 1,5 m_e : aucun électron excité ;
N est verrouillé à 1 (R47), non dérivé. **(E) Conséquence pour R94a** : l'analyseur doit coupler à
l'hélicité du quantum (un élément de ligne adaptée anisotrope, biréfringent), pas au déplacement
statique du cœur ; c'est pourquoi les trois constructions réelles échouaient. **Verdict** :
CONDITIONNEL ; les deux quadratures sont identifiées et leur quantum vaut exactement E_circ ; restent
posés que l'hélicité du quantum soit un degré de liberté physique du fluide, et le verrou N = 1.

**Corrections de R96 (après relecture).** (1) ℏω_⊥ = E_circ n'est pas une prédiction
indépendante (même nombre que R87) : une **compatibilité** exacte entre le demi-tour géométrique et
le quantum, pas une identification. (2) « Hélicité » est impropre : une polarisation transforme en
e^{∓iα}, ici e^{∓iα/2}, déjà du spin ±½ ; on dit **deux composantes circulaires candidates de charge
axiale ±½**, tant que ce ½ ne sort pas des équations du fluide. (3) La carte de Hopf montre la
compatibilité avec un spin ½, pas que le fluide possède ce C² : un doublet complexe normalisé est
déjà l'espace d'un spineur. (4) L'exclusion de l'oscillateur mécanique est un contrôle d'ordre de
grandeur, pas un théorème. (5) L'absence d'un état à 1,5 m_e ne verrouille pas N = 1 ; il faut une
règle dynamique ou topologique. Verdict de R96 corrigé : **pont mathématique conditionnel, pas
identification physique.** Verrou central : pourquoi le quantum DQD a-t-il exactement deux
amplitudes complexes indépendantes, transformant en e^{∓iα/2} et non e^{∓iα} ? Inscrites dans
`two_quadratures.py` (5/5).

**R97 — Un séparateur de modes réel, sans poser SU(2) ni θ/2** (barre fixée avant le calcul :
S†S = I, composition, |A₁|² = cos²(θ/2))
→ `mode_separator.py`, 4/4. Le seul objet physique disponible pour définir des canaux est le champ
du mode sur l'anneau ; un séparateur projette le champ entrant sur ses deux modes propres, les
champs des anneaux d'axes ±â, la seule identification entre anneaux distincts étant la tirée en
arrière par rotation rigide. Quatre champs testés : (a) le motif réel à demi-tour (R84) ; (b) le
même × la phase de circulation e^{iφ/2} (R86) ; (c) un motif circulaire complexe local ; (d) un
témoin de charge 1. **Résultats** : (a) = (b) = (c) : |A₁|² = 1 ; 0,39 ; 0,06 ; 0,02 ; 0,25 à θ = 0, 60, 90,
120, 180° (Born : 1 ; 0,75 ; 0,5 ; 0,25 ; 0), somme des puissances 1,25 → 0,125 → 1,25 : **écart à
cos²(θ/2) de 0,44 et pertes de 0,88** ; (d) suit cos θ (écart 0,36). La phase de circulation commune
s'annule dans tout recouvrement ; aucun champ ne donne cos²(θ/2), aucun n'est un 2-port sans
perte. **Ce que l'échec dit** : un séparateur qui agit sur le champ ne porte jamais le demi-angle ;
le e^{±iθ/2} de R95 est une propriété de la loi de transformation de l'**orientation** (loi de
groupe + demi-tour), pas des recouvrements de champs. **R96 était une reformulation spinorielle,
comme la relecture le laissait prévoir : le C² n'est pas encore une paire d'amplitudes de fluide.** Un
analyseur qui donne Born doit agir sur l'orientation elle-même (réorientation vers ±â) avec une
dynamique qui reproduit cos²(θ/2) ; cette dynamique n'est pas dans la base. **Verdict** : EXCLU
pour les séparateurs sur le champ ; R95 tient (transformation de l'orientation) ; la chaîne
« topologie → double revêtement → C² → analyseur → |A|² → Born » est établie jusqu'au double
revêtement et bloquée à l'analyseur. Le point de blocage est maintenant unique et précis : la
dynamique de réorientation d'un anneau dans un analyseur.

**Correction de R97 (après relecture).** Les canaux +â et −â ne sont pas
orthogonaux, donc « somme des puissances ≠ 1 » ne suffisait pas à conclure
« pas de 2-port unitaire ». Contrôle ajouté à `mode_separator.py` (5/5) :
orthonormalisation de Gram–Schmidt des deux canaux, puis part de puissance dans le sous-espace
et fuite hors du sous-espace. Résultat : pour les trois motifs à demi-tour, la part renormalisée
dans le sous-espace s'écarte de cos²(θ/2) de 0,25 au maximum (0,44 sur les puissances brutes), et
**jusqu'à 75 % de la norme sort du sous-espace à deux canaux** (63 % pour le témoin de charge 1) :
même résultat qualitatif, l'échec n'est pas un artefact de références non orthogonales. **Verdict
reformulé** : *les séparateurs naturels construits par projection du champ DQD échouent* ; ce n'est
pas un théorème d'inexistence de tout analyseur linéaire DQD, qui serait trop fort. Le demi-angle de
R95 appartient à la loi de transformation de l'orientation, pas aux recouvrements de champs ; R96
reste un pont spinoriel conditionnel. Le verrou suivant : **dériver une dynamique de
réorientation de l'anneau dans l'analyseur**, une interaction qui couple l'orientation interne du
défaut à l'axe de l'analyseur et engendre réellement la transformation SU(2), et non plus un
séparateur biréfringent passif.

**R98 — La dynamique de réorientation de l'anneau dans l'analyseur, à partir du seul couplage
de la base** (choix retenu : le moment μ_B dans un champ, R53).
→ `reorientation.py`, 5/5. Entrées : μ = μ_B n̂ dans un champ B le long de â (R53), S = (ℏ/2) n̂
(R53), pas d'inertie d'orientation (R83). **(A) Le couplage seul** : dS/dt = μ × B, précession de
Larmor à ω_L = 2μ_B B/ℏ = eB/m_e (g = 2 retrouvé) ; l'angle θ entre n̂ et â est conservé exactement
(le couple est ⊥ â) : **S·â est conservé** ; le couplage ne réoriente pas, il fait précesser. **(B)
Stern–Gerlach classique** : force μ_B cos θ ∂B/∂z, distribution des déflexions continue et plate
(dix classes à 0,10) ; l'expérience de 1922 montre deux taches : exclu. **(C) Précession amortie**
(dissipation) : n̂ → +â quel que soit θ (cos final = 1,0000 de 30° à 150°), P(+) = 1 ; l'expérience
donne ½ à 90° : exclu. **(D) Deux sorties seulement** (le quantum est indivisible, R47 : l'anneau
finit en +â ou −â) **et conservation en moyenne de ce que le couplage conserve exactement, S·â**
(équivalent : l'énergie −μ·B) : (ℏ/2)cos θ = (ℏ/2)[p − (1 − p)] ⇒ **p = (1 + cos θ)/2 = cos²(θ/2)**,
Born, unique, sans |ψ|² en entrée ; vérifié de 0° à 180°, énergie moyenne conservée. **(E)
Lecture** : l'analyseur agit sur l'orientation par le moment, pas sur le motif de champ (d'où les
échecs de R94a et R97) ; les deux canaux sont ±â ; le champ est le 2-port. **Verdict** :
CONDITIONNEL ; Born pour un anneau sort du couplage de la base, qui conserve S·â trajectoire par
trajectoire, et de deux sorties ; les alternatives continue (déflexion classique) et déterministe
(alignement amorti) sont exclues par l'expérience. **Non dérivé : le saut discret lui-même** (que
l'anneau finisse en ±â plutôt que de précesser), et la conservation prise en moyenne sur
l'ensemble. C'est le même argument que R93 (flux + quantum indivisible), transporté sur la seule
variable qui transforme avec le demi-angle, l'orientation (R95), et il n'a plus besoin d'un
analyseur de motif.

**R99 — L'atome de la base avec l'anneau : le test qui peut tuer la structure** (choix retenu :
arrêter d'ajouter des mécanismes, faire le test que la base permet déjà).
→ `hydrogen_ring.py`, 4/4. L'atome de la base est l'orbite de Bohr fermée par de Broglie (R75),
avec la cinématique relativiste de l'éther de Lorentz ; l'électron est l'anneau R = ƛ (R53, R84).
**(A) Sommerfeld = Dirac** : l'orbite relativiste donne E(n, k) = mc²[1 + α²/(n − k +
√(k² − α²))²]^{−1/2}, identique à Dirac pour k = j + ½ (1S, 2S/2P½, 2P3/2, 3D5/2 à 10⁻⁹ eV) ;
structure fine 2P3/2 − 2P½ = 10,950 GHz contre 10,969 mesuré (−0,18 % : la part QED, g − 2 et
Lamb, absente de Dirac aussi). **La base a la structure fine de l'hydrogène sans l'anneau**, par la
seule cinématique. C'est l'identité connue de 1916/1928 et elle reste une coïncidence dans la
base : k y est le nombre azimutal de l'orbite, pas j + ½, et rien n'explique pourquoi le spin de
l'anneau ne change rien. **(B) Anneau rigide à axe fixe dans l'orbite n = 1** : quadrupôle
U₂ = K R² P₂(cos χ)/(2a₀³), χ = angle entre l'axe de l'anneau et le proton : +0,725 meV (axe vers
le proton) à −0,362 meV (axe perpendiculaire), un dédoublement d'orientation du 1S de 1,09 meV
= 263 GHz. Le 1S n'a que le doublet hyperfin de 1,420 GHz : **exclu par un facteur 1,9·10²**.
**(C) La sortie** : un spin ½ n'a aucun moment de rang 2 ; la distribution de charge de l'anneau
dans tout état doit être sa moyenne d'orientation, sphérique (⟨P₂⟩ = 0), et le théorème de la
coquille ne laisse alors aucune correction dans l'orbite (a₀ ≫ R). L'orientation de l'anneau est
une variable de Bloch (R83), pas un axe classique : imposé ici par la spectroscopie, pas seulement
par l'absence de toupie. **(D) Ce qui reste de la taille** : la pénétration des états S (R89),
⟨r²⟩ = ¾ƛ² requis (334 fm) ; coquille sphérique R = ƛ : +33 % ; distribution R84 : +18 %.
**Verdict** : (A) IDENTITÉ (Sommerfeld–Dirac, connue ; coïncidence pour la base) ; (B) EXCLU ;
(C) CONDITIONNEL (orientation quantique imposée) ; (D) inchangé. La structure survit au test de
l'orbite et pas encore à celui de la pénétration : 334 fm requis, 363 à 386 fm obtenus. C'est le
point où couper ou consolider : ou bien la charge de l'anneau est plus concentrée que R84 (⟨r²⟩ à
réduire de 15 %), ou bien l'électron n'est pas cet anneau. Aucun mécanisme nouveau n'est à
ajouter avant d'avoir tranché ce point.

**R100 — Le facteur de forme électromagnétique de l'anneau** (critère fixé avant le calcul : partir
de la seule charge qui existe déjà dans le modèle, calculer F(q) = (1/e)∫ρ e^{iq·r} d³r et
⟨r²⟩ = −6 dF/dq² en 0 ; PASS seulement si la théorie existante produit F(q²) ≈ 1 malgré l'anneau de
386 fm, sans mécanisme ajouté pour sauver le résultat).
→ `ring_form_factor.py`, **4/5 : le critère échoue, et l'échec est le résultat.** Trois lectures de
la charge dans la base : (1) e sur l'anneau fin R = ƛ (R53 : c'est e qui circule) ; (2) charge =
courant de surface de la ligne adaptée, section carrée, cœur déplacé (R84) ; (3) e/3 aux trois
jonctions à r_J = 136 fm (R5, R25, lecture ancienne). **(A)** F(q) = ⟨j₀(qρ)⟩ (moyenne d'orientation) ;
⟨r²⟩ = −6 dF/dq² = second moment à 10⁻⁴ : 1,00 ƛ² (386 fm), 0,883 ƛ² (363 fm), 0,12 ƛ² (136 fm) ;
F = 0,47 ; 0,53 ; 0,92 à q = 1 MeV/c, ~10⁻⁴ à 1 GeV/c. **(B) L'orientation** : l'anneau fin est
ponctuel pour q le long de son axe (F = 1 exactement, la charge est dans le plan ⊥ q) et vaut
J₀(qR) = 0,25 pour q dans le plan ; mais l'orientation est une variable de Bloch de spin ½ sans
moment de rang 2 (R99 C), la densité de charge de tout état est sa moyenne d'orientation, F = j₀(qR)
= 0,47 : la seule lecture où F = 1 exige un axe classique fixe, que R99 a exclu ; **la sortie est
fermée par la base elle-même.** **(C) La référence** : l'électron de Dirac ponctuel ; dans le repère
de Breit u(p′)†u(p) = 2m exactement à tout Q² (vérifié de 10⁻⁴ à 10⁶ MeV²) : G_E = 1 ; le terme de
Darwin de l'hydrogène, ¾ƛ², est le facteur de normalisation m/E = (1 + Q²/4m²)^{−1/2} (−6 d/dQ² =
0,7499 ƛ²), une cinématique, pas une distribution. **La cible de R89 (334 fm) n'était pas un rayon
de charge ; la cible est G_E = 1.** **(D) Les sondes** : Compton 1 MeV à 90° (q = 1,06 MeV/c) :
|F|² = 0,18 ; 0,24 ; 0,84 contre Klein–Nishina vérifié au % ; e–p élastique à Q² = 1 GeV² : |F|² =
2·10⁻⁸ ; 2·10⁻⁹ ; 2·10⁻⁶, l'électron y est un point au % ; LEP : r_e < 10⁻³ fm, rapport 4·10⁵ en
rayon. **(E) L'échappatoire de l'instantané** : au GeV le temps d'interaction (7·10⁻²⁵ s) est 10⁴
fois plus court que le tour (8·10⁻²¹ s), la sonde voit une charge ponctuelle quelque part sur
l'anneau ; l'amplitude élastique reste la moyenne ⟨e^{iq·r}⟩ = F(q), et le complément 1 − |F|² irait
dans des états internes excités de l'anneau, que l'électron n'a pas (R47) et que e–p au GeV comme
Bhabha au LEP ne montrent pas : pas de sortie sans mécanisme nouveau. **(F) Le critère** : |F − 1|
< 1 % jusqu'à 1 GeV/c : aucune lecture ; F quitte le % dès q = 0,13 MeV/c (0,36 pour les jonctions).
**Verdict** : EXCLU. La charge du modèle suit l'anneau dans toutes ses lectures, et l'électron
mesuré a G_E = 1. Rien dans la base ne rend la charge ponctuelle : **cette représentation de
l'électron, la charge e portée par l'anneau de 386 fm, s'arrête ici** (décision posée
avant le calcul). Ce qui tombe avec elle : R53 tel que dérivé (μ_B = ecƛ/2 exige e circulant à ƛ),
le motif de charge de R84 et ce qui le lit comme charge (R85, R89, R99 B) ; ce qui ne dépend pas de
la position de la charge : le spectre de charge des brins (R1–R16), les masses par circulation
d'énergie (R39–R45, R87), le nucléon (R21–R31), la chaîne d'orientation (R82–R83, R95, R98) ;
ce qui est à décider par l'auteur : où est la charge, et d'où vient alors μ_B.

**R101 — L'hydrogène repris avec le facteur de forme de R100.**
→ `hydrogen_form_factor.py`, 3/3. **(A) L'atome de la base** (orbite de Bohr–Sommerfeld, R75,
R99) : le périhélie de l'orbite (n, k) vaut n a₀(n − √(n² − k²)) ; le plus petit sur tous les états
est a₀/2 = 26 459 fm = 68 R (k = 1, n → ∞ ; 52 918 fm pour le 1S, un cercle). Théorème de la
coquille : le potentiel de la moyenne d'orientation (R99 C) est exactement −K/r hors d'elle
(vérifié à 10⁻¹⁵ pour les trois lectures) : **l'atome de la base ne voit pas l'anneau, décalage
nul pour toute lecture.** L'hydrogène n'est pas le test dans la base ; R100 l'est. **(B) Avec la
fonction d'onde 1S importée** (le caveat de R89) : décalage exact ∫|ψ|²(V_ρ − V_point) = +231,9 ;
+204,8 ; +28,7 GHz (développement en ⟨r²⟩ : 233,6 ; 206,3 ; 28,8, à 1 %) ; ce que l'expérience laisse
au-dessus de Dirac sur le 1S est le déplacement de Lamb, 8,17 GHz, que la base n'a pas non plus :
même en lui attribuant tout le Lamb, l'anneau déplace le 1S 25 à 28 fois trop, les jonctions 3,5
fois. **(C) La cible de R89 est retirée** : le terme de Darwin est la normalisation m/E d'un point
(R100 C), pas une taille ; l'écart de 15–18 % entre 334 et 363–386 fm n'était pas la question. Bornes :
hydrogène, si tout le Lamb était une taille, r_rms ≤ 72 fm ; diffusion (R100), 10⁻³ fm ; l'anneau
est hors des deux. Ce qui survit de R99 : (A) Sommerfeld = Dirac, la base a la structure fine par
la seule cinématique. **Verdict** : l'hydrogène ne tranche qu'en important la mécanique quantique ;
R100 tranche sans elle, et dans le même sens : la charge électromagnétique de l'électron n'est pas
étalée sur 386 fm.

**R102 — D'où vient alors μ_B ? Le moment de Bohr comme boucle de charge, contre la diffusion.**
→ `moment_without_loop.py`, 3/3. La base n'a qu'une source de moment magnétique, le courant de
charge qui tourne (R53 : μ = qcR/2 = μ_B pour qR = eƛ). **(A) La borne de Lorentz, exacte** :
μ = qvR/2 et μ_B = ecƛ/2 ⇒ (q/e)(v/c)R = ƛ ; pour la charge e à v ≤ c, **R ≥ ƛ = 386 fm**, quelle que
soit la boucle. R100 exige R < 0,048 fm (F = 1 à 1 % jusqu'à 1 GeV/c) et < 5·10⁻⁴ fm (LEP) : une
boucle de charge e portant μ_B à cette taille tournerait à v/c = 8·10³ à 8·10⁵. **(B) Le facteur de
forme magnétique de la boucle à ƛ** : F_M = 2J₁(qR)/(qR) pour q ⊥ axe, partie de rang 1 (la seule
d'un spin ½) par moyenne sur les directions de q : 0,72 à 1 MeV/c, 7·10⁻⁷ à 1 GeV/c, contre G_M = 1
au % dans la section de Rosenbluth e–p à Q² = 1 GeV² (tenseur leptonique d'un point). **(C) La
référence** : Dirac ponctuel dans le repère de Breit, u(p′)†α⃗u(p) = i(σ⃗ × q⃗) exactement à tout Q²
(vérifié de 10⁻⁴ à 10⁶ MeV²) : G_M = 1, le moment μ_B **sans boucle**, porté par la structure
spinorielle (Gordon : aimantation (e/2m)ψ̄Σψ, d'étendue le paquet, pas ƛ), et g = 2 avec. **(D)**
μ_B et G_E = G_M = 1 ensemble exigent un moment qui n'est pas un courant de charge spatial ; la
base n'en a pas. **Verdict** : EXCLU, μ_B par une boucle de charge, pour toute taille de boucle.
L'électron mesuré a charge et moment ponctuels (< 10⁻³ fm) et sa taille ƛ est cinématique (m/E
pour la charge, σ × q pour le moment). La circulation d'énergie à ƛ (masses R39–R45, spin R53)
n'est pas touchée si elle est neutre ; **le moment n'a plus de source dans la base** : ou bien elle
fournit un moment sans courant de charge, ou bien elle adopte la structure de Dirac. La décision
revient à l'auteur ; c'est le point exact où la base et l'électron de Dirac se séparent.

**R103 — Décision : l'électron électromagnétique est celui de Dirac.**
→ `electron_is_dirac.py`, 3/3. Deux issues après R100–R102 : (a) inventer un moment sans courant
de charge, un mécanisme nouveau, interdit par le critère de R100 ; (b) donner l'électron
électromagnétique à Dirac (point, G_E = G_M = 1, μ_B et g = 2 par la structure spinorielle, Darwin
= m/E) et ne garder de la base que ce qui ne dépend pas de la position de la charge. **Décision :
(b).** Ce que (b) coûte, calculé : **(A)** les nombres de l'électron dans la base sont des identités
de Compton ajustées à Dirac : S = R·E_circ/c = ℏ/2 et μ = qcR/2 = μ_B sortent du seul choix (R = ƛ,
E_circ = m/2, q = e) de R53 ; toute la masse en circulation à ƛ donne g = 1, le rayon du
Zitterbewegung ƛ/2 avec toute la masse donne μ_B/2 : **g = 2 est le partage moitié-moitié posé,
pas une sortie** ; R53 passe à IDENTITÉ par construction, g = 2 devient une entrée (Dirac). **(B)**
Zitterbewegung de Dirac au repos, calculé (α(t) = e^{iHt}αe^{−iHt}) : v = c, amplitude ƛ/2,
ω = 2mc²/ℏ, action par période E·T = πℏ ; la base : R = ƛ, ω = mc²/ℏ (l'horloge de de Broglie),
E_circ·T = πℏ. Même vitesse, même action : **le demi-quantum πℏ de R86–R87 est l'action du
Zitterbewegung**, rayon et fréquence à un facteur 2 près (m/2 à ƛ contre m à ƛ/2). **(C)** R54
(moitié statique = trois jonctions) : 3ℏc/(π²D) = m/2 est une identité qui *définit* D = 6ƛ/π² ;
son seul contenu est 6/π² = 0,608 contre 2cosh(π)/37,1 = 0,625 (+2,8 %) : DÉRIVÉ → COÏNCIDENCE.
R84–R85 : sans objet pour la charge (l'orientation de R82–R83 et R95–R98 reste) ; R89 : retiré ;
R99 A tient (la base a la structure fine par Sommerfeld). **(D)** Ce qui reste à la base, hors de
Dirac : le spectre de charge des brins (R1–R16), la structure des générations (Koide,
conditionnelle, R76–R81), l'échelle des quarks et le nucléon (R21–R31), la tension forte, la force
nucléaire, la loi de fuite (identité avec G_F, R68–R69). L'anneau à ƛ reste comme circulation
d'énergie neutre, sans charge dessus, et ne prédit rien au-delà de Dirac pour l'électron.
**Verdict** : DÉCISION (b). Le secteur électron de la base est une reformulation de Dirac, avec
une boucle que la diffusion exclut ; le contenu propre de la base est ailleurs (brins, générations,
hadrons). C'est là que la consolidation doit porter.

**R104 — L'électron comme quantum d'un champ universel** (hypothèse examinée : un électron non
localisé tant qu'il n'est pas observé, quantum d'un champ électronique universel).
→ `field_quantum.py`, 6/6. Le manuscrit le dit déjà : l'électron est le quantum de la ligne, pas
son soliton ; un quantum est étalé comme son mode tant qu'il n'interagit pas et se prend en entier
quand il est absorbé ou diffusé. Ce que la lecture achète et ce qu'elle coûte, calculé. **(A)** Les
équations du télégraphiste sur une ligne adaptée sont un champ à deux composantes du premier ordre :
les modes propres du symbole sont V ± Z₀I à ±c sans dispersion, i∂_tψ = −icσ_z∂_xψ, la paire de
Weyl 1+1 D (identité). **(B)** Sur un anneau fermé de longueur L, le spectre est ℏc|k| avec
k = 2πn/L (secteur périodique) ou 2π(n + ½)/L (antipériodique) : **le quantum entier 2πℏc/L de la
mère (R87) est le fondamental périodique, le demi-quantum πℏc/L de la fille (R47, R86) le
fondamental antipériodique ; le −1 sous un tour est la condition aux limites du champ** (identité).
**(C)** Le mode fondamental antipériodique porte L_z = ℏ/2 à tout rayon ; son énergie ℏc/(2R) fixe
le rayon : avec toute l'énergie de repos dans le mode, R = ƛ/2 = 193 fm, tour à 2mc²/ℏ, phase à
mc²/ℏ, **les trois nombres du Zitterbewegung de Dirac (R103 B), sans moitié statique**. La lecture
R53 (R = ƛ, m/2 dans le mode) est le même mode à rayon double, qui doit loger m/2 ailleurs (R54,
coïncidence). **(D)** Le vertex de charge d'un quantum de champ : |⟨k+q|ρ̂(q)|k⟩| = e pour tout q
(vérifié à 10⁻⁹ de 0,5 à 100 MeV/c), quelle que soit l'étendue du mode : **F = 1 par construction**,
contre j₀(qR) = 0,45 à 1 MeV/c pour la charge classique étalée (R100) ; la « taille » d'un quantum
est la longueur d'onde de son paquet, pas une distribution de charge. **(E)** Le moment sans boucle :
pour un champ à deux composantes couplé au premier ordre, (σ·π)² = π² − eℏσ·B (vérifié à 3·10⁻¹⁴
dans la représentation de Landau), donc H = (σ·π)²/2m contient −μ_Bσ·B : μ = μ_B, g = 2, sans
courant de charge spatial ; Lévy-Leblond (1967) : la linéarisation de Schrödinger suffit, la
relativité n'est pas nécessaire. **(F) Ce qui manque à la base** : son doublet (V₊, V₋) est attaché
à une direction de ligne (σ_z∂_x) ; pour σ·∇ il faut que le doublet tourne comme un spineur avec la
direction de propagation (le relèvement SU(2) de R95 appliqué au mode du milieu, pas à un anneau)
et que les trois directions de la trame portent l'algèbre de Pauli ; V2.10 n'a que Φ et θ : une
addition structurelle, une seule, nommée. **(G) Conséquence sur l'échelle des hadrons** : l'ancre
ℓ₁(3) = 2πƛ/3 était « le circuit de l'électron divisé par trois » ; dans la lecture champ le circuit
de l'électron mesure πƛ, et « le quark = l'électron à l'échelle 9 » pèserait 509 MeV, trois quarks
1525 MeV > m_p. Les nombres hadroniques (R41–R45) tiennent seulement si 2πƛ est une longueur posée ;
E_quark = (m_e/2)·3^{2π} n'est plus une géométrie de l'électron. **Verdict** : CONDITIONNEL ; la
lecture champ est cohérente avec R99–R103 et les force (F = 1, ƛ cinématique, demi-quantum =
secteur antipériodique, Dirac sans moitié statique, μ_B et g = 2 par la structure du premier ordre) ;
son prix est une addition (le doublet spinoriel du milieu, F) et une rétrogradation (l'ancre
hadronique devient posée, G). Candidat R105 : écrire le doublet du milieu sur les trois directions
de la trame et tester l'algèbre de Pauli.

**R105 — Le doublet du milieu sur les trois directions de la trame : l'algèbre de Pauli** (le
candidat nommé en R104 F).
→ `weave_doublet.py`, 4/4. **(A) La trame réelle ne peut pas.** (i) Une trame réciproque (champ
(V, I) réel, renversement du temps T² = +1) a des hamiltoniens effectifs réels symétriques, dont
la composante σ_y est identiquement nulle (vérifié sur 1000 tirages) : au plus deux matrices de
Pauli, jamais trois. (ii) Les six demi-lignes d'un nœud O_h (24 rotations construites, classes
E, 8C₃, 3C₂, 6C₄, 6C₂′, caractères 6, 0, 2, 2, 0) se décomposent en **A₁ + E + T₁** : un scalaire, un
doublet réel E (représentation de O ⊂ SO(3), 2π → +1, bosonique) et un vecteur (spin 1). Aucun
doublet spinoriel : le « carrier neutre » de la phase A, redit en représentations. **(B) Ce qui
fournit le i** : une circulation à sens unique. Les deux quadratures d'une onde progressive
tournent sous la translation du temps avec un générateur J, J² = −1, et T le renverse
(TJT⁻¹ = −J) : une onde stationnaire n'a pas de structure complexe définie ; l'anneau à sens unique
(R53) a le i, la trame réciproque ne l'a pas. **(C) Ce qui porte l'algèbre de Pauli** :
l'orientation d'une unité qui circule (R95). Les coordonnées spinorielles ψ(n̂) = (cos θ/2,
e^{iϕ} sin θ/2) avec la phase de circulation forment un C² (Hopf, ψ†σψ = n̂, vérifié) ; une
rotation de l'orientation agit par l'élément SU(2) du relèvement de R95, Uψ(n̂) = ψ(Rn̂) à une
phase près (|recouvrement| = 1 à 10⁻⁶) ; le commutateur de deux petites rotations (δ = 0,05 autour
de x puis y) est la rotation nette de δ² = 0,0025 autour de z, et son relèvement vaut
exp(∓iδ²σ_z/2) (coefficient 0,00125, σ_x et σ_y à 3·10⁻⁵) : **[σ_x/2, σ_y/2] = iσ_z/2 est la loi de
composition des rotations de l'orientation**, pas une propriété des directions du réseau.
**(D) L'opérateur moyen d'un milieu de telles unités** : chaque unité porte la paire 1+1 D le long
de son axe, h = c(σ·n̂)(n̂·p) dans son repère ; la moyenne sur les orientations (isotrope à 10⁻³,
ou les trois axes cubiques, exactement) donne ⟨(σ·n̂)(n̂·p)⟩ = (1/3)σ·p : **la forme de Weyl sort de
la moyenne, avec une vitesse c/3**. L'électron a c dans E² = p²c² + m²c⁴ : la règle de nœud doit
restaurer c pour le secteur spinoriel comme le théorème 3 du manuscrit le fait pour le secteur
scalaire ; non calculé. **Verdict** : CONDITIONNEL. Les trois directions de la trame ne portent que
du spin 0 et 1 ; le champ électronique universel est le champ des excitations orientées à sens
unique du milieu (le secteur antipériodique de R104), dont l'orientation porte SU(2) et la
circulation le i ; sa forme moyenne est σ·p ; sa vitesse est c/3 tant que la règle de nœud n'est
pas écrite. **R106 candidat** : ce que le nœud O_h fait à une excitation orientée à sens unique qui
passe d'une ligne à l'autre (transport cohérent du spineur, vitesse c).

**R106 — La règle de nœud : transporter une excitation orientée à sens unique d'une ligne à
l'autre de la trame, avec son spineur, et à quelle vitesse** (le candidat de R105).
→ `node_transport.py`, 6/6. Le nœud de la base est le SCN de Johns (`v2.9/scripts/johns/S_johns.npy`,
12 ports, l'unique nœud isotrope de son ansatz). **(A) Reproduit** : symétrique, unitaire, deux
branches acoustiques à v = 1/2 sur 12 directions (2·10⁻⁷) ; c'est le c₀ de la base (vitesse de ligne
1, maille 1). **(B) L'étiquette inerte** : attacher un spineur à chaque impulsion et le faire
« suivre la direction » par une base d'hélicité par direction de mouvement, S_spin = W_out(S ⊗ I₂)W_in†,
est une relabellisation : bandes du SCN doublées exactement (4·10⁻¹⁵), v = 1/2, holonomie +1 sur la
boucle carrée ; le réseau ne voit pas ce spineur. **(C) Le transport géométrique** (relèvement SU(2)
de la rotation la plus courte à chaque virage, R95) donne −1 autour de la boucle carrée (quatre
virages de 90° autour de z), mais le nœud S_ij U_ij n'est pas unitaire (‖S†S − I‖ = 1,00) : la règle
de nœud d'un spineur n'est pas « le SCN plus une rotation ». **(D) La règle construite.** Sur les
six états d'hélicité + |n̂, +⟩ (une excitation à sens unique, spineur verrouillé à sa direction), le
groupe octaédrique binaire (48 éléments) agit par j = ½ ⊕ j = 3/2 (2 + 4, commutant de dimension
2) ; le nœud unitaire équivariant est une phase par composante, et c'est la famille complète.
Contrôle scalaire (six directions, A₁ + E + T₁, commutant 3, 48² phases) : le seul point isotrope
à branche linéaire est A₁ et T₁ à phase 0 et E à π, le nœud shunt (1/3)J − I, v = 1/√3 (4·10⁻⁷).
Spineur : le secteur j = 3/2 à phase 0 ne donne aucun point isotrope ; le secteur j = ½ à phase 0
donne, pour toute phase β du j = 3/2 entre 0,1π et 1,9π, **un cône de Weyl isotrope** (une branche
±v|q|, anisotropie < 10⁻⁴, linéaire à 2 %), avec **v = 1/3 exactement à β = π** (0,333333205, 5·10⁻⁷)
et v de 0,331 à 0,336 sur toute la famille ; β → 0 ou 2π rend le nœud identique, balistique et
anisotrope. Le c/3 de R105 D est donc la vitesse exacte du nœud spinoriel, pas un artefact.
**(E)** La même trame donne au photon (SCN) c₀ = 1/2, au scalaire 1/√3, au spineur verrouillé 1/3 :
**v_e/c₀ = 2/3**, contre |v_max,e − c|/c < 10⁻¹¹ mesuré au LEP (Hohensee et al. 2009). **Verdict** :
EXCLU sur la trame cubique de la base. Une excitation de spin ½ verrouillée à sa direction s'y
propage isotropiquement, avec le bon cône de Weyl et le −1 par tour, mais aux deux tiers de la
vitesse de la lumière de la même trame ; un spineur qui va à c₀ y est inerte (pas de −1). **La trame
ne peut pas porter à la fois le spineur et la vitesse.** Ce qui reste : ou bien le champ électronique
n'est pas une excitation de la trame cubique (faisceaux n ≥ 3 de la phase A, autre géométrie de
nœud), ou bien un mécanisme absent partage le nœud entre le spineur et le photon. C'est le point
exact où « l'électron est le quantum de la ligne » rencontre la relativité.

**R107 — Le dernier balayage sur la trame de la base : le spineur avec la polarisation du SCN.**
→ `polarized_spinor_node.py`, 4/4. Le photon du SCN n'atteint c₀ = 1/2 que grâce à sa polarisation
(deux états par direction) ; une excitation qui porte la polarisation du SCN et le spineur peut-elle
atteindre 1/2 ? **(A) Représentations** : les douze états du photon |n̂, e_p⟩ se décomposent sous O
en 2T₁ + 2T₂ (commutant 8, centre 2) ; les douze états d'hélicité + |n̂, e_p, +⟩ sous le groupe
octaédrique binaire en 2G + E½ + E′½ (commutant 6, centre 3) ; les copies d'un bloc de
multiplicité 2 sont alignées (le projecteur sur une copie mélangée commute avec le groupe) ; le SCN
en base de direction est unitaire, équivariant, à v = 1/2. **(B) La méthode exacte au premier
ordre** : les branches linéaires viennent du sous-espace E₁ de valeur propre 1 du nœud, et au
premier ordre ω = valeurs propres de P₁(q·N)P₁ avec N_a = diag(n̂_i·e_a), ce qui ne dépend que de E₁
et pas des phases des autres composantes ; pour un nœud équivariant, E₁ est une somme de
composantes irréductibles (dans un bloc de multiplicité 2 : rien, une copie quelconque, un point de
CP¹, ou les deux). **Énumérer tous les E₁, c'est parcourir la famille complète sans balayage de
phases.** Calibration : le E₁ du SCN (les deux copies d'un bloc T, dimension 6) redonne quatre
branches à v = 1/2 (anisotropie 6·10⁻¹⁶) ; sur 534 E₁ isotropes du photon, **1/2 est le maximum**
(une copie mélangée plafonne à 0,498) : le SCN est le nœud isotrope le plus rapide de sa famille.
**(C) Le spineur polarisé** : les seuls E₁ isotropes sont E½, E′½ ou les deux, tous à **v = 1/3**
(quatre branches ou deux) ; le bloc G, une copie quelconque (CP¹ à 24 × 13 points) ou les deux, n'est
jamais isotrope. Référence R106 retrouvée : E₁ = j = ½ → 1/3. **Verdict** : EXCLU, et la question
« sur cette trame » est fermée : avec ou sans polarisation, toute excitation de spin ½ verrouillée à
sa direction se propage sur la trame cubique de la base isotropiquement à exactement c_ligne/3,
le photon à c_ligne/2, **v_e/c₀ = 2/3**, contre 10⁻¹¹ (LEP). Le 1/3 et le 1/2 sont des constantes de
groupe de la trame cubique (éléments de matrice réduits de n̂ sur j = ½ et sur T₁ ⊗ T₁), pas des
réglages. Note technique : l'extraction du noyau droit dans `node_transport.py` conjuguait mal les
vecteurs (cas complexe) ; corrigée ici, sans changement des résultats de R106.

**R108 — Les faisceaux n ≥ 3 comme porteur du champ électronique** (hypothèse examinée).
→ `bundle_carrier.py`, 4/4. Phase A (steps 3a, 3b, 5) : un faisceau de n brins indistinguables
porte un doublet de modes différentiels dont la combinaison circulaire a une charge de Berry ±a(n)
sous la rotation du repère autour de l'axe ; l'inclinaison de l'axe n'a pas d'élément de matrice
dans le doublet, donc le transport le long d'un chemin de directions a l'holonomie e^{±iaΩ}. Un
spineur, c'est exactement cela avec a = ½ (R95, R105). **(A)** a(n) recalculé avec la machinerie de
la phase A (grille 1401², D/r = 2cosh π) pour n = 3…8 : 0,186 ; 0,329 ; 0,432 ; 0,507 ; 0,564 ; 0,608
(a(3) = 0,1858 reproduit) ; et avec le rayon de conducteur r = 0,5R et 2R : de 0,148 à 0,248 pour n = 3,
de 0,430 à 0,613 pour n = 6 : **a est une phase géométrique continue du mode, en n et en rayon,
pas une charge quantifiée**. **(B) L'univalence** : sous un tour complet, e^{2πia} ; un porteur
isotrope exige ±1 (représentation de SO(3) ou de son double). Distances à ±1 : 1,10 ; 1,02 ; 0,43 ;
0,044 ; 0,40 ; 0,67 pour n = 3…8. Le plus proche est n = 6 (trois DQD, la mère de R3), 2a = 1,014, à
1,4 % ; mais 2a(6) varie de 0,86 à 1,23 avec le rayon et ne vaut exactement 1 qu'à r = 0,947 R : un
réglage du rayon, pas une structure. **Aucun faisceau n'est un spineur par structure** ; un doublet
à a non demi-entier n'est pas univalent sous 2π, aucun nœud équivariant ne peut le transporter sur
une trame isotrope (le −1 exact de Kramers est mesuré). **(C)** Si a valait ½, le doublet serait le
spineur verrouillé de R105, transporté sur la trame cubique à 1/3 contre 1/2 pour le photon
(R106–R107) : les faisceaux n'échappent pas à R106, ils ne font que fournir ou non le spineur.
**(D) Le faisceau fermé de l'électron** (n = 3) : holonomie 2π[(1 − a)Lk + aWr] (step 3b, R60, R77) ;
avec le repère verrouillé sur le milieu (Tw = 0, R61), Lk = Wr = 1/3 donne 120,000°, l'étiquette de
génération (R60, R76), jamais π ; π exigerait Wr = +1,23 à Lk = 1/3 (Tw = −0,90), Wr = −0,23 à
Lk = 2/3 (Tw = +0,90) ou Wr = −1,69 à Lk = 1, contre R61, et ne serait qu'un signe autour de l'axe
de l'anneau (R74, R83), pas un spineur de SO(3). **Verdict** : EXCLU. Le doublet d'un faisceau porte
une charge de Berry continue, jamais exactement ½ par structure ; il n'est pas univalent ; s'il
l'était il irait à 1/3 sur la trame. Sa vraie fonction dans la base est l'étiquette de génération.
Les faisceaux ne sont pas le porteur du champ électronique ; **la base n'a plus de porteur
candidat pour un spineur à la vitesse de la lumière.**

**R109 — Le secteur hadronique en un seul calcul** (consolidation).
→ `hadron_sector.py`, 6/6, et le chapitre `HADRONS.md`. Toute la chaîne recalculée d'un bloc :
ℓ₁(9) = (2π/3)ƛ_e·3^{−2π} = 0,8128 fm → circuit de quark 254,2 MeV = (m_e/2)·3^{2π} → part statique
762,7 MeV (81,3 % de m_p) → anneau (trois lectures : 0,562 ; 0,587 ; 0,672 fm ; N = 910 et Δ = 1203
avec un seul rayon, −3,1 % et −2,3 %) → n − p (partie forte 2,474 MeV = (2α/3)·3^{2π}·m_e, réseau
2,52 ± 0,29 ; total 1,269 bouchon, 1,324 plaque, mesuré 1,293 ; part QED implicite −1,20 contre
−1,00 ± 0,16) → √σ = (3/(2√π))·3^{2π}·m_e = 430,3 MeV (réseau 420–440) → force nucléaire 2 MeV à
0,720 fm ; pion 2m_e/α (+0,34 %, identification) ; r_p à −3,3 % (ℓ₁) et −0,6 % (enveloppe),
coïncidences. **Sensibilités** : l'exposant dans sa fenêtre (6,2758–6,2926) déplace tout de moins
de 2 % ; le compte 9 pèse (8 : 364 MeV ; 10 : 1479 MeV) ; w à un facteur 2 : n − p de −12 à +9 % ;
le rayon de l'anneau (0,56–0,67 fm) est le seul nombre non fixé qui pèse sur m_p (938 → 910).
**Indépendance** : rien de l'électron n'entre sauf m_e via ƛ_e ; l'ancre est la longueur ℓ₁(9),
posée via 2π/3 et 3^{2π} sous la lecture champ (R104 G). **Statut** : un ensemble de rapports à
1–3 % avec deux entrées structurelles (9, 2π) et un nombre non fixé (le rayon de l'anneau) ;
la table des statuts, les entrées, les règles, les sensibilités et les tests qui tuent sont dans
`HADRONS.md`.

**Note de principe (26 septembre 2026, énoncé examiné, sans calcul).** Énoncé : une particule qui
interagit avec une autre en devient le référentiel et doit y laisser un état mesurable ; ce serait
la condition pour que l'univers existe, et la raison pour laquelle l'interférence disparaît dans
les fentes de Young. **Ce qui est juste et déjà établi** : quand l'électron
interagit avec un partenaire, l'état du partenaire garde la trace du chemin, et les franges
disparaissent dans la mesure exacte où ses deux états « chemin 1 » et « chemin 2 » sont
distinguables ; la visibilité est leur recouvrement, V = |⟨χ₁|χ₂⟩|, avec V² + D² ≤ 1 (Wootters–Zurek
1979 ; Englert 1996). C'est la décohérence : un seul partenaire qui emporte l'information suffit,
sans observateur ; le « référentiel » de l'énoncé est ce partenaire. **Ce que l'énoncé ne donne
pas** : la disparition des franges n'est pas le choix d'un résultat ; après l'interaction le
système est encore « chemin 1 ⊗ trace 1 + chemin 2 ⊗ trace 2 », et rien ne dit lequel des deux
termes devient réel. C'est le saut discret laissé non dérivé en R98 ; « interaction ⇒ état
mesurable » le pose, ne le produit pas. En faire la condition pour que l'univers existe est une
lecture relationnelle (Rovelli), cohérente, non calculable. **Ce que la base peut en faire** : rien de
propre ; la visibilité avec une interaction de la base (coup de Coulomb d'une charge sur une
sonde, Δp = 2Ke²/(bv), V = exp(−Δp²σ²/2ℏ²)) redonne le résultat standard sans nombre nouveau, et
l'électron de la base n'a de franges que sous la lecture champ (R104), où elles sont celles de la
mécanique quantique. Enregistré comme principe, pas comme étape : aucun calcul ne peut le tuer
ni le confirmer.

**R110 — Le 2/3 est-il propre à la trame cubique ou universel pour les réseaux d'impulsions ?**
→ `pulse_network_universality.py`, 3/3. Même méthode exacte qu'en R107 (premier ordre en q sur
le sous-espace propagateur E₁, énumération de toutes les sommes de composantes irréductibles,
copies mélangées sur CP¹), refaite pour trois jeux de directions, tous des orbites du groupe du
cube : les faces (6, la trame de Johns), les sommets (8, diagonales du cube, réseau cubique centré)
et les arêtes (12, diagonales de faces, réseau cubique à faces centrées). **Spineur d'hélicité
verrouillé** : vitesse isotrope maximale **1/3 exactement sur les trois jeux**. Ce n'est pas une
coïncidence, c'est une identité : sur un état d'hélicité +, σ·n̂ = 1, donc Σ_a σ_a(P₁N_aP₁) = 1 sur
j = ½ ; par Wigner–Eckart P₁N_aP₁ = λσ_a, d'où 3λ = 1, λ = 1/3 pour tout jeu de directions
isotrope, et donc aussi dans la limite continue de ce type de réseau. **Photon transverse** : 1/2 sur
les faces (le SCN, retrouvé) et sur les sommets, 1/√3 sur les arêtes : pas universel, mais toujours
au-dessus. **Scalaire** : 1/√3 partout. **Rapport spineur/photon ≤ 2/3 sur tout jeu** : un spineur
verrouillé à sa direction n'atteint jamais la vitesse du photon du même réseau. **Ce que cela dit** :
R106–R108 n'étaient pas un accident du cube ; c'est la structure « impulsion à sens unique +
étiquette qui la suit » qui plafonne le spineur à 1/3, quelle que soit la trame. **Ce que cela
pointe** : les modèles de réseau qui donnent Weyl, Dirac et Maxwell à la même vitesse existent et
ne sont pas des réseaux d'impulsions ; ce sont des automates à pièce, où le spineur décide du pas
au lieu de suivre une direction (Bialynicki-Birula 1994 ; D'Ariano–Perinotti 2014, automate de
Weyl unique sur le réseau cubique centré), et où **le photon est une paire de deux excitations de
Weyl** (de Broglie 1934). La base dit déjà que le DQD de spin 1 est fait de deux brins et que la
mère se brise en deux filles de spin ½ (R3–R4, R87) : même schéma. Le changement de fondation
n'est pas « une autre trame », c'est « un autre type de nœud », la pièce à la place du SCN.
**Verdict** : DÉRIVÉ (le 1/3 universel, l'identité et ses vérifications) ; EXCLU pour tout réseau
d'impulsions comme porteur de l'électron ; R111 candidat : l'automate de Weyl minimal sur les DQD,
et son photon-paire à la même vitesse.

**R111 — L'automate de Weyl minimal sur les DQD, et son photon-paire à la même vitesse.**
→ `weyl_automaton.py`, 5/5. L'automate de Bialynicki-Birula (1994) : un pas de temps = trois
déplacements successifs le long de x, y, z, chacun commandé par la composante du spineur sur
l'axe, W(k) = Π_i [cos k_i + iσ_i sin k_i] (pas 1, τ = 1). **(A) Weyl** : W unitaire ; le facteur d'un
axe, P₊S₊ + P₋S₋, a les phases propres ±k_z : c'est exactement la paire du télégraphiste sur une
ligne de cet axe (R104 A), la composante + avance, la − recule ; cône isotrope à petit k avec
v = 1,000002 pas/τ (extrapolé, anisotropie 4·10⁻⁶ sur 18 directions) ; l'isotropie n'est qu'au
premier ordre (18 % d'anisotropie à |k| = 0,5, ordre k³). **(B) Maxwell** (Riemann–Silberstein, trois
composantes) : le même automate avec les matrices de spin 1, W_M = Π_i [P₊e^{ik_i} + P₀ + P₋e^{−ik_i}] :
unitaire, un mode longitudinal à ω = 0 exactement (à retirer par div F = 0), deux modes transverses
à **v = 1,000000, la même vitesse que le spineur**. **(C) Le photon comme paire de Weyl** (de Broglie
1934 ; D'Ariano–Perinotti 2014) : le générateur de deux spineurs, (σ⊗1 + 1⊗σ)/2, restreint au
triplet symétrique, vérifie [S_x, S_y] = iS_z et S² = 2, c'est le spin 1 de (B) ; deux Weyl
parallèles de moment K/2 ont ω₁ + ω₂ = |K| à 10⁻³ : la paire va à la vitesse du spineur. **(D) Ce
que cela demande à la base** : la ligne DQD est déjà le facteur d'un axe ; le nœud doit être une
**pièce**, pas le SCN : une impulsion arrivant sur une ligne z est réexprimée dans la base des
mouvants de la ligne x (états propres de σ_x : Hadamard, amplitudes 1/√2) puis de la ligne y (états
propres de σ_y : Hadamard plus un **quart d'onde**, (1, ±i)/√2, entre les deux mouvants) ; le i qui
manquait en R105 B est ce quart d'onde. Trois familles de lignes, trois bases de mouvants liées par
l'algèbre de Pauli, un diviseur 1/√2 et un déphasage π/2 sur la famille y. **(E) Les prix** :
doublement (quatre coins de zone sur sept portent un cône linéaire à ω = π), isotropie au premier
ordre seulement ; connus, non résolus ici. **Verdict** : CONDITIONNEL. L'automate à pièce porte Weyl
et Maxwell à la même vitesse, et Maxwell y est la paire symétrique de deux Weyl, le schéma DQD =
deux brins et mère → deux filles (R3–R4, R87). Ce qui manque à la base n'est plus une trame, c'est
un nœud : le nœud-pièce, à dériver de ses axiomes ou à poser à la place du SCN. Rien n'est dérivé
ici des axiomes de V2.10 ; c'est une cible nommée, avec ses amplitudes.

**R112 — Le nœud-pièce contre les axiomes du DQD : se dérive-t-il de C1–C5 ?**
→ `coin_node_axioms.py`, 6/6. **Ce qu'est le nœud-pièce, en clair.** Au croisement de trois lignes,
le nœud de Johns (SCN) est un standard : une impulsion qui arrive par une ligne repart dans les six
directions avec des fractions fixes, sans changer de nature. Le nœud-pièce de l'automate de Weyl
(R111) fait autre chose : les deux impulsions qui arrivent par les deux bouts d'une ligne x forment
un couple (a₊, a₋) ; le nœud le réexprime dans la base de la ligne suivante et le renvoie en entier
sur elle : y reçoit (a₊ + a₋)/√2 d'un côté et (a₊ − a₋)/√2 de l'autre, avec un quart d'onde entre
les deux, puis y → z, puis z → x. En langage de lignes : un coupleur hybride 3 dB à 90° monté en
circulateur (x → y → z → x). **(A) Construction** : le nœud à 6 ports (trois lignes, deux côtés),
blocs V_yx, V_zy, V_xz, |V|² = 1/2 partout, déphasage 90° entre les deux sorties pour x → y et
y → z, 0 pour z → x ; unitaire. **(B) Dynamique de réseau** : cône de Weyl à 1/3 de la vitesse de
ligne (trois traversées par pas d'automate), anisotropie 10⁻⁶ ; le photon du même automate
(R111 B) y est à la même vitesse : c'est le point de la pièce. **(C) Contre les axiomes du
manuscrit** (section « Uniqueness theorem », C1–C5) : C4 énergie, S†S = 1 oui, mais S n'est pas
réel et **ne peut pas être rendu réel par des phases de référence par port** (résidu 1,22 sur huit
optimisations) : le quart d'onde est un déphasage physique au croisement, un élément réactif là où
A5/C3 n'en veulent aucun ; **réciprocité par nœud** : ‖S − Sᵀ‖ = 3,46, c'est un circulateur
(x → y → z → x, jamais l'inverse), impair sous T ; le cône reste symétrique au premier ordre
(v(q) − v(−q) = 5·10⁻⁴) et le spectre diffère à |q| = 0,25 de 0,008 (ordre q²) ; **C1** : le routage
n'est invariant que sous 12 rotations sur 24, le groupe tétraédrique T (les axes d'ordre 4
renversent l'ordre cyclique x → y → z), mais le miroir et l'inversion le laissent invariant :
**achiral, groupe T_h (pyritoédrique)**, pas de rotation de polarisation du vide, mais un vide qui
distingue x → y → z de x → z → y à chaque croisement, ce qu'aucun axiome ne fournit. **(D) Tentative
achirale par alternance** : deux sous-réseaux d'ordres opposés (parité de x + y + z) détruisent le
cône (v = 0,275, anisotropie 0,4) : une arrivée x routée vers y en A est routée de y vers x en B, la
suite n'utilise jamais z ; la symétrisation de Trotter inverse l'ordre après un cycle complet, ce
qu'un nœud fixe par site ne peut pas faire. **Verdict** : NON DÉRIVABLE de C1–C5. Trois axiomes à
changer, nommés : (1) C1, un nœud de symétrie T_h au lieu de O_h (un ordre cyclique des trois
lignes) ; (2) la réciprocité par nœud, un circulateur, élément impair sous T à chaque croisement,
dont la base n'a que la circulation à sens unique du fluide (R32, R53), exclue pour le vide par son
énergie (R57) ; (3) A5, un déphasage réactif d'un quart d'onde au croisement. Le quart d'onde de
R111 D est confirmé physique (non jaugeable) ; « chiral » en R111 E est corrigé en « pyritoédrique,
achiral ». C'est le point exact où la base et l'automate de Weyl se séparent : pas une trame, pas
un porteur, mais trois propriétés du croisement.

**R113 — Le rayon de l'anneau du nucléon : S = ℏ/2 sur la circulation collective le fixe-t-il ?**
→ `nucleon_ring_radius.py`, 5/5. Le seul nombre non fixé du secteur hadronique (R109) : le rayon R
de l'anneau qui porte le spin, 0,562 (masse + spin), 0,587 (μ_p) ou 0,672 fm (Δ − N), 3 % sur m_p.
**(A) L'identité.** Un quantum de circulation (E = πℏc/L) sur un chemin fermé de longueur L et
d'aire A porte S = (2A/L)(E/c) = 2πℏA/L² : c'est ℏ/2 si et seulement si le chemin est un cercle
(égalité isopérimétrique), **pour tout rayon** (vérifié à 10⁻¹¹ de 0,39 à 3 fm) ; tout autre chemin
porte moins (ellipse 0,42–0,50, carré 0,39, triangle 0,30, enveloppe des trois circuits 0,35, Y
bifilaire à l'échelle 9 : 0,13, ou 0,04 en sens alterné). S = ℏ/2 ne contient donc aucune
information sur R ; seule l'énergie ℏc/2R le fixe. **(B) La circulation collective.** L'impulsion
totale d'un écoulement fermé est nulle, donc son moment cinétique est le même autour de tout
point : les trois circuits de quark donnent S = ½ + ½ − ½ = ℏ/2 (nucléon) et 3ℏ/2 (Δ) **à tout
écartement** d des circuits (0 à 2R_c, écart 10⁻¹⁰). La condition demandée est satisfaite pour
toute géométrie : elle ne fixe rien. **(C) Le compte, en route.** Si les circuits de quark sont
des cercles (trois brins bout à bout, comme l'anneau de l'électron à l'échelle 3), chacun porte
ℏ/2 par (A) ; l'anneau séparé de R48/R72 est alors un quatrième circuit et le total n'est
demi-entier que si l'anneau porte un **nombre pair de quanta**. Les masses ne fixent que n/R :
la lecture de R48, (n_N, n_Δ) = (1, 3) à 0,672 fm, a un total entier ; les assignations
demi-entières sont (2, 4) à 0,672 fm (N = 1056, +12,6 %, Δ = 1350, +9,6 %), (2, 6) à **1,344 fm**
(N = 910, −3,1 %, Δ = 1203, −2,3 %, les nombres de R48 avec le rayon doublé, 1,6 r_p, hors du
proton, et 0,44 e en circulation pour μ_p), (4, 6) à +44 %. Les circuits « statiques » de R72
exigent A = 0 : aucun circuit fermé à sens unique de la base ne l'a (le Y bifilaire porte 0,13 ℏ,
non quantifié). **(D) L'énergie.** Quantum ℏc/2R et Coulomb de la charge circulante (1,0 MeV à
0,67 fm, coupure w₉/4) décroissent tous en 1/R : dE/dR < 0 sur [0,15 ; 3] fm pour n = 1, 2 ; le
quantum est lui-même le terme de tension ; aucun point stationnaire, aucun rayon d'équilibre.
**(E) La géométrie.** Les cercles que l'étoile offre (R_c/2, R_c, 2R_c/√3, √3R_c, 2R_c,
R_c(1 + 2/√3), ℓ₁(9), 2√3R_c) contre les trois lectures : seul √3R_c = 0,672 fm tombe sur Δ − N
(0,06 %, R49) et sur rien d'autre ; les trois lectures s'étalent sur 17,8 % (147 à 176 MeV), aucun
rayon unique ne les satisfait à mieux que ~9 %. **Verdict** : NON DÉRIVÉ ; S = ℏ/2 est une
IDENTITÉ (un quantum sur un cercle) qui ne fixe pas R, la circulation collective le donne à toute
géométrie, l'énergie n'a pas d'extremum ; √3R_c reste une COÏNCIDENCE (R49 confirmé). Point
nouveau, à trancher par l'auteur : le compte des quanta (C) rend la lecture (1, 3) de R48 et les
circuits « statiques » de R72 incompatibles avec des circuits de quark circulaires ; l'anneau
pair à 1,34 fm sort du proton. On s'arrête là, selon le critère posé.

**R114 — L'anneau à 1,34 fm : recalcul de μ_p.**
→ `ring_at_134.py`, 4/4. L'anneau est posé à R = 2√3 R_c = 1,344 fm, le rayon du compte pair
(R113 C : (n_N, n_Δ) = (2, 6), N = 910, Δ = 1203 MeV), et le moment est recalculé avec la règle de
la base (R25, R72) : la charge circulante tourne à c, μ = Q (R/ƛ_p) μ_N, partage de SU(6)
Q_p = (2/3)² + (2/3)² + (1/3)² = 1, Q_n = −2/3. **(A)** μ_p = 6,39 μ_N (mesuré 2,793, +129 %),
μ_n = −4,26 (mesuré −1,913, +123 %), μ(Δ⁺⁺) avec 2e = 12,8 μ_N (fourchette 3,7–7,5) ; le rapport
μ_p/μ_n = −3/2 ne voit pas R (2,7 %, inchangé). **(B)** Le moment ne fixe que le produit
Q R = μ_p ƛ_p = 0,587 fm·e, indépendant du nombre de quanta (la charge fait un tour par tour, à c) :
à 1,344 fm il faut Q_p = 0,437 e (R49 : 0,874 e à 0,672 ; R72 : 1,045 e à 0,562), Q_n = −0,299 e.
Aucune fraction de la base ne le donne (1, 2/3, 1/2, 4/9, 1/3, 2/9, 1/(2√α), √α) : la plus proche,
4/9, à 1,7 %, sans lecture. **(C) Le rayon de charge.** Un anneau portant les 0,437 e que μ_p exige
à 1,344 fm a ⟨r²⟩ = 0,790 fm², déjà plus que r_p² = 0,707 : r_p ≥ 0,889 fm (+5,7 %) même avec le
reste de la charge au centre, 0,979 fm (+16,5 %) avec le reste sur les circuits ; r_p est mesuré à
0,05 %. **Exclu.** Le même calcul à 0,672 fm avec 0,874 e donne 0,658 fm (−22 %) et à 0,587 fm
avec 1 e, 0,587 fm (−30 %) : l'image « charge circulante sur l'anneau » n'a jamais eu le rayon de
charge, qui était lu comme la taille de l'étoile (R43, R49), pas comme le rms de la charge. **(D)**
μ_p et r_p ensemble fixent (R, Q) = (0,994 fm, 0,591 e) (reste sur les circuits) ; à ce rayon N et
Δ − N demandent n_N = 1,77 et n_Δ − n_N = 2,96 quanta, non entiers ; le meilleur compte entier,
(2, 5), tient les quatre données à 2,4 % mais avec un total de spin entier (R113 C) ; le meilleur
compte pair, (2, 4), met Δ − N à 199 MeV (−32 %). Quatre nombres (R, Q, n_N, n_Δ) pour quatre
données : au mieux un ajustement, pas une prédiction. **Verdict** : EXCLU. À 1,34 fm la règle de
la base donne μ_p = 6,4 μ_N ; le moment ne fixe que Q R ; la charge qu'il exige dépasse à elle
seule le rayon du proton. Le compte pair (R113), μ_p et r_p sont incompatibles : l'anneau chargé
tournant à c n'est pas la lecture du moment du nucléon, à aucun rayon.

**R115 — Le moment du nucléon porté par les circuits de quark eux-mêmes, à R_c.**
→ `circuit_moments.py`, 4/4. R114 a fermé l'anneau chargé ; reste la seule autre structure chargée
du nucléon : les trois circuits de quark, cercles de rayon R_c = 0,388 fm portant chacun un quantum
à c (S = ℏ/2 chacun, R113 A), la charge du quark sur ses brins (R43). Le moment d'un circuit est
μ_q = q_q w_q (R_c/ƛ_p) μ_N, unité R_c/ƛ_p = 1,845 μ_N (R_c = ℏc/2E_q : toute l'énergie en
circulation, g = 1 ; g = 2 serait 2R_c). **(A) Sens classiques**, paire alignée, impair contre :
μ_p = 3,08 μ_N (+10 %), μ_n = −2,46 (+29 %), rapport −5/4 (−14 %) : la lecture « impair à
contre-sens à égalité » que R72 avait exclue, retrouvée. **(B) Poids de SU(6)** (4/3, −1/3) :
rapport −3/2 exact (il ne dépend que de w_impair/w_paire = −1/2), grandeur μ_p = 1,845 μ_N
(−34 %), μ_n = −1,23 (−36 %) ; la grandeur exigerait R = 0,587 fm = 1,51 R_c (le rayon de R25,
entre g = 1 et g = 2). **(C) La famille complète** μ_q ∝ q_q w_q avec 2w_paire + w_impair = 1
(spin ½), un seul paramètre : μ_p exact (w_paire = 0,92) donne le rapport à −1,28 (−12 %) ; le
rapport exact donne μ_p à −34 % ; le minimax est à 9,5 % sur les deux (w_paire = 0,85). Aucun
partage à spin ½ ne donne les deux à R_c. **(D) Coïncidence enregistrée et rejetée** :
(w_paire, w_impair) = (1, −½) donne μ_p = (3/2)(R_c/ƛ_p) = 2,768 μ_N (−0,9 %), μ_n = −1,845
(−3,5 %), rapport −3/2, mais la somme des poids vaut 3/2 : S_z = 3ℏ/4, pas un spin ½. **Verdict** :
NON. À R_c, les circuits donnent le rapport −3/2 avec les poids de SU(6) (règle posée, R72) mais
une grandeur 34 % trop faible, ou la grandeur avec des poids qui ne font pas un spin ½. Ce qui
porte le moment du nucléon reste OUVERT : ni un anneau chargé (R114), ni les circuits à R_c. Ce
qui tient du moment : le rapport μ_p/μ_n = −3/2 (2,7 %), identité des poids de SU(6) avec
μ_q ∝ q_q, et rien d'autre.

**R116 — L'exposant 2π de l'échelle peut-il sortir de l'adaptation à Z₀ ?** (énoncé examiné,
3 octobre 2026 : 2π serait la circonférence du cercle de rayon 1, et 9 le carré de n_électron ;
test proposé : la longueur de circuit adaptée à Z₀ pour n brins varie-t-elle comme (3/n)^{2π} ?)
→ `ladder_exponent_matching.py`, 4/4. **(A) Ce que les données fixent** : p(e, μ) = 6,2925,
p(e, τ) = 6,2758, fenêtre 0,27 %, 2π = 6,2832 dedans ; avec p = 2π exactement, m_μ/m_e sort à
−0,78 % et m_τ/m_e à +0,97 % (le 0,15 % porte sur p, pas sur les masses) ; n = 3, 7, 11 sont posés.
**(B) Brins en série** (la géométrie de la base : brins bout à bout) : n tronçons adaptés en chaîne
ont Z_in = Z₀ pour tout n et toute longueur (10⁻¹⁶) ; l'adaptation bifilaire fixe D/r = 2cosh π =
23,18 sans n ni longueur. L'adaptation ne contient pas n : elle ne peut pas produire ℓ₁(n) ∝ n^{−2π}.
**(C) Brins en parallèle** (faisceau de n brins sur un cercle, retour coaxial) : Z = (η/2π) ln(b/r_eq),
r_eq = (n r ρ^{n−1})^{1/n} ; adapté, b/r_eq = e^{2π} = 535,5 : le 2π y est un rapport de tailles, pas
un exposant de n ; la taille adaptée varie comme n^{p_eff} avec |p_eff| ≤ 1,1 (n = 3 à 11, ρ/r ≤ 100),
contre 6,28. **(D)** Les rapports adaptés de la base sont transverses : D/r = 2cosh π = e^π(1 + e^{−2π})
et (2cosh π)² = e^{2π} à 0,4 % **par identité** (1 + 2e^{−2π}), pas une coïncidence ; aucun rapport de
longueurs de la base ne vaut e^{2π} à 5 % (le plus proche, ƛ/ℓ₁(9), à −11 %). Le 2π de l'échelle est
numériquement celui du potentiel de ligne 2D, (λ/2πε) ln r, que la lecture examinée nomme ; un
mécanisme devrait produire ln(ℓ₁(3)/ℓ₁(n)) = 2π ln(n/3), c'est-à-dire une impédance η ln(n/3) entre
deux barreaux : la base n'en a pas. **Verdict** : NON DÉRIVÉ. L'adaptation à Z₀ fixe des rapports
transverses (π dans arccosh, 2π dans ln) et jamais une puissance du compte de brins ; l'exposant 2π
reste REPARAMÉTRÉ. Les deux lectures examinées sont enregistrées comme noms : 9 = 3 × 3 est
déjà le compte de la base (trois quarks, trois brins par fermion, le « 3 » étant posé) ; « 2π = tour
du cercle unité » est le 2π de Gauss en deux dimensions, juste tant qu'un calcul ne le fait pas
multiplier ln(n/3).

**R117 — Les deux meilleurs nombres du dépôt contre les déterminations de 2024–2026.** (veille des
publications, 4 octobre 2026)
→ `data_update_2026.py`, 4/4. Nouvelles références : Bulava, Knechtli, Koch, Morningstar, Peardon,
PLB 854 (2024) 138754, √σ = 445(3)(6) MeV à 2+1 saveurs extrapolé aux masses physiques (hamiltonien
modèle sur le spectre statique, avec brisure de corde) ; règle de somme dispersive pour les
polarisabilités isovectorielles, arXiv:2609.15154 (septembre 2026), (m_p − m_n)_QED = 0,71
(+0,03/−0,06) MeV ; Gasser–Leutwyler–Rusetsky, PLB 814 (2021) 136087, 0,58 ± 0,16 (Cottingham) ;
Walker-Loud–Carlson–Miller, PRL 108 (2012) 232301, 1,30 ± 0,47. **(A) √σ** : la base 430,3 est à
−2,2σ de 445 ± 6,7 ; le bord de la fenêtre de l'exposant (426,8–434,7) à −1,5σ : tension, pas
exclusion ; l'ancienne bande 420–440 (trempé et non trempé) n'est pas la même définition. **(B) Part
QED** : la base (1,20 bouchon, 1,15 sphère) est dans l'étalement des déterminations (0,58 à 1,30),
à +1,3σ du réseau BMW, mais à +3,9σ de GLR et +8,2σ de la règle de somme 2026 ; réseau et dispersif
se contredisent entre eux à 1,7σ. **(C) Partie QCD** impliquée (1,2933 + QED) : 2,29 ± 0,16 (BMW),
1,87 ± 0,16 (GLR), 2,59 ± 0,47 (WCM), 2,00 ± 0,06 (2026), et BMW direct 2,52 ± 0,29 : la formule
(2α/3)·3^{2π}·m_e c² = 2,474 est à −0,2σ de BMW direct, +1,1σ de BMW dérivé, +3,8σ de GLR, +7,8σ de
la règle de somme. Elle vit avec le réseau et meurt avec le dispersif ; le désaccord est entre eux.
**(D) Ce qui ne bouge pas** : le total de la base (1,27–1,32 MeV) ne dépend pas de la coupe ; la masse
du tau de Belle II (1777,09 ± 0,14) déplace p(e, τ) de 1e-4 ; r_p = 0,8409(4) fm inchangé (PRad-II en
analyse, données mars–juillet 2026) ; électron : g−2 de 2023, désaccord Rb/Cs sur α (5,5σ) non résolu.
**Verdict** : EN TENSION. Le critère de HADRONS §8 est précisé : une valeur réseau au point physique
de la partie QCD sous 2,2 MeV à ±0,1, ou une confirmation réseau du 0,71 dispersif, tue la formule
sans nombre libre ; une seconde détermination de √σ au point physique hors de 427–435 à plus de 3σ
tue l'autre. La liste d'auteurs de arXiv:2609.15154 est à compléter par l'auteur (accès bloqué
depuis la session).

**Note de principe (4 octobre 2026) — le canal d'intrication.** Hypothèse examinée, en trois
formes : (i) l'éther connaît les deux axes instantanément et permet une propagation
d'état au-delà de c ; (ii) un canal d'intrication naît au point d'intrication et relie les deux
particules ; (iii) une particule non intriquée qui perturbe le canal fait perdre l'intrication.
Pas de calcul ; ce qui suit est l'état des faits, à lire avec R92.
*Ce qui est compatible avec tout ce qui est mesuré* : (i), sous la forme de Bohm avec repère
privilégié (de Broglie 1927, Bohm 1952, Valentini). L'éther donne un sens à « instantané ». Trois
conditions imposées par l'expérience : rien de transporté (ni énergie ni information contrôlable,
non-signalement vérifié dans chaque test de Bell) ; strictement instantané, non seulement rapide
(> 10⁴ c mesuré en suivant la rotation terrestre, Salart 2008 ; toute vitesse finie permettrait de
signaler, Bancal 2012) ; invisible dans les probabilités (Born reproduit, donc rien de prédit en
plus hors d'équilibre). Le prix pour la base : un état intriqué est une fonction de deux positions
à la fois, pas un champ V(x, t) ; un milieu de lignes en 3D n'a pas de registre indexé par des
paires de positions. C'est le « hors des lignes » de R92 ; l'analogue classique le plus proche est
la pression d'un fluide incompressible, contrainte globale et non onde. Le manuscrit avait tenté un
canal plus rapide que c (v_sync = c₀Z₀/Z_min) et l'a retiré en V2.10.
*Ce qui exclut (ii) et (iii), un canal comme objet dans l'espace* : échange d'intrication (Pan 1998 ;
Hensen 2015 : les deux spins à 1,3 km ne se sont jamais rencontrés, chacun intriqué avec un photon,
les photons mesurés conjointement au milieu et détruits ; aucun point de création commun) ; choix
retardé (Ma 2012 : l'épissure de 2 et 3 est décidée après que 1 et 4 ont été absorbés et leurs
résultats écrits ; le « fil » ne change pas des nombres déjà écrits, il indique seulement quelles
lignes du cahier de 1 vont avec quelles lignes du cahier de 4) ; l'épissure dépend de la question
posée en C (conjointe ou séparée) et de son résultat (quatre états de Bell) ; aucune énergie par
longueur ni force (Micius 2017, 1200 km, la corde passe 28 km sous la croûte) ; aucune sensibilité à
ce qui traverse l'espace entre les deux (atmosphère, bâtiments, bobines de fibre manipulées), alors
qu'un seul atome diffusant sur la particule, ou le spin nucléaire voisin d'un électron NV, tue la
corrélation en millisecondes : la décohérence est locale à la particule, jamais au trajet. Un canal
qu'aucune particule ne peut perturber n'interagit avec rien et n'est pas détectable. Le « fil » des
diagrammes d'information quantique (ebit, lien d'intrication, répéteur) est une écriture comptable
des corrélations entre enregistrements, pas un conduit.
*Ce qui reste physique* : la contrainte fixée au point d'intrication (le total conservé), propriété
de la paire et non d'un chemin ; et le fait, inexpliqué, qu'elle tienne pour des axes choisis après
coup (−cos θ, |S| = 2√2 contre ≤ 2 pour toute liste de réponses pré-écrites, R92). Le principe
enregistré le 26 septembre (une particule qui interagit devient le référentiel de l'autre et
doit avoir un état mesurable) s'applique à la particule et coïncide avec la décohérence observée ;
appliqué au canal, il prédit une perte d'intrication par ce qui traverse l'espace, qui n'est pas
observée. Verdict : (i) possible, mais axiome de plus (un canal de contrainte, non une ligne) ;
(ii) et (iii) EXCLUS par les données existantes. Rien de la base n'est modifié.
*Suites (même jour).* Un canal sub-atomique, sous l'échelle du neutrino, ne répond qu'à la dernière
objection et pas au chiffre : le flux solaire (6,5 × 10¹⁰ ν/cm²/s) traverse géométriquement un canal
de 1 fm sur 1200 km ~10⁶ fois par seconde, ~10³ fois pendant la vie d'une paire, et S = 2,37 ± 0,09
tient ; il faudrait ignorer aussi les neutrinos, donc tout, et les quatre objections structurelles
restent. Un canal porté par le champ de Higgs est exclu par la portée : m_H = 125 GeV, λ = 1,6 ×
10⁻¹⁸ m, vitesse ≤ c, et le Higgs couple à tout ce qui a une masse. Un objet sans énergie, sans
vitesse, que rien ne perturbe, dont l'existence dépend de la mesure choisie, et indexé par deux
positions : ce sont les propriétés de la fonction d'onde, non d'une ligne de l'éther.

**Note de principe (5 octobre 2026) — la mesure comme intrication, et le choix d'interprétation.**
Énoncé examiné : par axiome, il n'y a de mesure que si l'appareil est intriqué avec ce qu'il mesure.
Pas de calcul ; état des faits.
*Ce n'est pas un axiome, c'est un théorème* de l'évolution de Schrödinger (von Neumann 1932) : une
mesure est une interaction qui met l'aiguille de l'appareil en corrélation avec la grandeur
mesurée ; appliquée à une superposition, elle produit nécessairement (↑, aiguille-↑) + (↓,
aiguille-↓), de l'intrication, et le degré d'intrication est la quantité d'information enregistrée.
Pas de corrélation, pas d'enregistrement, pas de mesure. Cas quantitatif : deux fentes avec
détecteur de passage, visibilité V et distinguabilité D des états du détecteur, V² + D² ≤ 1 (la
formule de la note du 26 septembre, vérifiée au laboratoire au pourcent). L'appareil devient le
« référentiel » parce qu'il est macroscopique : il s'intrique à son tour avec l'environnement (air,
lumière, support) en ~10⁻²⁰ s, les branches cessent d'interférer, et l'interaction elle-même
sélectionne la grandeur enregistrée (Zurek, einselection). Ce mécanisme est commun à toutes les
interprétations.
*Ce que le théorème de Bell laisse ouvert, et ne peut pas fermer* : le théorème (|S| ≤ 2 pour toute
réponse locale pré-déterminée) est établi ; sa violation par la nature l'est aussi (Freedman–Clauser
1972, Aspect 1982, 2015 à failles de localité et de détection fermées dans la même expérience,
Hensen/Giustina/Shalm, quasars 2018, Nobel 2022) ; GHZ (Pan 2000) donne la même conclusion sans
inégalité, à 85/15 pour un état de fidélité 85 %, ce que la théorie prédit, et par l'inégalité de
Mermin (≤ 2 contre 4) pour tenir compte du bruit. Les mesures à séparation spatiale (chaque mesure
bouclée avant qu'un signal de l'autre puisse arriver), ou chacune « première » dans son repère
(Zbinden–Gisin 2001), ou séparées d'heures, ou décidées après coup (Ma 2012), donnent la même
corrélation −cos θ : ce qui voyage a un ordre, la corrélation n'en a pas. Reste le choix de ce
qu'on abandonne, indécidable par l'expérience puisque les trois donnent les mêmes prédictions :
(a) la localité de l'état (Copenhague, Bohm : un registre indexé par des paires, « hors des lignes »,
R92) ; (b) l'unicité du résultat (Everett : la mesure n'est que l'intrication ci-dessus, les deux
termes existent, la corrélation n'apparaît qu'à la rencontre des enregistrements, à c au plus ;
localité intacte ; prix : toutes les branches réelles, et la règle de Born à dériver) ; (c) la
liberté des choix (superdéterminisme ; prix : plus aucune expérience ne teste rien).
*Pour la base* : le principe examiné (26 septembre et aujourd'hui) est la description correcte
du mécanisme de la mesure, et il est compatible avec (a) comme avec (b). La base doit dire laquelle
elle prend : (a) lui coûte un registre hors des lignes (R92) ; (b) ne lui coûte rien de plus que
l'évolution de ses lignes, à condition d'y dériver Born ; elle n'en a encore choisi aucune.

**R118 — Veille du 1er novembre 2026 : les critères du dépôt contre ce qui est sorti depuis R117.**
→ `veille_nov2026.py`, 4/4. **(A) m_n − m_p** : aucune nouvelle détermination réseau au point physique.
Références au 1er novembre : BMW 2015 (QED 1,00 ± 0,16, QCD direct 2,52 ± 0,29) ; ETMC 2022 (total
1,73 ± 0,69, N_f = 2+1+1, m_π 200–450 MeV ; une coupe QED 1,16 ± 0,25 / QCD 3,10 ± 0,59 d'après la thèse
de Romiti 2021 est citée par un moteur de recherche, **non vérifiée à la source**, accès bloqué depuis la
session ; si elle tient, la base en est à +0,2σ et −1,1σ) ; dispersif : GLR 2021 0,58 ± 0,16 ; Cao et
al., arXiv:2609.15154, v2 du 25 octobre 2026, 0,71 (+0,03/−0,06) (la liste d'auteurs varie selon les
sources, Cao–Dai ou Cao–Guo, à confirmer sur arXiv ; un second article du même groupe, arXiv:2610.34276,
donne α_E1 et β_M1 de p et n) ; WCM 2012 1,30 ± 0,47. Les écarts de R117 sont inchangés (BMW +1,3σ,
règle de somme +8,2σ). **(B) La coupe dépend du schéma** : Cao et al. l'écrivent (séparations dispersive et
réseau différentes). Seul le total est indépendant du schéma : base 1,269 (bouchon) / 1,324 (sphère) contre
1,29332 MeV, −1,9 % / +2,4 %. Le « 8σ » de R117 se lit « dans le schéma dispersif » ; le test dur est le
total, à 2–3 %. **(C) √σ** : aucune nouvelle détermination des niveaux au point physique ; 445 ± 7 contre
430 : 2,2σ inchangé. Cea et al. 2026 (arXiv:2607.07143, tube de flux à masses physiques) : brisure de corde
entre 0,96 et 1,16 fm ; la base n'a pas de brisure dans ses règles, donnée enregistrée sans lecture.
**(D) Le reste** : r_p = 0,8409(4) fm, PRad-II a fini sa prise de données (juillet 2026), analyse en cours ;
α : Rb/Cs à 5,5σ non résolu ; τ : 1777,09 ± 0,14 (2023) reste la meilleure, nouvelle mesure Belle II en
cours, fenêtre de l'exposant inchangée ; KATRIN : 0,45 eV officiel, ~0,3 eV attendu de l'analyse complète ;
Lorentz : nouvelles limites GRB (PRD, février 2026), rien sur l'électron. **Verdict** : RIEN NE BOUGE ;
statuts de R117 maintenus ; une nuance (schéma) et une bibliographie complétée.

**Note de principe (1er novembre 2026) — naissance corrélée, décohérence, annihilation, énergie
sombre.** Postulats examinés, en cinq énoncés ; pas de calcul ; état des faits et
formulation retenue pour chacun.
*(1) Toute particule naîtrait intriquée.* RETENU. Une particule n'apparaît
jamais seule : une paire créée partage les conservations (charge, impulsion, spin) ; un photon émis est
intriqué avec l'émetteur ; les paires de Hawking sortent du vide à deux. C'est le principe de
purification (toute incertitude sur un système est une corrélation avec un autre, Chiribella–D'Ariano–
Perinotti 2011) sous sa forme physique.
*(2) Une paire ayant perdu toute intrication retournerait au vide, à énergie non nulle.* RENVERSÉ.
Perdre son intrication (décohérence) rend une particule classique, pas inexistante : masse, charge,
énergie restent. Un état sans aucune corrélation est soit un état pur isolé (cohérence maximale, le
photon stocké de Haroche, compté sans destruction après 0,1 s), soit impossible : dans un univers
unitaire les corrélations se déplacent et ne s'effacent pas (non-dissimulation, Braunstein–Pati 2007,
vérifié par RMN 2011 ; l'effacement total proposé pour les trous noirs, Hawking 1976, est rejeté par le
consensus actuel, courbe de Page 2019). Le vide est l'état le plus intriqué (loi d'aire) ; désintriquer
deux régions coûte une énergie énorme, l'état sans intrication est le plus loin du vide. Le retour au
vide est un troisième processus, l'annihilation.
*(3) La décohérence totale serait l'annihilation de deux particules primaires, l'énergie retournant au vide.*
Faits : e⁺e⁻ → deux photons de 511 keV réels (PET) ; désintégration invisible du positronium
< 4 × 10⁻⁷ (Badertscher et al. 2007) ; l'annihilation est unitaire et transfère la cohérence aux photons
(para-positronium → polarisations perpendiculaires, intriquées ; Wu–Shaknov 1950, Bohm–Aharonov 1957).
Premier verdict (1er novembre) : exclu par l'expérience. **Objection examinée (2 novembre)** : l'inventaire
des intrications n'est pas connu ; le positronium du laboratoire n'est jamais une paire
totalement décorrélée (il est corrélé à l'appareil, au laboratoire, à son histoire), donc les tests
existants ne portent pas sur la condition posée. Objection reçue : la borne de 4 × 10⁻⁷ exclut le retour
au vide pour des paires **ordinaires**, pas pour la paire **totalement décorrélée** que l'énoncé exige.
**Statut révisé : NON TESTABLE tel qu'énoncé.** La prémisse (décorrélation totale) n'est ni
certifiable (on ne peut pas prouver l'absence de toute trace ailleurs) ni, en théorie unitaire,
atteignable (point 2 : les corrélations se déplacent, ne s'effacent pas) ; un énoncé conditionnel dont
la condition ne se réalise jamais et ne se vérifie jamais ne prédit rien et ne peut être ni confirmé ni
exclu. Ce qui le rendrait testable : un critère opérationnel de « décorrélation totale » (par exemple une
pureté de l'état réduit de la paire supérieure à 1 − ε, les états les plus purs que la physique prépare,
ions refroidis à 99,9 %, photons de cavité, étant déjà disponibles), et alors la borne du positronium
s'applique dès que ε est fini. Formulation retenue pour les paires ordinaires, inchangée : *l'annihilation
rend l'énergie d'une paire aux ondes propagatives du milieu, en entier et en les intriquant ; le fond du
milieu n'en reçoit rien* (R87 à l'envers).
*(4) Ce qui s'annihile serait l'état, non la charge.* Deux impulsions +V et −V qui se croisent sur une ligne :
la tension s'annule dans le recouvrement, le courant double, l'énergie ½CV² + ½LI² est intacte, les
impulsions ressortent. Version quantique : Hong–Ou–Mandel 1987, l'amplitude « un photon par sortie »
est annihilée, les deux photons sortent ensemble, norme 1. Une composante d'état peut s'annihiler par
interférence ; elle est toujours compensée ailleurs (unitarité, positivité de l'énergie). Un état qui
disparaîtrait avec son énergie sans quantum à la sortie est interdit (norme ; kaons, CPLEAR).
*(5) La perte de corrélation viendrait d'une décohérence de mesure, par interaction.* RETENU, avec
trois clauses : l'interaction doit **enregistrer** (état du tiers distinguable ; V² + D² ≤ 1 ; une
interaction sans trace ne coûte rien, miroir, effaceur) ; l'échange est obligatoire (monogamie,
Coffman–Kundu–Wootters 2000 : ce que le tiers apprend est retiré de la corrélation A–B) ; rien ne se
perd au total (la corrélation A–B devient A–E et B–E ; réversible tant que la trace l'est : écho de spin,
séquences de découplage qui prolongent l'intrication des spins NV). Formulation retenue : *une
corrélation entre deux systèmes ne se perd que par l'enregistrement d'un tiers, à hauteur de ce qu'il
enregistre, et elle lui est transférée, non détruite.*
*(6) L'énergie sombre serait la réserve de toutes les décohérences.* EXCLU. L'énergie
sombre (5 × 10⁻¹⁰ J/m³) est lisse (ne s'agglutine pas), constante (w = −1,03 ± 0,03 ; indice DESI 2025
vers un affaiblissement) et à pression négative ; un réservoir de décohérences serait grumeleux comme
la matière, croissant, et la décohérence déplace de l'information à énergie constante ; tout le
rayonnement jamais émis par la matière (fond diffus + étoiles, 5 × 10⁻¹⁴ J/m³) est 10⁴ fois trop petit
et à pression positive. Cousine sérieuse : l'intrication du **vide** à l'horizon cosmique (~10¹²² bits
contre ρ_Λ ~ 10⁻¹²² en unités de Planck ; énergie sombre holographique, Li 2004 ; Verlinde 2016), tests
mitigés, sans accumulation.
*Pour la base* : (1) et (5) sont compatibles avec ses lignes et avec R87, (3) l'est pour les paires
ordinaires ; (2), (4) et (6) ne la touchent pas ; rien n'est modifié. Les énoncés (1) et (5) sont les deux que la base devrait poser
explicitement si elle adopte l'axiome A3 de la note du 9 octobre.

**R119 — Veille du 21 novembre 2026 : les critères du dépôt contre ce qui est sorti depuis R118.**
Script `veille_21nov2026.py`, 5/5. Sources lues par résumés de moteur de recherche (arxiv.org,
pos.sissa.it, indico.* hors de la politique réseau de la session) ; chaque valeur porte son statut :
« vérifiée » ou « citée, non vérifiée à la source ».
*A. √σ.* La base donne 430,3 MeV, soit σ = 0,185 GeV² : c'est la tension de corde phénoménologique
(pente de Regge α′ = 0,88 GeV⁻² → 0,181 GeV² ; Cornell 0,183 ; bande 0,18–0,19 GeV² = 424–436 MeV). Le
réseau à quarks dynamiques donne plus : 445(3)(6) MeV (Bulava et al. 2024, 2+1, point physique,
vérifiée, −2,2σ) ; 458(7) préliminaire (extrapolation linéaire au point physique, exposé Knechtli, DESY,
date non vérifiée, −4,0σ) ; 467(7) et 481(7) (TUMQCD 2+1+1, arXiv:2206.03156, PRD 107, 074503 (2023),
valeurs en MeV citées par le même exposé, non vérifiées à la source — l'abstract vérifié dit seulement
que r₀√σ concorde avec 2+1 ; −5,2σ et −7,2σ). Le σ du réseau est une quantité de fenêtre d'ajustement,
la corde se brisant vers 1,1 fm (Cea et al. 2026). Lecture : « au centre de 420–440 » (R39, R117)
décrivait la bande phénoménologique, pas le réseau ; **la base est sous toutes les déterminations
réseau à quarks dynamiques**. La formule doit dire quelle tension elle vise avant qu'un critère à 3σ
s'applique.
*B. Non-linéarité du vide.* Première borne de laboratoire par champ sombre pompe-sonde : European XFEL,
instrument HED + laser ReLaX, 2751 collisions, énergie c.m. 116 eV, aucun excès, section efficace
lumière-lumière < 7·10⁴ × QED à 95 % (arXiv:2610.39867, octobre 2026 ; lettre arXiv:2611.04531,
novembre 2026), dix ordres de grandeur mieux que les limites expérimentales antérieures, sensibilité
QED non atteinte. Pour une interaction quartique effective la section efficace est le carré du
coefficient : tout coefficient non QED à 116 eV est < √(7·10⁴) = 265 × Euler–Heisenberg. En échelle de
densité d'énergie, pour une lecture Z(u) = Z₀(1 + u/u_s) (premier terme quartique en 1/u_s) :
u_s > u_EH/265 avec u_EH = 45 m_e⁴c⁵/(8α²ℏ³) = 1,5·10²⁹ J/m³, soit **u_s > 5,7·10²⁶ J/m³ = 1,2·10³ u₀**
(u₀ = hc/ℓ₁⁴ = 4,6·10²³ J/m³, manuscrit ; 84 × la compression critique 14,5 u₀). Ordre de grandeur : la
structure de Lorentz de Z(u) n'est pas celle d'Euler–Heisenberg. Le canal BIREF du manuscrit et le
test décisif de la reconstruction (note du 20 novembre) ont un premier nombre.
*C. Lorentz.* LHAASO, GRB 221009A, v3 (février 2026) : E_QG,1 > 10 E_Pl ; E_QG,2 > 6·10⁻⁸ E_Pl =
7,3·10¹¹ GeV. La dispersion du réseau (manuscrit, section Lorentz) équivaut à E_QG,2 = 0,69 MeV :
écart 10¹⁵. La lecture « onde collective » de la coupure de Brillouin est exclue ; la lecture
« soliton N = 1 » n'a pas de dispersion calculée (revue du 19 novembre, §3.1).
*D. Falsificateurs gravitationnels.* PBH : LHAASO tout-ciel (arXiv:2505.24586, 2025), aucun sursaut,
taux local < 181 pc⁻³ an⁻¹ (99 %, 20 s) ; HAWC < 3400 ; Fermi-LAT < 7,2·10³ : exposition maintenue,
rien d'établi. GWTC-5.0, tests de la RG (arXiv:2607.19293, 22 juillet 2026, 72 événements O4b) : rien
au-delà de la RG, pas de polarisation supplémentaire (mode respiratoire : cohérent), restes cohérents
avec Kerr (GW250114, SNR 76,9) ; échos : recherche dédiée dans GWTC-4.0 seulement, aucun. LRD : aucune
nouvelle masse dynamique ; Liu et al. (ApJL, octobre 2026) : modèles d'écoulement supercritique
exigeant 10⁵–10⁷ M☉, un modèle, pas une mesure ; canal toujours défavorisé.
*E. Le reste.* r_p : énigme résolue vers le petit rayon (hydrogène 2S–6P, Nature, 11 février 2026 ;
revue avril 2026) ; 0,8409 fm demeure, base ℓ₁(9) = 0,8128 fm (−3,3 %) ; PRad-II : données terminées en
juin 2026, analyse en cours. m_n − m_p : aucune nouvelle valeur réseau ; PDG 2026 : ~1 MeV (QED) contre
~2,5 MeV (QCD), la base 1,20 / 2,47 est dans ce schéma, BMW +1,3σ inchangé. α : Rb/Cs non résolu
(Aliberti et al., Phys. Rep. 1143 (2025)). τ : 1777,09 ± 0,14 (2023). KATRIN : 0,45 eV (2025 ; bilan
janvier 2026, arXiv:2601.01672). Fenêtre de l'exposant inchangée.
**Verdict : deux choses bougent.** (1) √σ : la tension n'est pas un 2,2σ isolé ; la base égale la bande
phénoménologique et se trouve sous toute la bande réseau à quarks dynamiques ; statut CONDITIONNEL, EN
TENSION maintenu, avec la clause nouvelle que la formule doit nommer la tension qu'elle vise.
(2) Première borne expérimentale sur un excès de non-linéarité du vide à basse énergie : u_s > 10³ u₀
pour toute lecture Z(u) ; à verser au cahier des charges de la reconstruction avant son étape 1. Le
reste ne bouge aucun critère.

**R120 — La corde de Nambu–Goto avec la tension de la base : pente de Regge, tours N/Δ, identités.**
Énoncé examiné (21 novembre 2026) : importer la « vieille » corde hadronique (énergie = tension × longueur,
extrémités à c) avec la tension de la base, σ = πℏc/ℓ₁(9)² (√σ = 430,3 MeV, σ = 0,185 GeV²), et voir ce qu'elle
impose. Script `nambu_goto_regge.py`, 5/5.
*A. Identité.* La corde ouverte tournante a M = πσR et J = πσR²/2, donc J = α′M² avec α′ = 1/(2πσ). À J = ½ :
M = √(πσ) = πℏc/ℓ₁(9) = 3E_q = 762,70 MeV, la part statique de la base (trois circuits de quark). C'est une
identité de définitions (σ = πℏc/ℓ₁²) : **la règle 1, « un quantum πℏc par circuit », est la corde de Nambu–Goto
à J = ½**. L'énergie d'anneau de la lecture « masse + spin » (R72 : 938 − 763 = 176 MeV) est l'ordonnée de Regge
du nucléon, α₀(N) = ½ − α′M_N² = −0,26, dans une autre notation ; pour le Δ, α₀ = +0,19 et la masse classique
√(3πσ) = 1321 MeV (+7 %).
*B. Pente.* α′_base = 0,859 GeV⁻². Ajustements J(M²) sur les tables (PDG 2024) : ρ–a₂–ρ₃ 0,888 (−3,3 %) ; avec
a₄(1970) 0,915 (−6 %) ; N(939)–N(1685)–N(2250) 0,955 (−10 %) ; Δ(1232)–Δ(1930)–Δ(2420) 0,922 (−7 %). La fenêtre
de l'exposant [6,2758 ; 6,2926] déplace α′ entre 0,842 et 0,874 : toutes les pentes mesurées sont au-dessus.
Même sens que R117/R119 (√σ sous le réseau) : la tension de la base est basse de 3 à 10 % en α′, et c'est le
compte 9 qui la fixe, pas l'exposant.
*C. Tours.* Avec α′_base et l'état le plus bas de chaque trajectoire : a₂ 1328 (+0,8 %), ρ₃ 1711 (+1,3 %),
a₄ 2023 (+2,8 %) ; N 5/2 1791 (+6,3 %), N 9/2 2352 (+4,6 %) ; Δ 7/2 1961 (+1,6 %), Δ 11/2 2484 (+2,7 %).
*D. Boucle fermée.* E(R) = 2πσR + κℏc/R a un minimum (R113 n'en avait aucun sans tension) : R* = √(κℏc/2πσ),
E* = 2√(2πσκℏc). Demi-quantum de la base (κ = ½) : R* = 0,129 fm, E* = 2√(πσ) = 1525 MeV = deux fois la part
statique (identité) ; quantum entier : 0,183 fm, 2157 MeV. Un état neutre vers 1,5 GeV, enregistré, non revendiqué
(glueball 0⁺⁺ du réseau ~1,7 GeV). **Acquis pour la reconstruction** : E = tension × longueur + quantum/R est le
fonctionnel minimal de l'étape 1, et la tension est l'échelle d'entrée.
*E. Lüscher.* Premier terme quantique de la corde en D = 4 : −πℏc/(12r) = −63,6 MeV à r = ℓ₁(9) (−8,3 %) ; la
part statique quantique est 699 MeV, hors des 770–813 MeV que μ_p exige (`HADRONS.md`, ligne « part statique »).
La base ne contient pas ce terme, et il va dans le mauvais sens pour le nucléon.
**Verdict : CONDITIONNEL et EN TENSION** pour la pente (σ de la base, par le compte 9) ; **IDENTITÉ** pour la part
statique et pour l'anneau ; acquis méthodologique pour la reconstruction (la tension fixe un rayon). Pas de
découverte : la base avait déjà la tension de Regge–Cornell ; R120 montre que sa règle posée est cette corde à
J = ½, et que la « grande » théorie des cordes n'a rien à y ajouter (note du 21 novembre : dix dimensions sans
action, aucune prédiction).

**R121 — Le coût d'un déplacement pris comme l'énergie d'une masse : les 3 + 3 dimensions de stockage comme oscillateurs LC.**
Énoncé examiné (21 novembre 2026) : dans une CD à dix dimensions (trois dimensions « massiques », trois de stockage
capacitif, trois de stockage inductif, un temps), le coût d'un déplacement dans une direction est une énergie, comme
pour une masse. Script `internal_lc_oscillator.py`, 4/4.
Pris au mot, l'énoncé donne une action : chaque direction porte ½ (inertie) × (vitesse)². Direction « inductive » :
coordonnée q, inertie L, coût ½Lq̇² = ½LI² ; direction « capacitive » : coût q²/2C. Or ½LI² et q²/2C sont l'énergie
cinétique et l'énergie potentielle de la **même** coordonnée (I = q̇ ; identité de Legendre vérifiée ; la lecture
duale en flux échange les rôles) : **les 3 + 3 dimensions sont trois oscillateurs LC internes**, de fréquence 1/√(LC),
pas six dimensions. Les nombres du dossier sont cohérents : I_e = ec/2πƛ_e = 19,8 A, ½L_eI_e² = 2,19 keV et
ℏ/√(L_eC_e) = 101 keV (CONSTRAINTS §1b) donnent L_e = 1,79·10⁻¹⁸ H, C_e = 2,37·10⁻²³ F, Z_e = 275 Ω = 0,73 Z₀.
*Masse comme énergie interne.* Point zéro de trois oscillateurs : 152 keV = 0,30 m_e ; m_e = (n + 3/2)ℏω donne
n = 3,56, (n + ½)ℏω donne 4,56 : aucun niveau ; sans point zéro, m_e/ℏω = 5,06 (« cinq quanta à 1 % », coïncidence
entre nombres calibrés sur l'électron lui-même, non revendiquée). *Niveaux excités* m_e + nℏω = 612, 713, 814 keV :
EXCLU (leptons excités > 100 GeV au LEP ; G_E = 1 à 10⁻³ fm, R100 ; g − 2 à 10⁻¹²) ; l'oscillateur doit être gelé
dans son fondamental. *Fondamental gelé* : toute la masse au point zéro exige ω = 2m_ec²/ℏ = 1,55·10²¹ rad/s, la
fréquence du Zitterbewegung (R103–R104, identité), et à Z_e fixé L = 1,77·10⁻¹⁹ H, C = 2,34·10⁻²⁴ F, dix fois sous les
L_e, C_e du modèle.
**Verdict : RÉDUCTION** (six dimensions de stockage → trois oscillateurs), **IDENTITÉ** (fondamental = Zitterbewegung, à
L et C réajustés), **EXCLU** (niveaux). Le « 10 = 3 + 3 + 3 + 1 » se réduit au point matériel avec un oscillateur
interne gelé : un seul nombre, la masse, réglé par L et C, rien d'autre d'observable. La « grande » théorie des
cordes n'y est pas (note du 21 novembre : dix dimensions sans action ne prédisent rien ; le nombre 10 y vient de
l'annulation d'anomalie avec fermions sur la corde, les six de trop enroulées sous 10⁻¹⁹ m).

**R122 — Étape 1 de la reconstruction : l'auto-piégeage saturable (`matter/rebuild/step1_saturable_selftrapping.py`, 5/5).**
Idée de base (20–21 novembre 2026) : l'énergie monte l'impédance Z là où elle est ; les ondes se courbent vers
l'énergie ; avec assez de quanta au même endroit la bosse se referme (confinement) ; les états mal fermés fuient
(particules éphémères) ; deux quanta ne suffisent pas. Écrite sans la base : milieu de Kerr saturable,
Z(u) = Z₀(1 + (u/u_s)/(1 + u/u_sat)) ; l'enveloppe d'une porteuse (k, ω₀ = c₀k) obéit à l'équation de Schrödinger
non linéaire saturable ; unités : longueur 1/k, amplitude f² = u/u_s, x_s = u_sat/u_s.
*A. Contrôles.* 1D cubique : Ñ = 4√μ, pas de seuil. 2D cubique : Townes, f(0) = 2,2063, Ñ_c = 11,701 (réf. 11,70).
3D cubique : Ñ√μ = 18,90, décroissant : aucun lump stable (effondrement, Derrick).
*B. Le seuil.* 3D saturable : Ñ(μ) a un minimum et une branche stable au-dessus ; loi d'échelle exacte
**Ñ_min = 158 x_s^{−1/2}** à μ/x_s = 0,049 (288, 158, 91, 50 pour x_s = 0,3 ; 1 ; 3 ; 10). En quanta :
N_q = Ñ (E_s/E_c)⁴, E_c = ℏω₀, E_s = (u_s (ℏc)³)^{1/4} ; que deux quanta ne suffisent pas, c'est ce seuil.
*C. Les échelles.* E_s(u₀ = hc/ℓ₁⁴ = 4,6·10²³ J/m³) = 0,39 MeV ; E_s(borne HIBEF, R119 : 5,7·10²⁶) = 2,3 MeV ;
E_s(Schwinger, 7,7·10²⁴) = 0,78 MeV ; E_s(Euler–Heisenberg, 1,5·10²⁹) = 9,2 MeV ; E_s(sac MIT, 9,2·10³³) = 145 MeV.
*D. La loi de masse au seuil* : M c² = Ñ_min^{1/4} E_s N_q^{3/4} (x_s = 1 : 3,54 E_s N_q^{3/4}) — la loi du sac
(M ∝ B^{1/4} N^{3/4}). Lump classique de 10 quanta à la borne HIBEF : 46 MeV = 90 m_e. L'électron comme lump d'un
quantum : E_s = 0,14 MeV, u_s = 9·10²¹ J/m³, 6·10⁴ fois sous la borne : **EXCLU**. Nucléon de trois quanta :
E_s = 116 MeV (sac : 145–235), u_s = 4·10³³ J/m³ = 8·10⁹ u₀ : l'échelle du substrat n'entre pas.
*E. Le vrai vide.* u_s(HIBEF)/u_Schwinger = 73 : toute non-linéarité assez forte pour piéger agit là où le vide
réel crée des paires ; la saturation du vide QED est la création de paires, l'électron lui-même. Un lump de quanta
sans masse libres de sortir est métastable (oscillon) ; la stabilité exige une charge conservée (boucle fermée,
R120) ou un extérieur interdit (confinement, sac).
**Verdict : le mécanisme est juste** (seuil, lumps stables, loi de masse du sac : la dynamique que la revue
demandait) ; **EXCLU comme origine de l'électron** (HIBEF + Schwinger) ; **CONDITIONNEL** pour les hadrons, à une
échelle E_s ≈ 120–200 MeV posée, sans lien avec ℓ₁ (c'est le modèle du sac). L'étape 1 ne donne pas d'objet
nouveau ; elle fixe ce que l'objet doit avoir. Cahier des charges et décision proposée : `matter/rebuild/SPEC.md`.

**Décision de principe (21 novembre 2026) : adoption de l'axiome d'amplitudes.**
L'axiome A3 est adopté. C'est celui de la note du 9 octobre (`matter/notes/2026-10-09-tout-est-onde.md`,
A3 : à chaque configuration classique du milieu est associée une amplitude complexe ; l'état est la superposition
des configurations ; évolution linéaire ; probabilité = module carré). Dans la numérotation du manuscrit, qui a
déjà un A3 (quantification de la charge), il sera **A9**. Portée : la CD cesse d'être une tentative de reconstruire
les particules comme objets classiques du milieu (revue du 19 novembre, §5 ; `matter/rebuild/SPEC.md` §5, voie (b))
et devient une ontologie pour les champs quantiques : les particules sont les quanta des champs du milieu et la
question du programme est ce que le milieu ajoute à la théorie quantique des champs. Les notes des 4–5
octobre et du 1er novembre (intrication sans canal, mesure comme intrication, naissance intriquée, décohérence
comme transfert) deviennent des conséquences du cadre. Première confrontation : R123 ; programme : `matter/rebuild/A3.md`.

**R123 — Adoption de l'axiome d'amplitudes : les conséquences immédiates et ce que les données en disent.**
Script `a3_adoption_consequences.py`, 4/4. Sous A3 le milieu ajoute trois choses à la théorie des champs, et
chacune a déjà sa borne.
*A. Une coupure.* Le photon est le quantum de l'onde collective du réseau et porte sa dispersion : trame cubique à
pas ℓ, ω = (2c/ℓ) sin(kℓ/2) = ck(1 − k²ℓ²/24 + …), soit E² = p²c²(1 − (E/E_QG,2)²) avec E_QG,2 = √12 ℏc/ℓ. Pour
ℓ = ℓ₁ : E_QG,2 = 0,85 MeV (manuscrit : 0,69 par sa convention). LHAASO, GRB 221009A (février 2026) :
E_QG,2 > 6·10⁻⁸ E_Pl = 7,3·10¹¹ GeV ; écart 8,7·10¹⁴. Le pas d'un réseau porteur des photons doit être
**ℓ < 9·10⁻²⁸ m = 10⁻¹⁵ ℓ₁**. La sortie du manuscrit (« photon = soliton N = 1 hors du réseau ») n'existe plus sous
A3 : **ℓ₁ ne peut pas être le pas du milieu.**
*B. Un spineur.* L'électron est le quantum d'un champ de spin ½ du milieu. Sur la trame cubique de la base, toute
excitation de spin ½ verrouillée en hélicité va à 1/3 de la vitesse de lien contre 1/2 pour le photon (R106–R107,
identité universelle R110) : v_e/c = 2/3, exclu à 10⁻¹¹. Le réseau qui porte Weyl et Maxwell à une vitesse
(automate de Weyl, R111) exige un nœud non réciproque T_h avec un quart d'onde physique (R112), hors de C1–C5 et
contre A5 : **adopter A3 oblige à remplacer le nœud et A5.**
*C. Une énergie de point zéro.* ρ_zp ≈ π²ℏc/(8ℓ⁴) (deux polarisations, dispersion linéaire jusqu'au bord de zone) :
pour ℓ₁, 9·10²² J/m³ contre ρ_Λ = 5,3·10⁻¹⁰ J/m³, rapport 1,7·10³² : **A8 (énergie native non gravitante) devient
obligatoire**, et c'est le problème de la constante cosmologique sous un autre nom.
*D. Ce qu'A3 donne sans le milieu* : superposition, intrication sans canal (CHSH 2√2 > 2, conforme aux notes),
règle de Born (dans l'axiome, ou Gleason). *Ce que le milieu doit encore fournir* : un repère privilégié dont
α₁, α₂ ne sont pas calculés (problème ouvert n° 6 du manuscrit, désormais le premier calcul) ; un champ de spin ½
(B) ; la raison pour laquelle le point zéro ne gravite pas (C).
**Verdict : A3 ADOPTÉ (décision). Le milieu quantifié tel qu'écrit — trame cubique à ℓ₁ — est EXCLU comme support
des photons (A) et de l'électron (B)** ; ℓ₁ survit comme longueur de Compton de l'électron (2πƛ_e/3, propriété du
quantum), pas comme pas du milieu. Ce qui reste de la CD sous A3 : ses rapports (secteur hadronique, inchangé),
ses états limites gravitationnels (inchangés), et un programme : un pas < 10⁻²⁷ m, un nœud qui porte un spineur,
des α₁, α₂ à calculer (`matter/rebuild/A3.md`).

**R124 — Les paramètres de repère privilégié α₁, α₂, α₃ du secteur scalaire : le premier calcul du programme sous A3.**
Problème ouvert n° 6 du manuscrit (« une computation post-newtonienne complète avec le repère du substrat en mouvement
par rapport au système, qui seule établirait α₁ et α₂, n'a pas été faite »). Script `matter/rebuild/alpha12_preferred_frame.py`
(SymPy), 5/5.
*Le modèle.* Secteur scalaire contraint (elliptique), représentant isotrope auquel la matière se couple :
ds² = −e^{−χ}dt² + e^{χ}dx², χ = 2U, c₀ = 1, U le potentiel newtonien instantané dans le repère du substrat S ; aucun
g₀ᵢ, un scalaire n'ayant pas de potentiel vecteur. Pour une masse m à la vitesse v, deux lectures du potentiel
coexistent dans le manuscrit : (i) elliptique, U = Gm/|x − vt| (instantané, non contracté, section « static use ») ;
(ii) ellipsoïde de Heaviside, U = Gm/√(γ²(x − vt)² + y² + z²) (contracté, section Lorentz).
*Méthode.* Deux lectures PPN indépendantes (Will). Dans S : pour une masse en mouvement V_i = v_iU, W_i = vʲU_ij,
Φ₁ = v²U ; g₀ᵢ = −½(4γ + 3 + α₁ − α₂)V_i − ½(1 + α₂)W_i, dont la somme des coefficients est invariante de jauge ;
g₀₀ ∋ (2γ + 2 + α₃)Φ₁. Dans le repère comobile S′ : boost de Lorentz exact (c₀ = 1 ; la matière suit la cinématique
de Lorentz par A6), développement en ε (U ~ ε², v ~ ε), forme PPN à w = v, jauge t′ → t′ + λ(w·x′)U. Contrôle : la
métrique 1PN de la RG d'une masse en mouvement (boost de la métrique de repos) donne g₀ₓ = −4vU dans S, un
coefficient de Φ₁ égal à 4, et α₁ = α₂ = α₃ = 0, γ = β = 1 par les deux lectures.
*Résultat.* **α₁ = −8** dans les deux variantes et par les deux lectures : un champ scalaire n'a aucun terme
gravitomagnétique dans le repère du substrat, alors que la RG, et les pulsars, exigent g₀ᵢ = −4v_iU pour une masse en
mouvement ; l'écart vaut −(4γ + 4) = −8 avec γ = 1 (Cassini), **sans paramètre libre**. α₂ = −1 (potentiel
instantané : le terme U(v·n)² du potentiel non contracté) ou 0 (Heaviside). α₃ = −3 ou −4 avec une source de masse au
repos (le coefficient de Φ₁ est nul ; il faudrait une source accordée à la structure 1PN de la RG pour l'annuler).
γ = β = 1 retrouvés.
*Bornes.* |α₁| < 4·10⁻⁵ (PSR J1738+0333 ; 10⁻⁴ par la Lune) : violation × 2·10⁵ ; |α₂| < 4·10⁻⁷ (spin solaire),
1,8·10⁻⁹ (pulsars) : × 2,5·10⁶ à 5,6·10⁸ pour la variante (i) ; |α₃| < 4·10⁻²⁰ : × 10²⁰.
*La sortie.* Si le bootstrap tensoriel rend l'extérieur égal à la RG, α = 0 (c'est le contrôle), mais le repère du
substrat est alors inobservable en gravitation : le milieu n'ajoute rien à l'extérieur (critère (3) d'`A3.md`). Pas
de troisième voie : tout secteur gravitationnel d'un milieu à repère doit porter un champ gravitomagnétique
g₀ᵢ = −4v_iU, ce qu'un scalaire ne peut pas faire.
**Verdict : EXCLU.** Le secteur scalaire à repère de la CD viole la borne sur α₁ de cinq ordres de grandeur, sans
paramètre libre. **Critère d'arrêt (1) d'`A3.md` déclenché** : le milieu à repère est mort en gravitation ; il reste
de la CD des rapports (secteur hadronique) et des états limites — et ces derniers sont calculés avec ce même secteur
scalaire (intérieur newtonien), ce qui les expose à leur tour. Le problème ouvert n° 6 du manuscrit est résolu,
négativement. (Le calcul SymPy a été rendu rapide en tronquant e^{±2U} à l'ordre U², les ordres supérieurs étant hors
PPN : 0,8 s.)

**R125 — Les états limites sous l'objection R124 : la branche des étoiles de substrat avec l'hydrostatique de la RG.**
Script `matter/rebuild/limit_states_tov.py`, 5/5. R124 exclut le secteur scalaire à repère ; la seule gravitation
cohérente qui reste au modèle est la RG. Or la branche des étoiles de substrat (manuscrit, éq. star_structure) est
intégrée avec la loi de force scalaire, dP/dr = −(u + P)GM/(r²c²), que le manuscrit appelle newtonienne et qui omet les
deux facteurs de la RG, (M + 4πr³P_g/c²) et 1/(1 − 2GM/rc²). On les restaure (Tolman–Oppenheimer–Volkoff) en gardant
toutes les conventions du manuscrit (A8 : masse et pression gravitantes u − u₀ et (u − u₀)/3 ; inertie u + P ;
surface P(R) = u₀/3) ; sous forme réduite dθ/dx = −θ[m + x³(θ − 1)/3]/(x²(1 − m/2x)).
*Contrôle.* Le système du manuscrit redonne M_crit = 1,292·10⁶ M☉ à θ_c = 14,8, r_s/R = 0,817 (manuscrit : 1,29·10⁶,
14,5, 0,81).
*Résultat.* TOV-A8 : la branche stable existe (premier maximum encadré), mais **M_crit = 3,86·10⁵ M☉ (× 0,30),
θ_c = 7,6, compacité 0,31** ; la compacité maximale de toute configuration stable est 0,31 < 2/3 : **aucune
configuration stable n'est sombre**. Chaque facteur seul suffit déjà (métrique seul : 5,8·10⁵ M☉, 0,40 ; pression
seule : 7,3·10⁵ M☉, 0,53). Le 0,82 newtonien dépasse la borne des sphères de rayonnement auto-gravitantes (0,49,
Sorkin–Wald–Zhang 1981) : il n'était pas réalisable en RG.
*Conséquences.* (i) Les « objets sombres stables » (ombre de trou noir sans horizon, famille 2 sombre, région hachurée
de la figure de branche) n'existaient que sous la loi de force scalaire exclue par R124. (ii) L'étoile stable la
plus compacte a 1 + z = 1,20 (manuscrit : 2,3) : surface brillante ; l'argument de luminosité (Broderick–Narayan)
frappe toute la famille 2, pas seulement Sgr A*. (iii) La coupure de la fonction de masse passe de log M = 6,11 à
5,59, sous la médiane 6,10 de l'école des petites masses et à deux ordres de la masse dynamique (7,7). (iv) Les
effondrements gelés (familles 1 et 3) tenaient à c_eff → 0 du secteur scalaire ; sous la RG un horizon se forme en
temps propre fini : les falsificateurs 1 (pas de sursaut PBH) et 2 (échos) perdent leur mécanisme. (v) M_crit ∝ ℓ₁²
survit (dimensionnel), la noirceur non.
**Verdict : les états limites tombent avec le secteur scalaire.** Il reste une sphère de rayonnement
auto-gravitante à fond non gravitant (A8, posé), lumineuse, de masse ∝ ℓ₁² : pas d'objet sombre sans horizon, pas de
mécanisme de gel, pas de prédiction propre en gravitation. Avec R123 (le réseau à ℓ₁ ne porte ni le photon ni
l'électron) et R124 (α₁ = −8), **le programme sous A3 a épuisé ses trois critères d'arrêt en une journée** : de la CD
restent les rapports du secteur hadronique (R1–R120, conditionnels à 9 et 2π, en tension sur √σ) et les résultats
négatifs généraux.

**Note de consolidation (21–22 novembre 2026).** Décision : consolidation, par un erratum V2.11 et une note des
résultats négatifs. Fait : le paquet `v2.11/` contient le manuscrit V2.10 avec un erratum de douze points appliqué sur
place (E1–E12, chacun marqué dans le texte et repris dans l'historique du document ; `v2.11/ERRATUM.md` donne pour
chaque point l'énoncé de V2.10, la correction et la preuve R-numérotée), la note d'accompagnement
`v2.11/negative_results/DS_negative_results.pdf` (quatorze résultats négatifs structurels, chacun avec son script), et
`verify_v2_11.py` (contrôles de source, note, relance des sept scripts de preuve R119–R125). Le dépôt Zenodo de V2.11
est la décision de l'auteur ; V2.10 reste le dossier de ce qui était revendiqué avant l'erratum.

**R126 — La chasse aux trouvailles : les expressions simples de la base contre les tables, avec l'effet « look-elsewhere ».**
Question examinée (22 novembre 2026) : y a-t-il des trouvailles ? Au sens strict du dossier (manuscrit, section G ;
revue §3.3) : un nombre est une trouvaille s'il sort d'un calcul, apparaît ailleurs indépendamment et tombe juste
au-delà de ce que le hasard donne. La troisième condition n'avait jamais été chiffrée. Script `look_elsewhere.py`, 4/4.
*Grammaire.* E = m_e c² × 3^{2πk} × 3^{a/2} × 2^{b/2} × π^{c/2} × α^d, k ∈ {0, 1}, a, b, c ∈ [−6, 6], d ∈ {−1, 0, 1},
complexité 2k + |a| + |b| + |c| + 2|d| ≤ 8 : 2186 expressions entre 10⁻⁴ et 7·10⁵ MeV, 224 par décade, espacement
typique 1,0 % en log ; toutes les formules de la base y sont (√σ = (3/2√π)3^{2π}m_e, partie forte (2α/3)3^{2π}m_e,
Δ − N = 3^{2π−½}m_e, pion 2m_e/α, E_q = 3^{2π}m_e/2). Même grammaire sans m_e pour les grandeurs sans dimension.
*Cibles.* 44 grandeurs mesurées : mésons et baryons (π⁰, π±, K, η, ρ, ω, η′, p, n, Λ, Σ⁺, Ξ⁻, Δ, Ω⁻, N(1440)),
μ, τ, Δ − N, m_n − m_p (total et partie QCD réseau), √σ (réseau 2024 et Regge–Cornell), f_π, Λ_QCD, quark constituant,
m_s, m_c, m_b, ℏc/r_p, ℏc/r_π, ℏc/(1,1 fm), W, Z, H, B⁺, J/ψ ; μ_p/μ_N, μ_n/μ_N, μ_p/μ_n, m_p/m_e, α_s(M_Z),
sin²θ_W, m_τ/m_μ. Pour chaque cible : la meilleure expression, son écart, et la probabilité locale p qu'une cible
tirée au hasard à la même échelle (facteur 10^u, |u| ≤ 0,3) obtienne un accord au moins aussi bon.
*Résultat.* Chaque cible a un accord au pour-cent ; une sur quelques-unes au pour-mille. Les formules de la base ont
p_local = 0,33 (Δ − N, +0,17 %), 0,65 (pion), 0,19 (partie forte), 0,02–0,30 (√σ selon la valeur visée), 0,87 (E_q) :
**au niveau du hasard**. Le meilleur accord du tableau est Σ⁺ = m_e 3^{2π} 3^{3/2} 2^{1/2}/π à 0,002 % (p_local = 0,003),
une expression sans aucun sens, et sa probabilité corrigée du nombre de cibles (Bonferroni) est 0,14 ; 3 cibles ont
p < 0,05 (attendu 2,2), 1 a p < 0,01 (attendu 0,4). Grammaire restreinte à la complexité ≤ 6 (celle des formules de la
base) : 814 expressions, 83 par décade ; un accord à 1 % reste attendu pour 72 % des cibles, à 0,1 % pour 7 %.
**Verdict : AUCUNE TROUVAILLE.** Les accords de la base à 0,1–3 % (pion, Δ − N, partie forte, √σ, E_q, r_p,
m_p = 4ℏc/r_p) sont ce que le hasard donne avec cette grammaire, et aucun ne survit à la correction du nombre de
cibles. La seule chose qui distinguerait une formule est une dérivation ou une prédiction avant mesure — ce que le
manuscrit exigeait déjà pour G. Le secteur hadronique garde son statut : des rapports conditionnels à deux entiers
posés, dont la précision n'est pas en elle-même un signal.

**Note de clôture (22 novembre 2026) : après la CD.** Question examinée : faute de découverte, faut-il quitter la CD et
repartir de la théorie des cordes pour y chercher une solution ? Quitter la CD comme théorie des particules est la
conclusion de son propre dossier (R123–R126) ; la théorie des cordes résout par construction les trois murs où la CD
est tombée (une échelle, des fermions, pas de repère), mais ne fournit ni masses ni couplages (paysage de vides,
échelle de Planck) : elle vaut comme culture, pas comme chemin vers une découverte. Deux terrains où les forces de
l'auteur comptent et où l'on teste : la corde hadronique effective (suite directe de R119–R120) et la gravité analogue
sur ligne de transmission (où l'impédance qui dépend de l'énergie et la sonde qui suit la pompe sont vraies et
mesurées). Feuille de route : `FEUILLE_DE_ROUTE_2026-11-22.md` (ce qu'on emporte, cinq règles, chemin 0 de clôture,
socle, chemins A, B, C avec lectures, prérequis, premier calcul et critère d'arrêt, calendrier à douze mois). À faire
dans le chemin 0 : ajouter à la note des résultats négatifs les références classiques, dont Ni 1972 et Nordtvedt–Will
1972 — R124 (α₁ = −4(γ + 1)) retrouve le sort connu des théories « stratifiées » ; références à vérifier à la source.
Sur la rigidité de la corde : A5 la pose (« aucun mode de déformation continue », reformulé par l'erratum E5) mais
aucune loi élastique du filament n'a jamais été écrite ; R127 (tension + rigidité de courbure) est défini, non fait,
verdict attendu sans nombre nouveau.

**Addendum à R124 (22 novembre 2026) : provenance.** Le résultat α₁ = −(4γ + 4) = −8 n'est pas nouveau. Un champ
scalaire sur un feuilletage en temps privilégié, avec une métrique diagonale dans le repère privilégié, est une théorie
« stratifiée » de la gravitation au sens du début des années 1970 ; les théories stratifiées standard ont α₁ ≈ −8 et ont
été écartées pour cela par les effets de repère privilégié (marées terrestres) : W.-T. Ni, Astrophys. J. 176, 769
(1972) ; K. Nordtvedt et C. M. Will, Astrophys. J. 177, 775 (1972) ; rappelé par R. H. Sanders, Astrophys. J. 480, 492
(1997). Références vérifiées par recherche le 22 novembre (titres, volumes, pages ; textes non relus à la source).
R124 retrouve donc ce résultat pour le secteur scalaire de la CD ; son statut reste EXCLU, sa nouveauté est nulle.
Inscrit dans la note des résultats négatifs (résultat 12, avec les sources classiques des résultats 3, 8, 9, 11 et 13 :
Derrick 1964 ; Bialynicki-Birula 1994 et D'Ariano–Perinotti 2014 ; Lüscher 1981 ; Chiao–Garmire–Townes 1964,
Vakhitov–Kolokolov 1973, Chodos et al. 1974 ; Tolman et Oppenheimer–Volkoff 1939), dans l'erratum E6 (`ERRATUM.md` et
manuscrit V2.11) et dans `CONSTRAINTS.md` §10. Première tâche du chemin 0 de la feuille de route : faite.

**Décision (22 novembre 2026) : pas de dépôt Zenodo de V2.11.** L'édition erratum et la note des résultats négatifs
sont diffusées par le dépôt GitHub seulement ; le dossier Zenodo reste V2.10 (DOI concept 10.5281/zenodo.21196098),
inchangé. Inscrit dans `v2.11/` (README, VERSION, CITATION, ERRATUM, avis d'erratum et « Data Availability » du
manuscrit), le README racine, le CHANGELOG, le site et la feuille de route. Conséquence notée : un lecteur qui arrive
par Zenodo lit V2.10 sans l'erratum.

**Décision de principe (22 novembre 2026) : Dipolar String change de direction.** Dipolar String devient une variante
de la théorie des cordes. La CD d'origine (le vide comme réseau de lignes adaptées) est close par l'erratum V2.11 ; le
projet se réoriente vers la théorie des cordes, le filament dipolaire étant relu comme corde relativiste. Définition,
dictionnaire, premier audit et critères d'arrêt : `matter/rebuild/TDC.md`. Mention portée sur le site, le README et le
CHANGELOG, dans les termes que l'audit R127 autorise : une réorientation et une relecture, pas une théorie nouvelle.

**R127 — La CD comme variante de la théorie des cordes : définition, dictionnaire, premières conséquences.**
Script `matter/rebuild/ds_as_string_variant.py`, 6/6. Définition retenue pour pouvoir calculer : le filament reçoit
la loi élastique d'une corde relativiste, l'action de Nambu–Goto (tension σ, rigidité optionnelle : c'était l'objet
réservé sous ce numéro), des charges +q et −q à ses extrémités (corde ouverte à charges opposées, un dipôle), et il
est quantifié (A9 d'office).
*A. Identités.* Avec σ de la base : α′ = 0,8595 GeV⁻², ℓ_s = 0,1829 fm. Part statique = ℏc/(√2 ℓ_s) = 762,70 MeV ;
boucle fermée à un quantum de rayon ℓ_s, demi-quantum ℓ_s/√2 (R120) ; anneau rigide (κ_b = σℓ_s²) de rayon ℓ_s/√2.
Toutes les longueurs sont ℓ_s : aucun nombre nouveau, et la rigidité n'en apporte pas.
*B. Cohérence quantique.* Corde ouverte : M² = (N − a)/α′, a = (D − 2)/24. À D = 4 : a = 1/12, fondamental
tachyonique (|M| = 311 MeV), premier niveau à 1033 MeV avec 2 états pour 3 requis : invariance de Lorentz perdue. Un
vecteur sans masse exige a = 1, D = 26 ; avec fermions de feuillet, D = 10. **Corde fondamentale à quatre dimensions :
EXCLUE.** Corde effective (longue devant ℓ_s) cohérente en toute dimension (Polchinski–Strominger 1991) ; rayon
d'Arvis r_c = (π/√3)ℓ_s = 0,332 fm.
*C. Gravitation.* G ~ g_s²α′ : avec la tension de la base, g_s = ℓ_Planck/ℓ_s = 8,8·10⁻²⁰ ; à g_s ~ 1 la gravité
serait 1,3·10³⁸ fois trop forte. **Une seule corde pour les hadrons et la gravité : EXCLUE.**
*D. Le dipôle.* Champ critique E_c = σ/q : 9,4·10²³ V/m (q = e), 2,8·10²⁴ V/m (q = e/3) ; Schwinger 1,3·10¹⁸ V/m :
le vide réel crée des paires 7·10⁵ fois avant.
*E. Ligne de transmission et feuillet.* Chaque coordonnée de la corde est une ligne de transmission ; bout ouvert =
Neumann, court-circuit = Dirichlet. Une ligne d'impédance Z et de quantum q (phase compacte du manuscrit, éq.
phase_action) est un boson compact de rayon R²/α′ = h/(q²Z). Vide adapté, q = e : R_K/Z₀ = 1/(2α) = 68,518 ; q = e/3 :
616,7. Dualité T : Z → R_K²/Z (échange L ↔ C) ; point auto-dual Z = R_K = 68,5 Z₀ ; dual du vide 1,77 MΩ = Z₀/(2α)².
α = Z₀/(2R_K) lu comme un rayon : IDENTITÉ, pas une dérivation. L'idée d'origine, le vide comme ligne adaptée, a
donc une lecture exacte en cordes : la ligne est le feuillet, pas l'espace.
*F. « 10 = 3 + 3 + 3 + 1 ».* Capacitif/inductif = enroulement/impulsion, descriptions duales des mêmes dimensions
compactes ; 3 + 3 dédouble trois dimensions : 7 dimensions physiques, pas 10. Non transposable (R121).
**Verdict : dictionnaire exact (IDENTITÉS) ; corde fondamentale à D = 4 EXCLUE ; corde unique hadrons + gravité
EXCLUE ; reste une corde effective hadronique dont le seul nombre propre à la CD est la tension (0,185 GeV², 2 à 7σ
sous le réseau, R119), CONDITIONNELLE, en suspens jusqu'aux calculs B1–B3 de la feuille de route.** Par variante de la
théorie des cordes, on entend au 22 novembre une lecture et une corde effective, pas une théorie nouvelle.

**Décision (22 novembre 2026) : dix dimensions.** Après R127 B, dix dimensions sont retenues. C'est le choix de la
supercorde. Définition retenue, la plus simple qui respecte le découpage du modèle (un temps, trois dimensions
« massiques », trois « capacitives », trois « inductives ») : supercorde de type IIA sur trois tores, T⁶ = (T²)³, avec
des D6-branes sécantes (Zwiebach, chapitre 21).

**R128 — La CD en dix dimensions : la supercorde, les trois tores, et ce que le choix impose.**
Script `matter/rebuild/ds_ten_dimensions.py`, 5/5.
*A. Spectre.* Supercorde ouverte : 8 états bosoniques et 8 fermioniques sans masse (un vecteur et son partenaire de
spin ½), puis 128 + 128, 1152 + 1152, 7680, 42112 : bosons = fermions à chaque niveau (identité de Jacobi, vérifiée en
série jusqu'à q⁴) ; pas de tachyon. Le spin ½ que la CD n'a jamais eu est là, au prix de la supersymétrie.
*B. Découpage.* 10 = 1 + 3 + 6 ; le vecteur à 8 polarisations = 2 + 6 scalaires ; 6 = 3 × 2, trois dimensions
complexes, une par tore. Le compte 1 + 3 + 3 + 3 = 10 se transpose : les trois « capacitives » et les
trois « inductives » sont les deux directions de chacun des trois tores ; une D6-brane occupe les trois dimensions
visibles et une direction par tore.
*C. Générations.* Deux branes d'enroulements (n₁, m₁) et (n₂, m₂) sur un tore se coupent |n₁m₂ − m₁n₂| fois (vérifié
par comptage direct sur sept paires) ; sur trois tores, le produit ; chaque intersection porte un fermion chiral
(Ibáñez, Marchesano, Rabadán 2001). Exemple à trois : (1,0)(1,0)(1,0) et (1,3)(1,1)(1,1). Mais 3 n'est pas préféré : sa
part parmi les paires va de 0 % (enroulements entre −1 et 1) à 13,9 % (−2 à 2), puis 2,6 % et 0,8 % : effet de plage,
vérifié avant d'être écrit. Il se choisit.
*D. Échelles.* Tores de la taille de la corde : M_s = √π g_s M_Planck = 4,3·10¹⁷ à 4,3·10¹⁸ GeV. Borne basse du LHC
environ 7,9 TeV (CMS, citée de mémoire, non confirmée par la recherche) : ℓ_s < 2,5·10⁻²⁰ m, et ℓ₁(9) = 0,81 fm vaut
3·10⁴ ℓ_s : les longueurs de la base ne sont pas des longueurs de corde. Six grandes dimensions égales à cette borne :
R = 1,19 fm, valeur d'école (Arkani-Hamed, Dimopoulos, Dvali) qui dépend de la borne comme M_s^(−4/3) : pas une
trouvaille (règle 4 de la feuille de route).
*E. Tension des hadrons.* Dans une géométrie déformée la tension effective est e^{2A}/(2πα′) ; σ_base exige
e^{A} = 1,4·10⁻⁴ (M_s = 7,9 TeV) à 2,5·10⁻¹⁹ (M_s = 4,3·10¹⁸ GeV).
*F. Non observé.* Aucun partenaire supersymétrique, 1/r² vérifié jusqu'à 52 μm (Lee et al. 2020), aucune résonance de
corde : rien n'est prédit aux énergies accessibles.
**Rectificatifs de R127.** (C) « Une seule corde ne peut pas faire les hadrons et la gravité » ne vaut qu'en espace
plat : en dix dimensions un facteur de déformation le permet (QCD holographique) ; l'énoncé du 22 novembre était trop
général, il est corrigé dans le script, dans `TDC.md` et sur le site. (F) Le compte 3 + 3 + 3 + 1 se transpose sous dix
dimensions (trois tores) ; R127 F supposait un dédoublement.
**Verdict : la CD en dix dimensions est une construction connue** où ses motifs ont une place exacte (IDENTITÉS de
structure), et où le groupe de jauge, le 3 des générations et le facteur de déformation sont CHOISIS : paramétrisation,
au sens de `CONSTRAINTS.md` §4. Ce n'est pas une variante de la théorie des cordes, c'en est un cas. Suite : le
chapitre 21 de Zwiebach, que l'auteur doit pouvoir refaire (compte 8 + 8, nombre d'intersection).

**Précisions examinées (22 novembre 2026) : trois groupes de trois, et pas des tores.** Les neuf dimensions d'espace
forment trois groupes de trois dimensions, et ces groupes ne seraient probablement pas les trois tores de R128. Les
deux lectures sont calculées : groupes fermés et plats (A à E), puis groupes qui ne sont pas des tores (F à I).

**R129 — Neuf dimensions d'espace en trois groupes de trois : des tores, ou non ?**
Script `matter/rebuild/ds_three_groups.py`, 9/9.
*A. Même espace.* Si chaque groupe caché est fermé et plat, T⁶ = (T²)³ = T³ × T³ : les paires (c_i, l_i) de R128 et les
triplets (c₁c₂c₃), (l₁l₂l₃) des groupes de trois partagent les mêmes six coordonnées. Regroupement, pas espace nouveau.
*B. Objets qui remplissent des groupes.* Une brane qui remplit k groupes a 3k dimensions d'espace : D3, D6, D9. La
dualité T sur un groupe entier (trois directions) échange les types IIA et IIB, envoie la D6 sur une D3 ou une D9, et
échange dans ce groupe impulsion et enroulement : l'échange « inductif » ↔ « capacitif » de R127 E, appliqué à un
groupe.
*C. Générations.* Huit branes alignées sur les axes des groupes : |I| = 0 ou 1, jamais 3 ; groupe capacitif entier
contre groupe inductif entier : I = 1 ; même groupe : I = 0. Avec des enroulements de 1 au plus, |I| = 3 est impossible
(0 %). Trois générations exigent un biais qui mêle une direction capacitive et une inductive avec un enroulement d'au
moins 2, par exemple (1,1)(1,0)(1,0) et (1,−2)(0,1)(0,1), I = −3, ou une symétrie d'ordre 3.
*D. Le « 3ⁿ ».* Une rotation de 120° d'un tore hexagonal a 3 points fixes (comptage direct) ; un, deux, trois tores :
3, 9, 27. C'est la place exacte du « 3ⁿ » : des points où la matière peut se loger, pas des cordes par
particule.
*E. « Même groupe ».* Branes parallèles (même groupe, I = 0) : paires particule-antiparticule de même main,
annihilation et masse permises. Intersection (groupes différents, I ≠ 0) : fermion chiral, seul, sans masse permise.
*F. Un groupe vide est plat.* En trois dimensions le tenseur de Riemann (6 composantes) est une fonction du tenseur de
Ricci (6 composantes) : identité vérifiée exactement, en arithmétique rationnelle, sur une métrique quelconque en trois
points, avec contrôle sur la 3-sphère (Ricci = 2g/R², courbure scalaire 6/R²). À quatre dimensions c'est faux (20
contre 10 ; une onde gravitationnelle plane est courbe à Ricci nul), à six aussi (105 contre 21). Or, dans le secteur
de Neveu-Schwarz, un espace caché fermé sous un espace visible plat à constantes constantes n'a ni flux ni courbure de
Ricci : l'équation du dilaton s'écrit ∇²e^{−2Φ} = e^{−2Φ}H²/6, dont l'intégrale sur un espace fermé est nulle. Donc
chaque groupe de trois, pris en produit, est plat : un 3-tore ou l'un de ses neuf replis (dix variétés plates fermées,
dont six orientables, d'holonomie 1, Z₂, Z₃, Z₄, Z₆, Z₂ × Z₂ ; replis permis d'ordre 1, 2, 3, 4, 6, vérifié). **Trois
groupes de trois en produit : des tores ou leurs replis, DÉRIVÉ (théorème classique).** Un espace de six dimensions
d'un bloc échappe à la règle ; un produit de deux groupes de trois, non.
*G. Des sphères.* Un flux à travers un groupe lui donne une courbure positive constante, Ricci = (h²/2)g : une 3-sphère
ou l'un de ses quotients, de rayon R² = kα′ ; pas d'espace hyperbolique. Mais le bilan ne ferme pas : charge centrale
15 − 6(1/k₁ + 1/k₂) < 15 pour tout k. Le manque se paie dans l'espace visible. Soit un couplage qui varie le long d'une
direction d'espace, Q² = 1/R₁² + 1/R₂² (supergravité et bilan exact concordent ; étalonnage sur la gorge de la
5-brane, α′Q² = 1/k ; un gradient dans le temps a le mauvais signe) : avec R < 52 μm le couplage est multiplié par e
tous les 37 μm ; à l'inverse, des constantes stables à 10⁻⁵ près sur 10²⁶ m exigent R > 1,4·10³¹ m, 10⁵ rayons de
Hubble. Soit une courbure négative de même rayon, 1/L² = 1/R₁² + 1/R₂² : c'est la solution exacte connue à trois
groupes de trois, AdS₃ × S³ × S³ × S¹ (3 + 3 + 3 + 1 = 10), dont le groupe visible n'a que deux dimensions d'espace ;
et le rayon de courbure visible observé dépasse 1,9·10²⁷ m. Le compte exact avec trois sphères, temps +
S³ × S³ × S³, n'a pas de solution statique : il faudrait un gradient de genre espace, α′V² = 1/k₁ + 1/k₂ + 1/k₃ > 0, et
la seule direction ouverte est le temps. **Sphères cachées tenues par un flux : EXCLUES.** Le tore est plat, c'est
pour cela qu'il ne coûte rien.
*H. Des groupes infinis.* Neuf dimensions d'espace ouvertes : force en 1/r⁸ (doubler la distance la divise par 256
au lieu de 4), aucune orbite stable (exposant inférieur à 3 requis). **EXCLU**, sauf piégeage de la gravité sur notre
groupe, mécanisme supplémentaire non examiné.
*I. L'issue sans coût : renoncer au produit.* Une variété de Calabi-Yau est courbe et sans courbure de Ricci. Vue à la
manière de Strominger, Yau et Zaslow (1996, conjecture), c'est une famille de 3-tores (un groupe) au-dessus d'une base
de trois dimensions (l'autre groupe), et la dualité T sur le groupe torique est la symétrie miroir (le B ci-dessus).
Les deux groupes cachés y sont entrelacés : la forme de l'un varie le long de l'autre, et l'un reste torique. Les
générations y sont un nombre topologique, |χ|/2 dans la lecture hétérotique : quintique χ = −200 (100 générations),
bicubique −162, variété de Tian et Yau −18, et son quotient libre d'ordre 3, χ = −6, trois générations (classes de
Chern calculées). S³ × S³ : b₂ = 0, donc pas de Calabi-Yau, et χ = 0.
**Verdict.** (1) Fermés et plats, les trois groupes de trois sont le même espace que les trois tores de R128
(IDENTITÉ de regroupement), et des objets alignés sur les groupes donnent une génération au plus. (2) Pas des
tores : en produit, impossible sans payer dans l'espace visible (DÉRIVÉ) ; sphères EXCLUES, groupes infinis EXCLUS.
(3) Reste le Calabi-Yau, où les deux groupes cachés sont entrelacés : CONDITIONNEL, et le 3 des générations y est
encore un nombre choisi avec l'espace (χ = ±6). Paramétrisation, comme R128. Hors champ : flux de Ramond et plans
d'orientifold (compactifications à flux). *Sources, données de mémoire, à vérifier :* L. Bieberbach, Math. Ann. 70, 297
(1911) ; W. Hantzsche et H. Wendt, Math. Ann. 110, 593 (1935) ; C. Callan, J. Harvey et A. Strominger, Nucl. Phys. B
359, 611 (1991) ; S. Elitzur, O. Feinerman, A. Giveon et D. Tsabar, Phys. Lett. B 449, 180 (1999), hep-th/9811245 ;
A. Strominger, S.-T. Yau et E. Zaslow, Nucl. Phys. B 479, 243 (1996) ; P. Candelas, G. Horowitz, A. Strominger et
E. Witten, Nucl. Phys. B 258, 46 (1985) ; G. Tian et S.-T. Yau (1987) ; stabilité de α à 10⁻⁵ sur 10²⁶ m : ordre de
grandeur des spectres de quasars (J. King et al., MNRAS 422, 3370, 2012) ; courbure : Planck 2018, Ω_K = 0,0007 ±
0,0019.

**Décision (22 novembre 2026) : Calabi-Yau.** Après R129, un espace de Calabi-Yau est retenu. Définition retenue, la
plus simple qui garde les deux groupes cachés et le dipôle comme corde ouverte : supercorde de type IIA sur une variété
de Calabi-Yau, vue comme une famille de 3-tores (le groupe torique) au-dessus d'une base de trois dimensions (le groupe
de base), avec des D6-branes enroulées sur des cycles de dimension trois. Exemple de travail : la quintique, la plus
simple des variétés de Calabi-Yau.

**R130 — La CD sur une variété de Calabi-Yau : ce que le choix donne, ce qu'il impose, ce qu'il laisse libre.**
Script `matter/rebuild/ds_calabi_yau.py`, 7/7.
*A. Ce que le choix donne.* Six dimensions d'un bloc : 105 composantes de courbure pour 21 équations, 84 libres ; l'espace
caché est courbe sans contenu et ne coûte rien à l'espace visible (l'échappatoire de R129 F). L'holonomie SU(3) laisse
invariant un état du spineur sur quatre : un quart des supersymétries, 8 charges sur 32 (N = 2 à quatre dimensions), 4
avec des branes (N = 1), le minimum, celui qui permet des fermions chiraux. Le 6-tore les gardait toutes (N = 8).
*B. Les entiers de l'espace.* Trois comptes indépendants concordent sur dix variétés classiques : le nombre de formes
h²¹ par comptage des déformations (quintique : 126 monômes moins 25 changements de coordonnées, 101), le nombre d'Euler
par les classes de Chern (−200), le nombre de tailles par différence, h¹¹ = h²¹ + χ/2 (1). Tous les couples publiés sont
retrouvés : (1, 101), (1, 89), (1, 73) deux fois, (1, 65), (2, 83), (2, 86), (4, 68), Tian et Yau (14, 23), Schoen
(19, 19). Quintique : 204 cycles de dimension trois. Le quotient d'ordre 3 de la variété de Tian et Yau est libre
(équations invariantes, aucun point fixe, vérifié dans les entiers d'Eisenstein) : χ = −18/3 = −6, en accord avec le
couple publié (6, 9).
*C. Les générations avec des cordes ouvertes.* Deux branes se coupent un nombre de fois égal à leur produit
antisymétrique dans le réseau des cycles de dimension trois. Sur le 6-tore, ce produit est le déterminant 6 × 6 des six
cycles, égal au signe près à la formule de R128 (200 paires) ; le réseau a le rang 20, il est unimodulaire. Sur un
Calabi-Yau, même accouplement, de rang 2 + 2h²¹ : 204 pour la quintique. Tout entier y est disponible : **le 3 des
générations se choisit.** Bilan de charge sur chaque cycle (loi de Gauss dans un espace fermé) : la somme des classes
des branes est nulle ; deux familles de branes seules ont donc des classes opposées et un nombre d'intersection nul,
et le bilan fermé annule les anomalies (identité). **Complément à R128 :** l'exemple à trois générations,
(1,0)(1,0)(1,0) et (1,3)(1,1)(1,1), ne ferme pas seul son bilan de charge ; il lui faut d'autres branes ou des plans
d'orientifold, que R128 n'avait pas examinés.
*D. Le prix.* Chaque paramètre de taille ou de forme est un champ sans masse. 6-tore : 70 scalaires et 28 vecteurs (le
contenu de la supergravité N = 8, contrôle), dont 22 de taille, de forme et de couplage. Quintique : 410 scalaires,
dont 204. Quotient de Tian et Yau : 52, dont 25. Trois tores repliés : 76, dont 37. Sans mécanisme supplémentaire
chacun porte une force de portée infinie ; la gravité vérifiée jusqu'à 52 μm exige une masse supérieure à 3,8 meV. Le
choix de l'espace ne fixe ni ses tailles ni ses formes : les fixer demande des flux, dont les choix entiers font le
« paysage ».
*E. Les deux groupes.* Un 3-tore et une 3-sphère ont un nombre d'Euler nul, une famille lisse de tores aussi : tout le
nombre d'Euler d'un Calabi-Yau loge aux endroits où le groupe torique se pince. Retourner le groupe torique (dualité T
sur ses trois directions, l'échange L ↔ C de R127 E) est la symétrie miroir : tailles et formes s'échangent,
(h¹¹, h²¹) → (h²¹, h¹¹), χ change de signe, les 204 cycles de dimension trois de la quintique deviennent 4. Les deux
groupes cachés ne sont plus interchangeables : une base (pour la quintique, une 3-sphère), et un tore dont la forme
varie et se pince le long de la base.
*F. Le Calabi-Yau le plus proche de R128 : les trois tores repliés par leur symétrie d'ordre 3.* 27 = 3³ points fixes
(R129 D) ; nombre d'Euler 72 par la formule d'orbifold et par le compte des formes invariantes, h¹¹ = 9 + 27 = 36,
h²¹ = 0. La courbure est concentrée aux 27 points ; aucun paramètre de forme (la symétrie impose le réseau hexagonal) ;
deux cycles de dimension trois seulement (rang de l'accouplement des orbites : 2). Mais la rotation envoie la direction
capacitive de chaque tore sur l'inductive : la brane « tout capacitif » et la brane « tout inductif » sont la même
brane, et **les deux groupes cachés n'en font plus qu'un**. Trois générations parmi les paires de branes
qui se coupent : 34,4 % (enroulements de 1 au plus), 15,9 % (2 au plus, valeur la plus fréquente), 1,6 % (3 au plus,
septième rang) : effet de plage, comme en R128.
*G. Le 3 d'Euler.* La règle « générations = |χ|/2 » est celle de la corde hétérotique, qui n'a pas de corde ouverte,
donc pas de dipôle : elle n'est pas disponible dans la construction retenue. Pour mémoire : quintique 100, bicubique
81, trois tores repliés 36, quotient de Tian et Yau 3. Dans un échantillon de 2362 configurations irréductibles
(intersections complètes d'au plus quatre équations), χ prend 66 valeurs entre −200 et 0, **jamais −6** ; il faut une
symétrie libre du bon ordre, choisie.
*Hors calcul.* La métrique d'un Calabi-Yau fermé existe (Yau 1977) mais n'a pas d'expression connue : les masses, qui
en dépendent, ne se calculent pas en forme close. L'espace se choisit parmi au moins 30 108 couples (h¹¹, h²¹) connus
(Kreuzer et Skarke 2000, de mémoire). Non examinés : plans d'orientifold, flux.
**Verdict : le Calabi-Yau est un choix cohérent et sans coût pour l'espace visible (DÉRIVÉ), qui garde deux groupes
cachés, une base et un tore (IDENTITÉ de structure). Aucun nombre mesuré n'en sort : l'espace est CHOISI, le 3 des
générations est un entier CHOISI, les masses ne sont pas calculables, et le choix ajoute de 52 à 410 champs sans masse
à fixer par un mécanisme de plus. PARAMÉTRISATION, plus large que R128.** Le critère d'arrêt (1) de `TDC.md` §7 reste
atteint. Règle 1 de la feuille de route : l'auteur doit pouvoir refaire à la main 126 − 25 = 101 et χ = −200.
*Sources, données de mémoire, à vérifier :* S.-T. Yau, Proc. Natl. Acad. Sci. 74, 1798 (1977) ; P. Candelas, A. Dale,
C. Lütken et R. Schimmrigk, Nucl. Phys. B 298, 493 (1988) ; M. Kreuzer et H. Skarke, Adv. Theor. Math. Phys. 4, 1209
(2000) ; B. Greene, K. Kirklin, P. Miron et G. Ross, Nucl. Phys. B 278, 667 (1986) ; L. Dixon, J. Harvey, C. Vafa et
E. Witten, Nucl. Phys. B 261, 678 (1985) ; R. Blumenhagen, B. Körs, D. Lüst et T. Ott, Nucl. Phys. B 616, 3 (2001) ;
M. Gross, Invent. Math. 144, 75 (2001).

**Décision (22 novembre 2026) : la chaîne de maillons.** Rappel : les cordes peuvent se lier en longueur, bout à bout,
pour former un fil, et le filament de dipôles en chaîne de la CD a un équivalent connu. La chaîne de maillons est
retenue. Définition retenue : la corde de R130 écrite comme une chaîne de M maillons, chacun portant la même part m de
l'impulsion (P⁺ = Mm) et lié à ses voisins par un ressort ; c'est le modèle des « bits de corde » (Giles et Thorn
1977). Chaque maillon est un dipôle.

**R131 — Le filament comme chaîne de maillons : ce que la chaîne est, ce qu'elle donne, ce qu'elle interdit.**
Script `matter/rebuild/ds_chain_of_links.py`, 6/6.
*A. La chaîne est la corde.* Fréquences exactes d'une chaîne ouverte : ω_n = (2T₀/m) sin(nπ/2M), vérifiées par action
directe sur les vecteurs propres (résidu 6·10⁻¹⁴). Pour n petit devant M les niveaux sont équidistants,
M² = N/α′ avec α′ = 1/(2πσ) = 0,8595 GeV⁻² : la pente de R120, premier niveau à 1079 MeV. À refaire à la main (unités
T₀/m) : 2 maillons, √2 ; 3 maillons, 1 et √3 ; 4 maillons, 0,765, 1,414, 1,848.
*B. L'ordonnée à l'origine est l'énergie de point zéro de la chaîne.* Somme exacte M[cot(π/4M) − 1] = 4M²/π − M −
π/12 − π³/(2880M²) − … (vérifiée numériquement jusqu'au quatrième terme). Le terme en M² (énergie propre de chaque
maillon) et le terme en M (énergie des deux bouts) demandent deux contre-termes ajustés ; le terme constant donne
a = (D − 2)/24 : **le 1/12 qui condamnait la corde à quatre dimensions (R127 B) est l'énergie de Casimir de la
chaîne**, et 1 à vingt-six dimensions. Chaîne supersymétrique : 8 modes bosoniques et 8 fermioniques de mêmes
fréquences, tout s'annule, état fondamental sans masse (R128 A).
*C. Un nombre fini de maillons brise l'invariance de Lorentz.* Au niveau 2, un quantum du mode 2 et deux quanta du mode
1 doivent avoir la même énergie pour former un seul multiplet de rotation (2 + 3 = 5 états à quatre dimensions,
24 + 300 = 324 à vingt-six) ; or ω₂/2ω₁ = cos(π/2M) : écart 29 % pour 2 maillons, 4,9 % pour 5, 1,2·10⁻⁴ pour 100.
Des maillons de la taille des longueurs de la base : 5,5 par fermi avec ℓ_s = 0,183 fm, 1,2 avec ℓ₁(9) = 0,813 fm,
soit un écart de 5 % ou aucun mode interne. L'isotropie de l'inertie du nucléon, vérifiée à 10⁻²⁹ près (ordre de
grandeur, de mémoire), exigerait plus de 3,5·10¹⁴ maillons par nucléon, des maillons 6·10¹³ fois plus fins que ℓ_s.
**Maillon de taille finie : EXCLU.** Même cause que R123 et R124 : une structure discrète de taille finie fixe un
repère et un axe.
*D. Dipôles et jonction.* Un maillon est une matrice élémentaire E_ab, une charge sur le support a et la charge opposée
sur b ; E_ab E_cd = E_ad si b = c, zéro sinon (81 produits vérifiés) : la chaîne est un produit de matrices, les
charges voisines s'annulent, il reste un plus et un moins aux bouts ; la jonction bout à bout est une concaténation,
et le nombre de maillons se conserve (P⁺). Mais ce nombre dépend du repère : un proton du LHC (6,8 TeV) porte 14 500
fois plus de maillons que le même proton au repos. Le maillon n'est pas un constituant que l'on compte, c'est une
tranche d'impulsion aussi fine qu'on veut.
*E. La chaîne est une échelle LC.* Cellule (L, C) ↔ (masse du maillon, ressort de raideur 1/C) : même dispersion
(2/√(LC)) sin(θ/2), même impédance √(L/C). Pour la corde, l'impédance de la chaîne est la tension T₀, indépendante de
la finesse des maillons, et la coupure 2T₀/m part à l'infini. Deux cordes de même tension sont deux lignes adaptées :
l'idée d'origine de la CD, le vide comme lignes adaptées, est sur le feuillet la chaîne de maillons elle-même
(R127 E).
*F. Où vivent les maillons.* Dans les D − 2 dimensions transverses : 8 = 2 visibles + 6 cachées à dix dimensions ; la
troisième dimension visible est portée par le nombre de maillons. Dans les six dimensions cachées les ressorts suivent
la forme du Calabi-Yau, sans expression connue (R130).
**Verdict : la chaîne de maillons est une écriture connue de la corde, exacte à la limite d'un nombre infini de
maillons (IDENTITÉ). Le filament dipolaire y a sa place exacte : le maillon est un dipôle, la chaîne un
fil, la jonction une mise bout à bout, l'échelle LC son circuit. Elle n'apporte aucun nombre nouveau ; elle retrouve
la pente et l'ordonnée à l'origine ; un maillon de la taille d'une longueur de la base est EXCLU.**
*Sources, données de mémoire, à vérifier :* R. Giles et C. B. Thorn, Phys. Rev. D 16, 366 (1977) ; I. Klebanov et
L. Susskind, Nucl. Phys. B 309, 175 (1988) ; C. B. Thorn, hep-th/9405069 ; O. Bergman et C. B. Thorn, Phys. Rev. D 52,
5980 (1995) ; H. Blöte, J. Cardy et M. Nightingale, Phys. Rev. Lett. 56, 742 (1986) ; M. Smiciklas et al., Phys. Rev.
Lett. 107, 171604 (2011).

**Décision (22 novembre 2026) : le maillon infiniment fin.** Après R131, le maillon infiniment fin est retenu. C'est la
limite continue de la chaîne : le nombre de maillons M tend vers l'infini et la part m de chacun vers zéro, à impulsion
P⁺ = Mm fixée.

**R132 — Le maillon infiniment fin : la limite continue de la chaîne, ses conditions, ce qu'elle laisse.**
Script `matter/rebuild/ds_fine_link_limit.py`, 6/6.
*A. La limite existe.* L'écart du mode n de la chaîne à celui de la corde vaut 1 − sin(x)/x, x = nπ/2M, soit
n²π²/(24M²) : il est divisé par 100 quand M est multiplié par 10. La brisure de R131 C s'éteint comme 1/M².
*B. Elle n'est invariante de Lorentz qu'en dimension critique.* Le premier niveau a D − 2 états, ceux d'un vecteur
sans masse (un vecteur massif en demande D − 1) : sa masse doit être nulle. Avec l'ordonnée de la chaîne (R131 B),
α′M² = 1 − (D − 2)/24, nul si et seulement si D = 26. Avec un fermion de feuillet par dimension (modes demi-entiers,
dont la somme de chaîne a pour terme constant +π/24, vérifié), a = (D − 2)/16 et α′M² = 1/2 − (D − 2)/16, nul si et
seulement si D = 10. Le coefficient d'anomalie de l'algèbre de Lorentz, m[1 − (D − 2)/24] + (1/m)[(D − 2)/24 − a],
s'annule pour tout m dans le cas (26, 1) seulement, et son second crochet est nul en toute dimension avec l'ordonnée
propre de la chaîne. À quatre dimensions : premier niveau à 1033 MeV, 2 états pour 3 requis, le résultat de R127 B.
**Le choix de dix dimensions (R128) devient une conséquence : DÉRIVÉ (classique, Goddard, Goldstone, Rebbi et Thorn
1973 ; Brink et Nielsen 1973).** Portée : corde fondamentale, valable à toute longueur ; une corde effective, longue
devant ℓ_s, reste permise à quatre dimensions (R127 B).
*C. Les contre-termes.* Par dimension, en unités de la tension : boson seul, 4M²/π − M − π/12 ; boson et fermion à
modes demi-entiers, −M − π/8 (l'énergie propre des maillons s'annule, vérifié) ; boson et fermion de mêmes fréquences,
0. Pour la chaîne bosonique la compensation doit être exacte à π²/(48M²) près, soit 1,7·10⁻³⁰ pour 3,5·10¹⁴ maillons,
et rigoureuse à la limite. Le maillon infiniment fin demande deux contre-termes ajustés exactement, ou la
supersymétrie, qui les rend inutiles.
*D. Le dipôle continu.* N dipôles bout à bout de charge q sur une longueur L : moment total qL pour tout N, charges
intérieures nulles, potentiel identique à celui des deux charges de bout (vérifié jusqu'à N = 2000). Le moment de
chaque maillon, qL/N, tend vers zéro. Le filament dipolaire est une ligne uniformément polarisée, de polarisation
linéique q, à charges liées aux deux bouts seulement : le dipôle élémentaire n'a ni taille ni moment propres.
*E. La taille du fil.* Écart quadratique moyen d'un maillon au centre, par dimension transverse : α′(ln M + c), avec
c = γ + ln(4/π) = 0,8188 (constante d'Euler ; vérifié jusqu'à 10⁵ maillons). Il croît comme le logarithme du nombre
de maillons et diverge à la limite : un fil aux maillons infiniment fins est infiniment étalé, et ce que l'on en voit
dépend de la résolution. Avec la tension de la base, α′ = 0,0335 fm² par facteur e ; de mille à 10³⁰ maillons, 0,51 à
1,53 fm par dimension : l'ordre de grandeur d'un hadron, sans valeur définie (règle 4 : pas une trouvaille). C'est la
loi du rétrécissement de Regge, B = B₀ + 2α′ ln s avec 2α′ = 1,72 GeV⁻², et de l'élargissement logarithmique du tube
de flux, w² = (D − 2)α′ ln(R/R₀), 0,067 fm² par facteur e à quatre dimensions. Le seul nombre qui y entre est la
tension, déjà confrontée en R119 et R120.
*F. Les longueurs.* Il ne reste aucune taille d'élément. ƛ_e est une masse mesurée ; ℓ₁(3) et ℓ₁(9) sont construites
sur elle avec les entiers posés ; la seule longueur tirée de la tension est ℓ_s = ℓ₁(9)/(π√2) = 0,1829 fm (identité),
amplitude des vibrations et non taille d'un maillon : chaque mode n ajoute α′/n à la taille. Paramètres du fil : la
tension et la probabilité de jonction ; le reste vient de R128 à R130.
**Verdict : le maillon infiniment fin est la corde continue (IDENTITÉ). La limite n'est cohérente, pour une corde
valable à toute longueur, qu'à dix dimensions avec des fermions (DÉRIVÉ, classique). Elle ne laisse aucun élément à
caractériser : dans cette lecture, la question d'origine du projet reçoit sa réponse, il n'y a pas d'élément, et le
rapport D/r = 2 cosh π de la CD d'origine n'y a pas de place. Le fil est fixé par sa tension seule. Aucun nombre
nouveau.**
*Sources, données de mémoire, à vérifier :* P. Goddard, J. Goldstone, C. Rebbi et C. B. Thorn, Nucl. Phys. B 56, 109
(1973) ; L. Brink et H. B. Nielsen, Phys. Lett. B 45, 332 (1973) ; M. Karliner, I. Klebanov et L. Susskind, Int. J.
Mod. Phys. A 3, 1981 (1988) ; M. Lüscher, G. Münster et P. Weisz, Nucl. Phys. B 180, 1 (1981).

**Décision (22 novembre 2026) : la corde effective.** Après R132 (une corde valable à toute longueur exige dix
dimensions ; seule une corde effective, longue, reste permise à quatre), la corde effective est retenue. Définition
retenue : le filament est une corde effective à quatre dimensions, la description des tubes de flux longs devant la
longueur de corde (Lüscher et Weisz ; Polchinski et Strominger 1991), avec la tension de la base. C'est le chemin B de
la feuille de route ; R133 en fait le premier calcul (B1), comme audit : il reste à refaire par l'auteur (règle 1).

**R133 — La corde effective à quatre dimensions : son domaine, le calcul B1, la tension.**
Script `matter/rebuild/ds_effective_string.py`, 6/6.
*A. La corde tournante à extrémités massives.* σℓ = mγ²β² ; par bras, E = γm + σℓ arcsin(β)/β et
J = γmβℓ + σℓ²[arcsin β − β√(1 − β²)]/(2β²). Condition aux extrémités vérifiée à 10⁻¹⁵ ; limite sans masse
J = E²/(2πσ), soit R120 ; des extrémités massives réduisent J à masse donnée, donc la pente ajustée monte quand on
les ajoute.
*B. Ajustements.* J = J_classique(M ; α′, m₁, m₂) + ordonnée ; masses d'extrémité 60 MeV (u, d) et 220 MeV (s) ; deux
pondérations (erreur égale en J, erreur relative égale en M²). Pente par famille, avec masses : ρ/a 0,896–0,901 ;
ω/f 0,904–0,923 ; K* 0,868–0,883 ; φ 0,897–0,906 ; π/b 0,816–0,836 ; η/h 0,737–0,750 ; N 0,964–0,993 ; Δ 0,924–0,929.
Pente commune des six familles de mésons, masses et poids M² : **α′ = 0,883 ± 0,014 GeV⁻²**, à 0,2 % de la valeur
publiée par Sonnenschein et Weissman, 0,884 (citée de mémoire) : la cible de 2 % de la feuille de route est atteinte.
*Note de méthode :* la première version comparait la valeur publiée aux quatre familles vecteur et tenseur seules
(0,892 à 0,903, écart 0,9 à 2,1 %) ; la valeur publiée porte sur six familles ; refait avec six. Trois seuils de
contrôle écrits avant le calcul ont été remplacés par les nombres obtenus, et une inégalité fausse corrigée (le rayon
de Sommer d'Arvis est plus petit que celui de Lüscher, pas plus grand).
*C. La base contre les trajectoires.* La pente « universelle » varie de 20 % d'une famille à l'autre (0,74 à 0,92),
soit √σ de 415 à 465 MeV. Huit variantes d'ajustement global (quatre ou six familles, deux pondérations, avec ou sans
masses) : α′ de 0,853 à 0,903, √σ de 419,9 à 432,0 MeV. La base, α′ = 0,8595 et √σ = 430,3 MeV, est dans cette
enveloppe. Avec les six familles et les masses elle est à 0,4 et 1,7 écart type ; avec les seules familles vecteur et
tenseur elle est trop basse en α′ de 3,7 et 4,8 %, à 2,0 et 4,2 écarts types. **Les trajectoires ne tranchent pas.
Nuance à R120 :** son « en tension, −3 à −10 % » comparait la base aux familles ρ/a, N et Δ sans masses d'extrémité ;
sur l'ensemble des familles la base est compatible.
*D. Le domaine.* Rayon d'Arvis r_c = √(π/6σ) = 0,332 fm ; le développement est en (r_c/L)². Longueur des états avec
la tension de la base : ρ 0,45 fm (1,4 r_c, paramètre 0,54), φ 0,41 fm, nucléon 0,56 fm (1,7 r_c, 0,35), Δ 0,76 fm,
a₂ 0,82 fm, ρ₃ 1,07 fm, a₄ 1,26 fm (3,8 r_c, 0,07), a₆ 1,59 fm. La corde statique casse vers 1,25 fm (réseau, de
mémoire), où elle stocke 1173 MeV : fenêtre de 0,33 à 1,25 fm, un facteur 3,8. Le ρ et le nucléon sont au bord du
domaine ; la corde effective est fiable aux grands moments cinétiques. **La « part statique » de la base, corde à
J = ½ (R120 A), n'est donc pas contrôlée.**
*E. Ce qui ne dépend d'aucun nombre de la CD.* Terme de Lüscher −πħc/(12r) = −51,7 MeV·fm/r. Échelle de Sommer,
r²V′(r₀) = 1,65 : pour la corde seule r₀√σ = √(1,65 − π/12) = 1,178 ; avec la tension de la base r₀ = 0,540 fm
(Lüscher) ou 0,515 fm (Arvis), où (r_c/r₀)² = 0,38 ; le réseau donne r₀ = 0,472 fm (FLAG, de mémoire) et
√σ = 445 ± 7 MeV, soit r₀√σ = 1,064. La seconde échelle du réseau, r₁ (valeur 1,0), n'existe pas pour la corde
d'Arvis, dont r²V′ ne descend pas sous 1,36. À 0,5 fm le potentiel mesuré n'est pas celui d'une corde seule : la
tension extraite dépend de la fenêtre. C'est l'objet de B2, non fait ici faute de tables de réseau.
*F. La tension de la base entre deux mesures.* √σ = m_e·3^(2π+1)/(2√π) = 430,3 MeV : identité, sans mécanisme, et
R126 a montré que cet accord n'est pas significatif. Trajectoires, enveloppe des huit variantes : 426,0 ± 6,1 MeV ;
réseau à quarks dynamiques : 445 ± 7 MeV (R119). Base − trajectoires = +4,3 MeV (0,7 écart type) ; réseau − base =
+14,7 MeV (2,1) ; réseau − trajectoires = +19,0 MeV (2,1). **Aucun écart n'atteint trois écarts types.**
*Raccord avec R128.* La corde effective est la partie horizontale d'une corde fondamentale au fond d'une géométrie
déformée ; les masses d'extrémité y sont ses segments verticaux (Sonnenschein). Les deux lectures se raccordent par
le facteur de déformation de R128 E.
**Verdict : la corde effective est cohérente à quatre dimensions ; c'est la théorie établie des tubes de flux
(IDENTITÉ avec le chemin B). Elle ne couvre que les hadrons, dans une fenêtre de 0,33 à 1,25 fm, et le ρ et le
nucléon sont à son bord : elle ne reconstruit ni les leptons, ni le photon, ni la gravité. Le seul nombre de la CD y
est la tension, dans l'enveloppe des trajectoires et à deux écarts types sous le réseau : NI CONFIRMÉE NI EXCLUE, et
sans mécanisme. La question B3, les deux tensions sont-elles la même, n'est pas tranchée : le budget d'erreur est
dominé par le choix des familles.** Restent à faire : B1 par l'auteur, B2 avec des tables de réseau, et la recherche
bibliographique de B3.
*Sources.* Masses : PDG 2024 pour ρ/a, N et Δ (valeurs de R120) ; les autres états de mémoire, à vérifier. De
mémoire, à vérifier : J. Sonnenschein et D. Weissman, JHEP 08 (2014) 013, arXiv:1402.5603, et JHEP 02 (2015) 147 ;
J. Polchinski et A. Strominger, Phys. Rev. Lett. 67, 1681 (1991) ; M. Lüscher et P. Weisz, JHEP 07 (2002) 049 ;
J. F. Arvis, Phys. Lett. B 127, 106 (1983) ; R. Sommer, Nucl. Phys. B 411, 839 (1994) ; FLAG, r₀ = 0,472(5) fm ;
brisure de corde : G. Bali et al., Phys. Rev. D 71, 114513 (2005).

**Délégation (22 novembre 2026).** Après R133, la tension du réseau est retenue. À partir de cette date les choix de
physique sont faits par l'assistant, consignés avec leur raison, et révocables par l'auteur. Choix faits ce jour :
1. *La tension.* Dans la corde effective, la tension est celle que le réseau mesure, √σ = 445 ± 7 MeV. Raison : la
   tension d'une corde longue est par définition la pente du potentiel statique à grande distance, et le réseau la
   mesure directement ; la formule de la base n'a pas de mécanisme et son accord n'est pas significatif (R126) ; la
   pente des trajectoires dépend de la famille à 20 % près (R133). La formule de la base est retirée comme
   prédiction de la tension et gardée au registre comme pièce d'histoire.
2. *Les deux lectures et leur rôle.* La supercorde à dix dimensions sur un Calabi-Yau (R128 à R132) est un objet
   d'étude, sans revendication (chemin A). Tout calcul confronté à des mesures se fait dans la corde effective à
   quatre dimensions (R133, chemin B).
3. *La table des hadrons de la base.* Elle n'est pas remise à l'échelle de la nouvelle tension : ce serait de la
   numérologie. L'identité « part statique = corde à J = ½ » est marquée non contrôlée.
4. *La suite.* Avant tout calcul sur B3, chercher si la réponse est publiée (critère d'arrêt de la feuille de
   route) : fait partiellement en R135. Aucune nouvelle adoption n'est faite : chaque choix supplémentaire serait une
   paramétrisation.
Hors délégation, et inchangés : la publication (décision du 4 octobre), le dépôt (décision du 22 novembre), la mention
publique, le calendrier, et la règle 1 de la feuille de route, selon laquelle l'auteur refait lui-même ce qu'il
revendique.

**R134 — La tension du réseau à la place de celle de la base : ce que le remplacement change.**
Script `matter/rebuild/ds_lattice_tension.py`, 6/6 (il réutilise le solveur de R133).
*A. Les constantes.* √σ = 445 ± 7 MeV : σ = 0,1980 ± 0,0062 GeV², α′ = 0,8037 ± 0,0253 GeV⁻², longueur de corde
0,1769 fm, rayon d'Arvis 0,321 fm, 1004 ± 32 MeV par fermi (base : 938), 1254 MeV stockés à 1,25 fm.
*B. La formule de la base.* √σ = m_e·3^(p+1)/(2√π) donne 430,3 MeV pour p = 2π ; 445 ± 7 MeV demande
p = 6,314 ± 0,014 : 2π est à 2,1 écarts types, le bord de la fenêtre des leptons (6,2758 à 6,2926, R55) à 1,5. Un seul
exposant ne sert pas à la fois les rapports des leptons et la tension mesurée. **La formule est retirée comme
prédiction de la tension.**
*C. Les trajectoires avec la tension du réseau.* α′ = 0,804 ± 0,025 GeV⁻² contre 0,883 ± 0,014 (six familles) et
0,903 ± 0,011 (familles vecteur et tenseur) : trop faible de 8,9 % et 11,0 %, à 2,7 et 3,6 écarts types. Tours de Regge
depuis l'état le plus bas : ρ +3,0, +4,1, +5,8 % (base : +0,8, +1,3, +2,8) ; N +8,9, +7,6 % ; Δ +3,7, +5,3 %. Des masses
d'extrémité aggravent l'écart. **L'écart passe du côté des spectres et grandit.**
*D. Le bilan commun.* Trajectoires 426,0 ± 6,1 MeV, réseau 445 ± 7 MeV : meilleure valeur commune 434,2 ± 4,6 MeV ;
χ² de 4,2 au minimum, 4,9 à la valeur de la base, 9,8 à celle du réseau. Les deux mesures diffèrent de deux écarts
types quelle que soit la valeur retenue : le choix ne les réconcilie pas, il dit laquelle on croit.
*E. La « part statique ».* Corde à J = ½ : 763 MeV avec la tension de la base, 789 ± 12 MeV avec celle du réseau (dans
la fenêtre de 770 à 813 MeV exigée par le moment du proton) ; avec le terme de Lüscher 723 MeV, hors fenêtre ; sa
longueur, 0,50 fm, vaut 1,6 rayon d'Arvis, paramètre de développement 0,41 : hors domaine. L'identité n'est pas
reportée, et aucune autre ligne de la table des hadrons n'est remise à l'échelle.
*F. Le compte.* Tension mesurée, masses d'extrémité et ordonnées ajustées, terme de Lüscher et forme du potentiel
universels : **dans la corde effective il ne reste aucun nombre propre à la CD.**
**Verdict : la tension du réseau est le bon choix pour une corde longue. Il retire à la CD son dernier nombre dans
cette lecture, et il déplace l'écart du côté des spectres, où il passe de 0,7 à 3 écarts types. La question B3 en sort
plus nette : pourquoi la pente des trajectoires dépasse-t-elle de 9 à 11 % celle que donne la tension statique ?**

**R135 — Question B3, état de la littérature au 22 novembre 2026.**
Script `matter/rebuild/veille_b3.py`, 6/6. Recherche partielle, huit requêtes ; les articles n'ont pas été lus, les
nombres viennent des extraits renvoyés par la recherche.
*A. Côté spectres.* Badalian et Bakker (2019) : pente de la trajectoire dominante 2πσ = 1,13(1) GeV², soit
σ = 0,180(2) GeV² et √σ = 424,1 ± 1,9 MeV ; compatible avec l'enveloppe de R133, 426,0 ± 6,1 MeV. Une revue de réseau
donne 420 à 440 MeV pour la tension tirée des trajectoires.
*B. Côté réseau.* Bulava, Knechtli, Koch, Morningstar et Peardon (2024), 2+1 saveurs, masses physiques :
√σ = 445(3)(6) MeV, valeur confirmée. Écart aux spectres : 20,9 MeV, soit 3,0 écarts types avec l'erreur publiée des
spectres et 2,1 avec l'enveloppe de R133. En pente : 2πσ = 1,244 ± 0,038 GeV² pour le réseau, 10 % au-dessus de 1,13.
*C. Brisure de la corde.* 1,22 fm pour les quarks légers et 1,29 fm pour l'étrange (même source) : la valeur de
1,25 fm prise de mémoire en R133 est confirmée.
*D. Échelles de Sommer.* r₁ = 0,3127(30) fm (FLAG 2021, 2+1 saveurs) ; r₀ = 0,474(14) fm (FLAG 2021, 2+1+1) ; mesure
de 2024, r₁ = 0,3104(33) fm et r₀/r₁ = 1,522(13), soit r₀ = 0,472 fm : la valeur prise de mémoire en R133 est
confirmée. r₀√σ = 1,069 ± 0,035, à 3,1 écarts types de la valeur 1,178 d'une corde seule.
*E. Baryons.* Pente universelle publiée 0,95 GeV⁻² (Sonnenschein et Weissman 2015), confirmée ; celles de R133 en
sont à moins de 5 %. La pente des mésons, 0,884 GeV⁻², et les masses d'extrémité de 60 et 220 MeV restent citées de
mémoire : la recherche ne les a pas confirmées.
*F. Mécanismes publiés.* L'aplatissement du potentiel par la création de paires abaisse les pentes des trajectoires
(Badalian et Bakker 2019) ; les corrections quantiques de la corde tournante à extrémités massives déplacent
l'ordonnée et non la pente (Sonnenschein et Weissman 2018). Aucune source trouvée ne confronte directement la tension
de 2024 aux pentes de Regge.
**Verdict : B3 n'est pas tranchée dans ce que la recherche a trouvé. L'écart vaut 21 MeV, deux à trois écarts types
selon le budget d'erreur du côté des spectres, que R133 a montré dominé par le choix des familles. Le seuil de trois
écarts types de la feuille de route n'est pas franchi de façon robuste. Une piste publiée, l'aplatissement du
potentiel, est à lire avant tout calcul.**
*Sources (recherche du 22 novembre 2026).* J. Bulava et al., Phys. Lett. B 854 (2024) 138754, arXiv:2403.00754 ;
A. M. Badalian et B. L. G. Bakker, arXiv:1901.10280 ; J. Sonnenschein et D. Weissman, JHEP 08 (2014) 013,
arXiv:1402.5603, JHEP 02 (2015) 147 et JHEP 06 (2018) 148, arXiv:1801.00798 ; FLAG Review 2021, arXiv:2111.09849, et
FLAG Review 2024, arXiv:2411.04268.

**Note (22 novembre 2026) : lecture à la source, tentée et bloquée.** Choix délégué : lire les articles avant tout
calcul sur B3. Les sites des articles et des tables n'étaient pas ouverts dans les réglages réseau de la session ;
l'ajout de arxiv.org et pdg.lbl.gov à l'environnement a été approuvé, mais la lecture des pages échoue encore dans
la session en cours, et le téléchargement direct a été refusé par le mode automatique : il n'a pas été contourné. Trois
recherches approfondies n'ont pas renvoyé les nombres détaillés. Restent donc cités de mémoire : la pente
0,884 GeV⁻² et les masses d'extrémité de 60 et 220 MeV (R133 B), les paramètres du potentiel de Bulava et al., les
masses PDG des familles autres que ρ/a, N et Δ. Acquis par les résumés : chez Badalian et Bakker (arXiv:1901.10280),
l'auto-énergie donne des trajectoires linéaires, la correction de corde abaisse la pente orbitale, et l'aplatissement
du potentiel abaisse les pentes radiale et orbitale d'environ 30 % par rapport au potentiel linéaire ; l'ordonnée vaut
0,51(1) GeV². Le sens et l'ordre de grandeur sont ceux qu'il faut pour les 9 à 11 % de R134 : la piste est sérieuse,
non vérifiée. Références repérées pour B2 : « The determination of potential scales in 2+1 flavor QCD »
(arXiv:2412.10215) ; PoS(LATTICE2024)390 sur la structure du tube de flux en QCD complète.

**Téléchargement depuis arXiv autorisé (22 novembre 2026).** Quatre articles ont été téléchargés depuis arxiv.org et
lus : Sonnenschein et Weissman, arXiv:1402.5603 et arXiv:1801.00798 ; Bulava et al., arXiv:2403.00754 ; Badalian et
Bakker, arXiv:1901.10280. L'autorisation ne porte que sur arXiv : les tables du PDG n'ont pas été téléchargées.

**R136 — Le calcul B1 refait à l'identique de l'article de 2014, lu à la source, et ce que la lecture corrige.**
Script `matter/rebuild/ds_b1_reproduction.py`, 6/6. Masses de la table 8 de l'article ; mesure d'écart de l'article,
χ² = (1/(N − 1)) Σ((M² − E²)/M²)², E étant la masse calculée de l'état.
*A. Ajustements linéaires.* Les neuf trajectoires publiées (π/b, ρ/a, η/h, ω/f, K*, φ, D, D_s*, Ψ), refaites : pentes à
0,71 % près au pire, ordonnées à 0,02 près, χ² retrouvés (ρ/a : 9,90 publié, 9,87 refait ; π/b : 7,99 et 8,00). La
trajectoire η/h sans l'η : 0,745 publié, 0,746 refait.
*B. Ajustements à extrémités massives.* Huit ajustements aux masses publiées, refaits : ρ/a à 65 MeV, 0,896 publié et
0,895 refait ; K* à 60 et 220 MeV, 0,885 et 0,886 ; φ à 400 MeV, 1,078 et 1,076 ; D à 80 et 1640 MeV, 1,073 et 1,073 ;
écart maximal 1,5 % (Ψ), ordonnées à 0,005 près.
*C. Ajustement universel.* Neuf trajectoires, 38 états, masses fixées à 60, 220 et 1500 MeV, une pente et neuf
ordonnées. Publié : α′ = 0,884 GeV⁻², χ² = 13,13·10⁻⁴. Refait : **α′ = 0,8848, χ² = 13,13·10⁻⁴**, les neuf ordonnées à
0,01 près, et les 38 masses calculées de la table 8 à 3,7 MeV près (1,1 MeV en moyenne). L'ordonnée publiée du D_s*,
−0,39, diffère de 1,00 exactement de l'ordonnée refaite avec J : elle est donnée dans la convention du moment orbital
(table 4 de l'article). **La cible de la feuille de route, reproduire à 2 %, est atteinte à 0,1 %, contre des nombres
lus à la source.**
*D. Rectificatifs de R133 et R135.* (1) L'ajustement universel porte sur neuf trajectoires, dont trois avec un quark
charmé, et garde l'η ; R133 écrivait « six familles, comme l'article ». Avec les états de l'article, les six familles
légères et étranges donnent à elles seules 0,884 : le nombre de R133 tient, sa description était inexacte. (2) La masse
d'extrémité du charme est 1500 MeV. (3) 0,884 GeV⁻², 60 et 220 MeV, cités de mémoire, sont confirmés. (4) La pente
universelle des baryons, 0,95, reste confirmée par recherche seulement.
*E. La tension dans l'ajustement universel refait.* Erreur commune ajustée pour que le χ² par degré de liberté vaille 1
(28 degrés de liberté) : α′ = 0,885 ± 0,010 GeV⁻², soit **√σ = 424,1 ± 2,5 MeV pour les spectres**, la valeur de
Badalian et Bakker (424,1 ± 1,9). Pente fixée à celle de la base : χ² multiplié par 1,22, **2,5 écarts types**. Pente
fixée à celle du réseau : χ² multiplié par 3,62, 8,6 écarts types d'ajustement, **2,9 avec l'erreur du réseau**. La
base est en tension modérée, pas exclue ; cela précise R133 C, qui donnait 0,2 à 4,2 selon les variantes.
*F. Côté réseau, lu à la source.* Bulava et al. décrivent les niveaux par un modèle à trois états dont le potentiel
est V₀ + σr + γ/r, avec γ = −0,434(11) au point physique, soit 1,66 fois le terme d'une corde seule (−π/12). σt₀ =
0,1061(7)(20) avec √t₀ = 0,1443(7)(13) fm : √σ = 445(3)(6) MeV. Échelles de Sommer de ce potentiel : r₀ = 0,489 fm
(réseau 0,472 à 0,474), r₁ = 0,333 fm (réseau 0,3127). Brisure au point physique : 1,211(7)(11) fm pour les quarks
légers, 1,336(7)(12) fm pour l'étrange. L'article cite deux autres déterminations : 467(7) et 482(7) MeV à 2+1+1
saveurs, selon le type d'ajustement de Cornell du potentiel sous 1 fm, et, en jauge pure, σt₀ de 0,143 à 0,159, soit
517 à 545 MeV. **La « tension du réseau » dépend de sa définition : 445 à 482 MeV avec des quarks dynamiques.** Le
choix de R134, 445 ± 7 MeV, est maintenu : c'est la tension de l'état de corde non brisée dans un modèle qui traite
la brisure ; les ajustements de Cornell sous 1 fm mêlent la corde et l'échange de gluons.
*G. La piste publiée, lue.* Badalian et Bakker travaillent dans un autre cadre, un hamiltonien de corde relativiste où
un potentiel linéaire donne une pente 8σ et non 2πσ. Ils gardent σ = 0,18 GeV², tirée de la pente des trajectoires,
et ne la comparent pas à la tension du réseau. Leur aplatissement, σ(r) = σ(1 − γf(r)) à partir de 1,2 à 1,4 fm avec
γ de 0,40 à 0,45, abaisse les masses jusqu'à 300 MeV pour les états 3P et 3D ; la correction de corde abaisse la
pente orbitale de 5 à 10 % ; l'auto-énergie donne la linéarité et l'ordonnée. **Ce n'est pas une réponse à B3 :** le
mécanisme va dans le bon sens et a la bonne taille (il faudrait abaisser a₄ de 90 à 115 MeV avec la tension du
réseau), mais il n'a pas été appliqué à la corde tournante avec la tension de 2024.
**Verdict : B1 est fait et vérifié contre la source, à 0,1 %. La tension des spectres vaut 424 ± 2,5 MeV ; celle de la
base, 430,3 MeV, en est à 2,5 écarts types ; celle du réseau, 445 ± 7 MeV, à 2,9, et jusqu'à 482 MeV selon sa
définition. B3 n'est pas tranchée, et se pose des deux côtés : quelle tension le réseau mesure-t-il, et quel
mécanisme abaisse les états de grand moment cinétique.** Restent à faire : B2, avec les tables de niveaux du réseau,
et l'application de l'aplatissement à la corde tournante.

**Téléchargement depuis le PDG autorisé (22 novembre 2026).** Téléchargés depuis pdg.lbl.gov et lus : les tables de
synthèse des mésons et des baryons, édition 2026 (F. Takahashi et al., Particle Data Group, Int. J. Mod. Phys. A 41,
2630011 (2026)), et les fiches de ρ₅(2350), f₆(2510), K₅*(2380) et des « autres états ».

**R137 — Les masses du PDG 2026 lues à la source : contrôle des valeurs citées de mémoire, mise à jour de
l'ajustement.** Script `matter/rebuild/ds_pdg2026_update.py`, 5/5 (il réutilise le calcul de R136).
*A. Contrôle.* Trente et un états que R120 et R133 citaient de mémoire, comparés aux tables : vingt-huit identiques ;
hors Δ(2420), écart maximal 0,21 MeV. Neuf états ne sont pas dans la table de synthèse et ont été lus dans les
fiches : ρ₅(2350) 2330 ± 35, a₆(2450) 2450 ± 130, f₆(2510) 2470 ± 50, K₅*(2380) 2382 ± 14 ± 19, b₃(2030) 2032 ± 12,
π₄(2250) 2250 ± 15, h₃(2025) 2025 ± 20, η₄(2330) 2328 ± 38, ω₅(2250) 2250 ± 70 MeV.
*B. Corrections.* (1) **Δ(2420) 11/2⁺ : la masse de Breit-Wigner est estimée de 2300 à 2600 MeV, soit environ 2450 ;
R120 et R133 prenaient 2420.** (2) K*(892) chargé : 891,88 ± 0,23 MeV et non 891,67. (3) f₂′(1525) : 1517,3 et non
1517,4, sans effet.
*C. L'ajustement universel avec les masses de 2026.* Mêmes neuf familles et mêmes états que l'article de 2014. Les
masses ont bougé de 29 MeV au plus en douze ans (a₄, de 1996 à 1967 MeV ; l'état 1⁺⁺ du charmonium, +17 MeV).
Masses de 2014 : α′ = 0,8848 ± 0,0104, χ² = 13,13·10⁻⁴, √σ = 424,1 ± 2,5 MeV. Masses de 2026 : **α′ = 0,8866 ± 0,0106,
χ² = 13,52·10⁻⁴, √σ = 423,7 ± 2,5 MeV** ; les neuf ordonnées sont inchangées à 0,01 près. Déplacement : 0,1 écart type.
*D. La tension.* Pente fixée à celle de la base : 2,6 écarts types d'ajustement. Pente fixée à celle du réseau : 8,6,
et 3,0 avec l'erreur du réseau (445 − 423,7 = 21,3 MeV pour ± 7,2). L'écart entre spectres et réseau touche le seuil de
trois écarts types de la feuille de route, sans le franchir de façon établie : l'erreur des spectres est une erreur
commune ajustée, et celle du réseau ne compte pas la dépendance à la définition (445 à 482 MeV, R136 F).
*E. Les baryons.* Avec 2450 MeV la pente de la famille du Δ passe de 0,922 à 0,892 GeV⁻² : elle rejoint celle des
mésons. **Rectificatif de R120 et de R133 :** seule la famille du nucléon reste au-dessus, à 0,955.
**Verdict : les valeurs citées de mémoire sont confirmées à 0,2 MeV près, sauf le Δ(2420), corrigé. Avec les masses
de 2026 la tension des spectres reste 424 ± 2,5 MeV ; la base est à 2,6 écarts types, le réseau à 3,0.** Il ne reste
plus de masse citée de mémoire dans R133 à R137, sauf l'état D₂(2740), pris à la valeur de l'article.

**Complément à R137 (22 novembre 2026) : la dernière masse relue.** La fiche du D₂(2740)⁰ a été lue dans l'édition 2026
du PDG : I(J^P) = ½(2⁻), **masse 2747 ± 6 MeV**, moyenne de deux mesures de LHCb (2737,0 ± 3,5 ± 11,2 en 2013 ;
2751 ± 3 ± 7 en 2020), état omis de la table de synthèse ; le spin et la parité ont été établis en 2020. L'article de
2014 prenait 2737 MeV, la première mesure. Avec 2747 MeV l'ajustement universel aux masses de 2026 donne
α′ = 0,8864 ± 0,0106 GeV⁻² et χ² = 13,50·10⁻⁴, au lieu de 0,8866 et 13,52 ; l'ordonnée de la famille du D passe
de −0,19 à −0,20 ; la tension des spectres reste 423,7 ± 2,5 MeV, la base à 2,6 écarts types et le réseau à 3,0.
Le script est à jour, 5/5. **Il ne reste aucune masse citée de mémoire ou reprise sans relecture dans R133 à R137.**

**Choix fait par délégation (22 novembre 2026) : appliquer la détente publiée à la corde tournante.** Raison : c'est
le calcul annoncé en R136 et dans la feuille de route, et la seule piste publiée pour l'écart de 21 MeV entre la
tension des spectres et celle du réseau. Mécanisme : le long d'un fil long, des paires de quarks légers apparaissent ;
le fil tire alors moins fort. Ce que la piste rapporterait si elle tenait : la question B3 tranchée, une seule tension,
celle du réseau, pour le potentiel statique et pour les spectres ; rien de propre à la CD. **Critère écrit avant le
calcul :** l'écart vaut 21 MeV, soit 3,0 écarts types (R137) ; la piste tient si la détente publiée le ramène sous 2 ;
sinon elle est exclue pour ce modèle, la corde tournante à extrémités massives de R136. Révocable.

**R138 — La détente du fil appliquée à la corde tournante : elle n'explique pas l'écart entre spectres et réseau.**
Script `matter/rebuild/ds_string_relaxation.py`, 8/8 (il réutilise R136 et R137 : mêmes neuf familles, mêmes 38 états,
masses du PDG 2026, masses d'extrémité 60, 220 et 1500 MeV, même mesure d'écart et même erreur commune).
*A. La fonction publiée, relue à la source* (Badalian et Bakker, éq. 51 à 54) : σ_f(r) = σ(1 − γf(r)), f = eˣ/(B + eˣ),
x = √σ(r − R₀) ; meilleur jeu γ = 0,40, B = 20, R₀ = 6,0 GeV⁻¹ = 1,18 fm, σ = 0,182 GeV². La détente commence à R₀, où
elle vaut γ/(B + 1) = 1,9 % ; 2,6 % à 1,33 fm, la longueur de l'a₄ ; 4,4 % à 1,6 fm ; 9 % à 2 fm ; 29 % à 3 fm. Les
« 40 à 45 % » sont la valeur atteinte au-delà de 3 fm. La force dV/dr tombe plus vite que la tension : 0,94 σ à
1,18 fm, 0,82 σ à 1,6 fm, 0,61 σ à 2 fm, un minimum de 0,18 σ à 2,9 fm, puis elle remonte vers 0,60 σ.
*B. Deux versions de la corde tournante.* Naïve : la force aux extrémités est σ_f(L). Cohérente : l'énergie d'un fil au
repos étant σ_f(L)·L, la force est sa dérivée ; l'équilibre de chaque bout devient mωβγ = T/γ + T′(L)∫√(1 − ω²r²)dr.
Contrôles : une rotation stationnaire doit vérifier dE/dJ = ω ; la version cohérente le fait à 4·10⁻⁸ près, la version
naïve s'en écarte de 0,3 % à 16 % entre 0,5 et 1,9 fm. À la limite statique la force centripète vaut 0,9999 dV/dL
(cohérente) et 1,124 dV/dL (naïve). **C'est la version cohérente qui traduit le potentiel publié ;** la naïve est
gardée comme borne.
*C. Contrôles du solveur.* Sans détente il redonne le calcul direct de R136 à 1·10⁻⁷ près et l'ajustement de R137 :
α′ = 0,8864 ± 0,0106 GeV⁻², χ² = 13,50·10⁻⁴, 423,7 ± 2,5 MeV ; écart au réseau 21,3 MeV, 2,97 écarts types.
*D. Fait nouveau : la branche stable a une fin (version cohérente).* Au-delà de 2,1 fm la force d'extrémité tombe plus
vite que 1/L³ : le moment cinétique décroît quand le fil s'allonge, et la rotation est instable (critère de Rayleigh).
À la tension du réseau et au meilleur jeu, le moment cinétique classique maximal vaut 5,70 pour deux quarks légers,
6,15 (léger et étrange), 6,64 (deux étranges), 7,90, 8,55 et 11,33 avec un ou deux quarks charmés, toujours entre 2,10
et 2,13 fm. Les états J = 6 en demandent 5,48. Selon le jeu : 6,21 (γ = 0,35), 5,32 (γ = 0,45), 3,84 (coin fort),
8,55 (coin faible). Avec le meilleur jeu, la trajectoire dominante des mésons légers s'arrête à J = 6, le plus haut
spin observé (a₆ et f₆, états absents de la table de synthèse du PDG). Ce n'est pas un résultat de la CD : aucun de
ses nombres n'y entre, et le profil est phénoménologique, ses auteurs écrivant que f(r) « can be rather arbitrary ».
*E. Ajustement au meilleur jeu publié.*

| | Tension demandée par les spectres | χ² | Dégradation | Écart de tension seul | Écart complet |
|---|---|---|---|---|---|
| Sans détente | 423,7 MeV | × 1 | 0 | 2,97 | 2,97 |
| Version naïve | 430,1 MeV | × 1,136 | 3,80, soit 1,95 écart type | 2,09 | 2,86 |
| Version cohérente | 434,2 MeV | × 1,231 | 6,45, soit 2,54 écarts types | 1,61 | 3,01 |

La dégradation est la hausse du χ² minimal, en unités de l'erreur commune. L'écart complet minimise sur la tension la
somme de la hausse du χ² et de l'écart à 445 ± 6,7 MeV ; sans détente il redonne les 3,0 de R137. Dans la version
cohérente, l'a₆ et le f₆ sont au bout de la branche (J classique 5,44). À la tension du réseau, la détente abaisse
l'a₄ de 2082 à 2058 MeV, pour 1967 mesurés : 24 MeV sur les 115 qu'il faudrait. **Rectificatif de R136 G :** le
mécanisme va dans le bon sens, il n'a pas « la bonne taille » pour la corde tournante ; les 30 % et les 300 MeV de
l'article valent dans son hamiltonien, dont la pente sans détente est 8σ. À noter, COÏNCIDENCE sans portée : dans la
version naïve la tension demandée, 430,1 MeV, est celle de la base, 430,3 MeV ; mais cet ajustement est moins bon que
l'ajustement sans détente, et la formule de la base n'a pas de mécanisme (R126).
*F. La fourchette publiée* (γ de 0,35 à 0,50, B de 15 à 25, R₀ de 5 à 8 GeV⁻¹). Écart complet : 2,82 et 2,83 pour
γ = 0,35 ; 2,91 (naïve) et 7,45 (cohérente, états J = 6 au bout de la branche) pour γ = 0,45 ; 2,84 et 2,83 au coin
faible ; 4,06 au coin fort (naïve), où la version cohérente n'a plus d'états J = 5 ni 6 (branche finie à 3,84). **Il
ne descend jamais sous 2,8.**
*G. Les spectres ne demandent pas de détente.* À tension libre, la dégradation croît avec γ dès la première valeur :
0,59 (γ = 0,10), 1,40, 2,47, 3,10, 3,80 et 4,58 (γ = 0,45) en version naïve ; 0,59, 1,44, 2,64, 3,42, 6,45 et 55 en
version cohérente. La tension demandée monte de 1,6 MeV par dixième de γ. À deux écarts types les spectres tolèrent
γ jusqu'à 0,41 (naïve) ou 0,36 (cohérente) : la valeur publiée, 0,40, est au bord.
*H. Le critère.* Écart complet : 2,86 et 3,01, pour un seuil de 2. Le critère écrit d'avance ne disait pas si la
dégradation compte ; les trois lectures sont donc données. La plus favorable, la tension seule : 2,09 (naïve) et 1,61
(cohérente). La plus stricte, la tension du réseau imposée sans son erreur : 6,5 et 6,4, contre 8,6 sans détente. Le
critère n'est atteint que dans la lecture qui ignore la perte d'ajustement, et dans une seule des deux versions.
**Verdict : EXCLU comme explication de l'écart, pour ce modèle. La détente publiée déplace le désaccord sans le
réduire : elle remonte la tension demandée par les spectres de 424 à 430 MeV (434 dans la version cohérente), soit 6 à
10 MeV sur 21, et dégrade l'ajustement d'autant ; l'écart complet au réseau reste à 2,9 et 3,0 écarts types, contre
3,0 sans détente. Les spectres ne demandent pas de détente.** Limites : masses d'extrémité gardées telles qu'ajustées
sans détente par l'article de 2014 ; profil ajusté par ses auteurs dans un autre modèle ; corde classique, les
corrections quantiques étant laissées aux ordonnées. B3 reste ouverte, des deux côtés. Reste à faire : B2, avec les
niveaux publiés du réseau. Leçon de méthode : un critère d'arrêt s'écrit avec sa mesure et son seuil en un nombre.

**Complément à R138 (22 novembre 2026) : deux contrôles ajoutés au script, 8/8.** (1) *Le critère de stabilité.* La
force d'extrémité tombe comme 1/L³ à 2,15 fm, et avec des extrémités très lourdes la branche finit à 2,15 fm : c'est
le critère de Rayleigh, retrouvé exactement. Avec les masses d'extrémité réelles la fin vient un peu avant, de 2,10 à
2,13 fm. R138 D écrivait « au-delà de 2,1 fm la force tombe plus vite que 1/L³ » : lire « vers 2,1 fm elle se met à
tomber comme 1/L³, puis plus vite ». (2) *La sensibilité au profil.* Si la vitesse de montée de f suit la tension
ajustée au lieu de garder celle de l'article, soit un profil qui monte 1,8 % plus vite, la version naïve ne bouge pas
(430,2 MeV, dégradation 3,85, écart complet 2,86) ; la version cohérente passe de 434,2 à 437,8 MeV, sa dégradation de
6,45 à 13,56 et son écart complet de 3,01 à 3,83. Raison : l'a₆ et le f₆ y sont au bout de la branche, et un profil à
peine plus raide la raccourcit. **Les nombres de la version cohérente sont fragiles ; le verdict ne change pas : dans
aucun cas l'écart complet ne descend sous 2,8.**

**Choix fait par délégation (22 novembre 2026) : prochain calcul, B2 de la feuille de route.** Raison : R138 ferme la
seule piste publiée du côté des spectres ; reste l'autre côté de l'écart, la tension du réseau, dont R136 F a montré
qu'elle dépend de sa définition (445 à 482 MeV). Le calcul : ajuster la forme d'une corde, V₀ + σr·√(1 − π/(6σr²)),
sur un potentiel statique publié, dans la fenêtre de 0,4 à 1,0 fm, sous la brisure, et sortir √σ avec sa dépendance à
la fenêtre. **Critère écrit avant le calcul.** Mesure : l'écart entre cette tension et celle des spectres,
423,7 ± 2,5 MeV, en écarts types, erreurs ajoutées en quadrature, la dépendance à la fenêtre comptée dans l'erreur du
réseau. À plus de 3, l'écart est établi ; à moins de 2, les deux tensions sont réconciliées ; entre les deux, non
tranché. Ce sont les deux issues que la feuille de route compte comme résultat. Révocable ; non commencé.

**R139 — Calcul B2 : la tension tirée du potentiel statique du réseau avec la forme d'une corde (23 novembre 2026).**
Script `matter/rebuild/ds_static_potential_window.py`, 7/7. Source : Bulava et al., arXiv:2403.00754, table 4,
paramètres au point physique. L'article ne publie pas les points du potentiel, seulement le modèle ajusté entre 0,25
et 1,5 fm : un état de corde V̂(r) = V̂₀ + σr + γ/r, couplé à deux états de paires de mésons. B2 est fait sur ce modèle
publié, et non sur des tables comme la feuille de route le prévoyait.
*A. Le modèle relu.* Avec σt₀ = 0,1061, γ = −0,434, V̂₀√t₀ = −0,835 et les énergies des paires, il redonne les deux
distances de brisure publiées, 8,39 et 9,26 √t₀, soit 1,211 et 1,336 fm, et √σ = 445,4 MeV : la lecture est contrôlée.
*B. La forme d'une corde.* V₀ + σr√(1 − π/(6σr²)) redonne à grande distance le terme universel −π/(12r). Sa force,
σ/√(1 − π/(6σr²)), ne descend jamais sous 3√3π/(12r²) = 1,360/r², quelle que soit la tension. Celle du réseau vaut
σ + 0,434/r² : une corde ne peut l'égaler qu'au-delà de 0,426 fm. La fenêtre de la feuille de route, 0,4 à 1,0 fm,
commence juste sous cette limite.
*C. La tension locale,* celle qu'une corde doit avoir pour tirer comme le réseau à la distance r : 455,1 MeV à 0,5 fm,
maximum 457,9 à 0,58 fm, 452,0 à 1,0 fm, 448,6 à 1,5 fm, 445,9 à 4 fm. Elle dépasse 445 MeV partout au-delà de 0,46 fm
et ne rejoint cette valeur qu'à l'infini, parce que le terme en 1/r du réseau vaut 1,66 fois celui d'une corde.
*D. Ajustements par fenêtre sur l'état de corde.* Fenêtre de la feuille de route, 0,4 à 1,0 fm : **454,8 MeV**. Autres
fenêtres sous 1,2 fm : de 453,1 à 455,8 MeV ; écart à la courbe publiée de 0,2 à 1,25 MeV en moyenne ; les poids n'y
changent que 0,6 MeV au plus. En partant de 0,25 fm comme l'article, la forme ne tient plus (écart moyen 149 MeV).
**Entre 0,45 et 1,0 fm la forme d'une corde, qui a un paramètre de moins, suit la courbe publiée à 1 MeV près, avec
455 MeV là où le terme en 1/r libre donne 445 : la tension du réseau dépend de 10 MeV de la forme ajustée.** Les points
n'étant pas publiés, on ne peut pas dire laquelle des deux formes les données préfèrent.
*E. Le niveau le plus bas : la détente du fil, mesurée par le réseau.* Le fil partage son niveau le plus bas avec les
paires de mésons. Ce niveau est 3 MeV sous l'état de corde à 0,5 fm, 11 MeV à 1,0 fm, 45 MeV à 1,2 fm, 116 MeV à
1,3 fm ; sa force vaut 96 % de celle de la corde à 1,0 fm, 88 % à 1,1 fm, 56 % à 1,2 fm, 16 % à 1,3 fm. Le profil
publié employé en R138 donne aux mêmes distances 96, 95, 93 et 91 % : **sur le réseau le fil ne se détend pas
lentement jusqu'à 3 fm, il décroche entre 1,1 et 1,3 fm.** La forme d'une corde ajustée sur ce niveau sous 1,0 fm donne
450,4 à 453,1 MeV, soit 3 à 4 MeV de moins ; au-delà elle ne le décrit plus (écart moyen 7,6 MeV jusqu'à 1,2 fm).
*F. Sensibilité.* ± 1,5 MeV pour l'erreur statistique de σ, ± 1,2 MeV pour celle de γ, corrélées dans l'article. Erreur
retenue : celle de l'article, ± 6,7 MeV sur 445, portée à la même part de 454,8, soit ± 6,8 MeV.
*G. Budget et critère.* Réseau : 454,8 MeV ; fenêtres et niveau ajusté, de 450,4 à 455,8, soit ± 4,4 ; avec l'erreur
de l'article, **± 8,1 MeV**. Spectres : 423,7 ± 2,5 MeV (R137, refait dans le script). **Écart : 31,1 MeV, soit 3,65
écarts types ; le seuil de 3 écrit avant le calcul est franchi.** Avec la tension publiée, 445 ± 6,7 : 2,97 (R137).
Avec l'enveloppe des familles de R133 ajoutée du côté des spectres, ± 6,1 MeV : 2,97. La valeur de la base, 430,3 MeV,
est à 3,0 écarts types sous cette tension du réseau et à 2,6 au-dessus des spectres : entre les deux, compatible avec
aucune. Hors budget : l'article n'a qu'une maille, donc pas de limite du continu ; les autres ajustements publiés, 467
à 482 MeV (R136 F), agrandissent l'écart ; du côté des spectres la corde tournante est classique.
**Verdict : ÉCART ÉTABLI au sens du critère écrit, CONDITIONNEL au budget d'erreur des spectres. Avec la forme d'une
corde, le potentiel publié du réseau donne 455 ± 8 MeV ; les spectres demandent 423,7 ± 2,5 MeV ; l'écart est de
31 MeV, 3,65 écarts types. Avec l'erreur la plus prudente du côté des spectres il retombe à 2,97, juste sous le
seuil.** Ce que le calcul apprend : (1) la « tension du réseau » bouge de 10 MeV avec la forme ajustée, ce qui précise
R136 F ; (2) la détente réelle du fil est un décrochage vers 1,2 fm, pas le profil lent de R138 ; (3) B3 a sa réponse
chiffrée dans ce cadre : les deux tensions diffèrent de 7 %, soit 15 % sur la pente des trajectoires. Aucun nombre de
la CD n'entre dans ce calcul. La feuille de route compte un tel écart comme un résultat qui vaut une note courte ;
l'écrire, la montrer, et la suite du chemin B sont des décisions de l'auteur. Limites : B2 est fait sur un modèle
publié et non sur des points ; une seule maille ; erreurs de l'article reprises sans leur matrice de corrélation.
Note du 22 décembre 2026 : la condition de ce verdict, le budget d'erreur des spectres, est examinée en R151 ; avec la
règle publiée de la demi-largeur l'écart vaut 1,55 et 2,33 écarts types et n'est plus présenté comme établi.

**Décision (27 novembre 2026) : le premier pas du chemin C.** Deux suites distinctes étaient envisagées : une page sur
l'écart de R139, à faire lire par un physicien du réseau ; et le chemin C de la feuille de route, la gravité analogue
sur une ligne de transmission, en commençant par une simulation sans achat. La simulation est lancée sans attendre, et
expliquée en clair en tête de R140 ; rien n'est décidé pour la page. Critères écrits avant le calcul : la loi doit
sortir à 10 % ; si la mesure existe déjà, ou si les pertes d'une ligne réelle noient l'effet de plus d'un facteur 10,
on s'arrête à la simulation ; sinon le banc est chiffré. Acheter et monter un banc restent des décisions de l'auteur.

**R140 — Chemin C, calcul C1 : la loi de Hawking sur une ligne de transmission à front mobile.** Script
`matter/rebuild/ds_analogue_line.py`, 7/7. En clair : un nageur dans une rivière qui accélère ne remonte plus là où le
courant va aussi vite que lui ; c'est un horizon. Ici le courant est un front qui avance le long d'une échelle de
bobines et de condensateurs en abaissant la capacité derrière lui, et le nageur est une petite onde sonde plus lente
que le front. *Le montage simulé.* Devant le front, vitesse d'onde 1 et coupure 2 ; derrière, vitesse 1,5 ; le front va
à 1,2. Deux versions : ligne adaptée, où L et C baissent ensemble ; ligne à capacité seule, où C passe de 1 à 0,444 et
l'impédance de 1 à 1,5, ce qui est le cas d'un banc à diodes varicap et l'idée de départ (R122 : l'énergie
monte l'impédance). *Ce que la théorie des trous noirs prédit.* La sonde est convertie en deux ondes
courtes laissées derrière le front, une raie haute et une raie basse de part et d'autre de la fréquence dont la vitesse
de phase égale celle du front. Avec ω la fréquence de la sonde vue du front et κ la pente de la vitesse d'onde à
l'horizon : action de la raie basse / action de la raie haute = exp(−2πω/κ), l'action étant l'énergie divisée par la
fréquence ; T = κ/2π joue le rôle d'une température ; et les deux raies naissent par paires, action haute moins action
basse égale action de la sonde.
*A. La sonde.* Impulsion brève qui ne va que dans un sens (10⁻¹⁸ dans l'autre) ; en fin de calcul tout est converti.
*B. Ligne adaptée, front large de 5 cellules* (κ = 0,0480, T = 0,00764). **La loi sort sur huit unités de x = ω/T,
soit un rapport des raies qui va de 0,6 à 0,0003 : à 0,01 % près à basse fréquence, 0,3 % à x = 3, 6 % à x = 8.** La
raie haute vaut la sonde fois 1/(1 − e⁻ˣ) à 0,1 % près, et le bilan des paires est tenu à 0,06 % près.
*C. La température suit la raideur du front.* Fronts de 10, 5 et 3 cellules : κ fois la largeur vaut 0,240, et la
température mesurée vaut κ/2π à 0,2 %, 0,8 % et 1,8 % près.
*D. Ligne à capacité seule, celle d'un banc.* Même loi exponentielle, avec une température 2,8 % plus haute que κ/2π ;
écart point par point sous 10 % jusqu'à x = 4. Le bilan des paires dépasse 1 de 0,2 à 0,8 % : c'est une onde renvoyée
vers l'arrière par le saut d'impédance.
*E. Fronts raides.* À 2, 1 et 0,5 cellule la température mesurée vaut 1,044, 1,052 et 0,983 fois κ/2π : **la loi ne
lâche pas quand le front devient raide.** Ce qui se réduit est la plage de fréquences : la raie basse n'existe que pour
ω < 0,26, donc jusqu'à x = 14, 7 et 3,5.
*F. Pertes.* Une résistance en série dans chaque bobine, de facteur de qualité Q : **le rapport des deux raies ne bouge
pas (0,2 % au plus) ; leur niveau baisse comme exp(−durée/Q).**
*G. Ordres de grandeur d'un banc* (sonde continue, mesure en un point derrière le front, x = 2, coupure de la ligne au
repos à 30 MHz, soit 10,6 ns par cellule). Front d'une demi-cellule : sonde à 10 MHz, raies vers 41 MHz séparées de
5 MHz, enregistrement de 0,6 µs, 90 cellules ; les pertes laissent 24 % du niveau avec Q = 100, 48 % avec Q = 200.
Front d'une cellule : 165 cellules, 7 % avec Q = 100, 26 % avec Q = 200. Les deux raies sont au-dessus de la coupure
de la ligne au repos : elles ne vivent que là où le front est déjà passé.
*Recherche bibliographique* (27 novembre ; résumés d'arXiv lus à la source). Aucune mesure trouvée de cette conversion
par paires sur une ligne électrique, à aucune température. Propositions théoriques : Schützhold et Unruh 2005 (guide
d'ondes à capacité modulée), Nation et al. 2009 (ligne de SQUID), Katayama, Hatakenaka et Matsuda 2021 (ligne LC non
linéaire), Urtubey, Lombardo et Villar 2026 (pertes, circuits supraconducteurs, arXiv:2606.28505). Mesures voisines :
Seddon et Bearpark 2003 (décalage Doppler inversé sur le front de choc d'une ligne non linéaire, à température
ambiante) ; Ahrens et al. 2026 (arXiv:2603.12436 : paquets micro-ondes décalés de 3,7 % au plus par un front de
courant dans une ligne supraconductrice) ; lignes à varicaps à modulation progressive périodique. Théorie des
interfaces mobiles en milieu dispersif : De Kinder et Caloz 2026 (arXiv:2604.00893). Une recherche ne prouve pas une
absence, et le domaine bouge vite.
**Verdict : DÉRIVÉ pour la simulation, les trois critères sont remplis. La loi sort à 0,1 % sur la ligne adaptée et à
6 % près sur la température pour la ligne d'un banc, jusqu'à un front d'une demi-cellule ; aucune mesure de cette loi
n'a été trouvée sur une ligne électrique ; avec Q = 100 et un front raide les pertes coûtent un facteur 4, sous le
seuil de 10.** *Rectifié en R141 : ce facteur 4 vaut pour Qb = 277 à la fréquence des raies, sur une ligne deux fois
trop courte ; le critère de pertes n'est tenu qu'à partir de Qb = 126.* Limite qui commande la suite : le front simulé
est imposé de l'extérieur, lisse, de vitesse choisie. Une
impulsion forte lancée dans une vraie ligne à diodes ne donne pas ce front : elle se raidit et se couvre
d'oscillations. Le banc fidèle à la simulation commande donc les diodes cellule par cellule, et il reste à simuler tel
quel avant tout achat. Rien de ceci ne dit quoi que ce soit du vide ni de la CD : c'est un analogue, mesurable sur une
table.

**R141 — Chemin C : ce qu'un banc fini donnerait ; deux rectificatifs de R140.** Script
`matter/rebuild/ds_analogue_bench.py`, 5/5. R140 finissait sur une limite : le banc fidèle commande les diodes cellule
par cellule et reste à simuler avant tout achat. C'est ce calcul. *Le banc simulé.* 195 cellules, fermées à chaque bout
sur leur résistance. Une sonde continue entre par un bout et remplit la ligne ; elle est coupée juste avant le départ
du front, parce qu'une source qui émettrait derrière le front ajouterait des ondes parasites. Le front, raide d'une
demi-cellule, part du même bout : chaque cellule reçoit sa commande à son instant, avec une erreur possible. La tension
est lue à la cellule 150, après le passage du front, tant que la raie basse y passe. Trois sinusoïdes de fréquences
connues sont ajustées (raie haute, raie basse, porteuse), et le rapport des deux raies est comparé à celui de R140.
*A. Rectificatifs de R140 G.* (1) R140 comptait le facteur de qualité à la fréquence 1 du calcul. Les deux raies sont à
la fréquence 2,77 : pour la même résistance, le facteur de qualité d'une bobine, lu là où un monteur le lit, à la
fréquence des raies (41 MHz dans l'exemple), est 2,77 fois plus grand. **« Q = 100 » de R140 vaut Qb = 277.** (2) R140
donnait aux deux raies la vitesse de la porteuse et trouvait 75 cellules pour trois battements. La raie basse va à 0,84
quand le front va à 1,2 : elle le suit de près et ne dure au point de mesure que 0,35 unité de temps par cellule
parcourue. **Trois battements demandent 146 cellules, pas 75.**
*B. Banc idéal* (pièces exactes, sans pertes). À x = 2 la raie haute vaut 2,06 fois la sonde en tension et la raie
basse 1,00 : le front leur donne son énergie. Une troisième onde apparaît à la porteuse, la fréquence dont la vitesse
de phase est celle du front : 1,17 fois la sonde si la sonde est coupée net, 0,44 si elle est coupée sur une période.
Mécanisme : la partie lente de la coupure est presque immobile vue du front, et l'horizon amplifie sans limite ce qui
est presque immobile. Rapport lu sur rapport de R140 : 0,98, 1,02 et 0,92 pour x = 1,5, 2 et 2,5 ; sans compter la
troisième onde, 0,63, 1,15 et 0,92.
*C. Pertes de vraies bobines.* Résistance en série dans chaque bobine, montant comme la racine de la fréquence (effet de
peau), Qb compté à la fréquence des raies. Le niveau des raies est divisé par 4,4 pour Qb = 200, par 18,5 pour
Qb = 100, par 290 pour Qb = 50 ; **le facteur 10 correspond à Qb = 126.** Borne pessimiste, résistance indépendante de
la fréquence : facteur 96 pour Qb = 100. C'est la sonde qui paie : elle parcourt 150 cellules avant d'être convertie.
Le rapport des raies, corrigé de pertes connues, reste à moins de 8 % de celui de R140 pour Qb = 200 et 100.
*D. Tolérances* (Qb = 200, six bancs tirés au hasard, x = 2). Pièces à 1 % et instants de commande à 2 % d'une cellule :
rapport lu 1,03 ± 0,15 fois celui de R140. À 2 % et 5 % : 1,09 ± 0,30. À 5 % et 10 % : 1,22 ± 0,60. Pièces exactes
commandées à un dixième de cellule près : 0,99 ± 0,04. **Ce sont les pièces qui comptent, pas les instants de
commande** : les deux raies sont à 84 et 96 % de la fréquence de coupure, et une cellule un peu lourde les arrête
presque.
*E. Température* tirée de trois fréquences de sonde (x = 1,5, 2 et 2,5) : 0,945 fois celle de R140 sur le banc idéal,
0,958 avec Qb = 200, 0,98 ± 0,11 avec des pièces à 1 %.
**Verdict : CONDITIONNEL, et rectificatif du verdict de R140. Le critère de pertes écrit avant R140 n'est tenu qu'avec
des bobines de Qb = 126 ou plus à la fréquence des raies ; R140 le disait tenu d'un facteur 4 avec Q = 100, ce qui
valait pour Qb = 277 sur une ligne deux fois trop courte. Sur un banc sans défaut de 195 cellules la loi se lit à 10 %
près. Avec de vraies pièces il faut 1 % de tolérance pour lire le rapport des raies à 15 % et la température à 11 %.**
Ce que le calcul apprend : (1) voir les deux raies est à la portée d'un banc, elles sont aussi grandes que la sonde
tant que les pertes le permettent ; (2) vérifier la loi à 10 % demande 195 cellules appariées à 1 % et des bobines peu
résistives, ce qui est un travail d'appairage plus qu'un achat ; (3) la commande cellule par cellule n'a pas besoin
d'instants précis ; (4) toute tension lente présente devant le front ressort amplifiée à la porteuse, donc la sonde se
coupe en douceur et la lecture compte trois ondes. Selon le critère d'arrêt de la feuille de route, on s'arrête à la
simulation sauf banc à pièces choisies ; le banc n'est pas chiffré, aucune pièce réelle n'ayant été choisie. Acheter
et monter restent des décisions de l'auteur. Limites : une seule architecture et un seul protocole de lecture, sonde
continue et un point de mesure ; six bancs tirés ; la fuite de la commande dans la ligne n'est pas simulée, elle ne
dépend pas de la sonde et se retire en inversant la sonde d'un tir sur deux ; les pertes des diodes sont comptées dans
Qb. Rien de ceci ne porte sur le vide ni sur la CD.

**Décision (27 novembre 2026) : le chemin C est mis de côté.** Mise au point après le verdict de R141 : ces calculs ne
testent pas la CD, et leur résultat n'est pas une découverte. La loi est celle de Hawking ; l'analogie sur une ligne
électrique a été proposée par d'autres dès 2005 (R140) ; le même effet a déjà été mesuré dans d'autres milieux, en
émission stimulée sur un écoulement d'eau (Weinfurtner, Tedford, Penrice, Unruh et Lawrence, arXiv:1008.1911, dans la
même configuration de trou blanc que R140) et dans un condensat d'atomes froids (Steinhauer, arXiv:1510.00621) ;
résumés lus à la source le 27 novembre. Les calculs R140 et R141 confirment donc ce qui était attendu. Seule une mesure
sur une ligne électrique serait une première, sur ce support et sans physique nouvelle, et R141 dit qu'un banc
ordinaire la lirait mal. Dans le calcul, la marche d'impédance est imposée de l'extérieur : il n'est pas montré que le
courant la crée de lui-même, ce qui était l'image de départ (R122). R140 et R141 restent au dossier ; rien n'est acheté
ni monté ; le banc n'est pas chiffré. Le chemin C peut être rouvert par l'auteur.

**Mise à jour de la CD (13 décembre 2026).** Portée retenue, révocable : une page qui redit ce que la CD affirme
aujourd'hui, après l'erratum du 21 novembre, le changement de direction du 22 novembre et les calculs R127 à R141 ; et
la remise à niveau des documents du dépôt restés à l'état de septembre. Raison : le savoir nouveau est au dossier, mais
éparpillé dans une chaîne de décisions ; aucun document ne disait en un seul endroit ce que le modèle est devenu. Hors
de cette portée, et donc non fait : une nouvelle version du manuscrit, un dépôt, un changement du titre du site, une
hypothèse nouvelle.

**R142 — Bilan : la CD au 13 décembre 2026.** Page `MISE_A_JOUR_CD_2026-12-13.md`, à la racine. Script
`matter/rebuild/ds_update_2026_12.py`, 4/4, et 5/5 avec l'option `--relance`. Le bilan n'ajoute aucun énoncé : il
rassemble ce que le dossier a établi et vérifie que les nombres cités sont ceux du dossier.
*A. Ce qui ferme l'image d'origine*, le vide comme réseau de lignes accordées. La maille : échelle de dispersion
√12 ℏc/ℓ₁ = 0,845 MeV contre une borne mesurée de 7,3·10¹¹ GeV, facteur 8,7·10¹⁴ ; il faudrait un pas sous 10⁻²⁷ m
(E8, R123). Le repère : α₁ = −8 contre |α₁| < 4·10⁻⁵, facteur 2·10⁵ (E6, R124). Les objets sombres : masse critique
multipliée par 0,30, compacité maximale stable 0,31, sous 2/3 (E7, R125). Le spin : 1/3 contre 1/2, rapport 2/3, pour
1 mesuré à 10⁻¹¹ près (E9, R105 à R112). Le point zéro : 1,7·10³² fois l'énergie sombre (E10, R123).
*B. La relecture en cordes.* Tension de la base √σ = 430,3 MeV, pente 0,8595 GeV⁻², longueur de corde 0,183 fm égale à
ℓ₁(9)/(π√2), part statique 763 MeV : aucun nombre nouveau (R127). Premier niveau sans masse à 26 dimensions, à 10 avec
des fermions (R132). La ligne du vide comme coordonnée de corde : rayon 1/(2α) = 68,5, avec α = Z₀/(2R_K) (R127 E).
Cinq maillons par fermi : 4,9 % d'écart (R131).
*C. La corde des hadrons.* Spectres 423,7 ± 2,5 MeV (R137), réseau ajusté avec la forme d'une corde 454,8 ± 8,1 MeV
(R139), base 430,3 MeV. Écart de 31,1 MeV : 3,67 écarts types avec ces valeurs arrondies, pour 3,65 en R139, et 2,98
avec l'enveloppe des familles, pour 2,97. La base est à 3,0 écarts types sous le réseau et à 2,6 au-dessus des spectres.
*D. Le dossier.* Les énoncés R1 à R141 sont présents au registre, R94 sous la forme R94a ; 118 scripts dans `redraw`,
19 dans `rebuild` avec celui-ci ; les onze documents cités par la page existent.
*E. Relance du 13 décembre.* Sur 136 scripts, 95 tournent sans bibliothèque externe : relancés en 99 secondes, **95 sur
95 finissent sans échec.** Les 41 autres demandent numpy ou scipy, absents de la session de travail : 39 directement,
et deux, `exchange_sign.py` et `half_wave_quantum.py`, parce qu'ils lancent un script de la première phase qui en a
besoin ; ils n'ont pas été relancés ce jour-là.
**Verdict : IDENTITÉ, au sens d'un bilan. La page ne cite que des nombres du dossier. L'image d'origine est fermée par
trois mesures ; relue comme corde, la CD ne garde aucun nombre propre et reste, selon le critère écrit le 22 novembre,
une lecture et non une théorie ; l'écart de 31 MeV entre deux tensions du fil des hadrons est un résultat du dossier
qui ne doit rien à la CD. Aucune découverte.** Documents remis à niveau le même jour : `matter/OPEN_PROBLEMS.md` et
`contribute.html`, restés à l'état du 19 septembre, reçoivent une note d'état datée ; leur contenu est gardé comme
archive. Limites : la relance ne couvre que 95 scripts sur 136 ; la section C reprend des valeurs arrondies ; le bilan
ne relit aucune mesure à la source. Restent à l'auteur : le titre du site, qui annonce encore l'image d'origine, une
éventuelle nouvelle version du manuscrit, et la note courte sur l'écart de 31 MeV.

**Complément à la mise à jour du 13 décembre.** Les deux mises à jour précédentes étaient des revues de publications
(1er novembre, R118 ; 21 novembre, R119). Le savoir nouveau peut donc couvrir aussi ce que d'autres ont publié. La mise
à jour est complétée par cette seconde moitié.

**R143 — Veille du 13 décembre 2026 : ce qui est sorti depuis R119.** Script `matter/rebuild/veille_13dec2026.py`,
5/5. *Méthode.* Recherche datée dans les résumés d'arXiv, archives de physique, textes soumis ou révisés du
21 novembre au 13 décembre 2026 : 53 requêtes, 172 résultats, doublons compris. Les titres sont tous lus ; les résumés
des articles qui touchent un critère sont lus à la source ; un article est lu en entier.
*A. La tension du fil des hadrons.* Aucune nouvelle valeur du réseau au point physique, aucun nouvel ajustement des
trajectoires. **Un élément nouveau pour la question B3 : la thermodynamique des hadrons.** Dans le modèle de corde à
quatre dimensions, la température de Hagedorn, celle où le nombre d'états de la corde explose, est liée à la tension :
T_H = √(3σ/2π), soit 0,691 √σ ; la formule générale redonne la valeur connue à 26 dimensions. Marczenko et Redlich
(arXiv:2601.22902, Phys. Rev. C 114, 025205, 2026) tirent T_H = 323 ± 3 MeV d'un ajustement des fluctuations du nombre
baryonique calculées sur le réseau. Marczenko, McLerran et Redlich (arXiv:2603.28668, version 2 du 10 décembre 2026,
lue en entier) étendent le résultat aux hadrons charmés et beaux, et écrivent que la pente de Regge 0,88 GeV⁻² des
ajustements de trajectoires, celle de l'article que R136 a refait, donne 295 MeV et décrit moins bien ces données.
Traduit en tension : **√σ = 467,4 ± 4,3 MeV pour la thermodynamique**, 425 MeV pour la pente de Regge. Les tensions du
dossier, traduites en température : spectres (R137) 292,8 ± 1,7 MeV, à 8,7 écarts types de 323 ± 3 ; base 297,3 MeV, à
8,6 ; réseau dans le modèle de l'article de 2024, 307,5 ± 4,8 MeV, à 2,7 ; réseau avec la forme d'une corde (R139),
314,3 ± 5,6 MeV, à 1,4. **Le troisième témoin tombe du côté du réseau.** Réserves : il vient lui aussi d'un calcul sur
réseau, d'une autre grandeur que le potentiel statique, et non d'une mesure ; son erreur est celle d'un ajustement, pas
celle du modèle ; la relation est celle d'une corde libre.
*B. Les critères qui ne bougent pas.* Non-linéarité du vide : rien. Lorentz : aucune nouvelle borne. Sursauts de trous
noirs primordiaux, échos, tests de la relativité générale : aucune recherche nouvelle, aucun nouveau catalogue ; deux
articles de théorie sur les échos (arXiv:2611.41157, arXiv:2612.13853). Écart neutron-proton : aucune nouvelle valeur
du réseau. α, masse du tau : rien. Neutrino : une réanalyse des données de KATRIN (arXiv:2612.15661), compatible avec
la limite publiée.
*C. Deux mesures nouvelles, sans effet sur un critère.* La collaboration PRad publie la première mesure directe des
photons rayonnés dans la diffusion électron-électron, en accord avec le calcul (arXiv:2612.14072, 8 décembre) : c'est
la correction dont dépend sa mesure du rayon du proton, sans nouvelle valeur du rayon. Le point rouge A2744-QSO1 reçoit
une spectroscopie profonde (arXiv:2611.37914, 27 novembre) : masse de 10^6,7 à 10^7,3 masses solaires par les raies, en
accord avec sa masse dynamique de 10^(7,7 ± 0,3) ; l'objet reste au-dessus de la coupure du manuscrit, 10^6,11, et de
celle d'après l'erratum, 10^5,59. Ce test était déjà retiré (E7).
*D. Le chemin C.* Aucun résultat pour un horizon sur une ligne électrique ; deux expériences à varicaps portent sur des
surfaces modulées dans le temps, sans horizon (arXiv:2612.05867, arXiv:2611.38686) ; une proposition dans un guide
d'ondes diélectrique accéléré (arXiv:2612.04499). Le constat de R140 tient.
**Verdict : aucun critère du dossier ne bouge. L'écart entre les deux tensions du fil des hadrons a un troisième
témoin : deux calculs sur réseau, de deux grandeurs différentes, donnent 455 ± 8 et 467 ± 4 MeV, et les masses mesurées
424 ± 2,5 MeV. L'écart n'est donc pas propre au potentiel statique.** Ce que cela change pour la question B3 : elle
n'est plus de savoir si le réseau lit mal la tension dans sa fenêtre, mais pourquoi les spectres demandent une tension
plus basse que deux calculs indépendants. Aucun nombre de la CD n'y entre. À lire pour l'étude des cordes : une
borne générale qui rend les trajectoires de Regge au plus linéaires en masse (arXiv:2612.07430). Limites : arXiv
seulement, par expressions exactes dans les résumés ; une annonce hors d'arXiv échappe à la veille ; les 323 ± 3 MeV
sont repris d'un article, sans que son ajustement soit refait.

**Énoncé examiné (13 décembre 2026) : les dix dimensions comme position, vitesse, accélération et cadence.** Les dix
dimensions seraient la position, la vitesse et l'accélération selon x, y et z, soit neuf, et la cadence (le temps) pour
dixième. C'est le pendant mécanique de l'énoncé du 21 novembre (R121), trois dimensions « massiques », trois de
stockage capacitif, trois de stockage inductif et un temps : la charge d'un condensateur joue la position, le courant
la vitesse, la tension aux bornes d'une bobine l'accélération. Rappels, après la mise à jour : trois portes sont
fermées pour une brique propre à la CD (un élément de taille finie, une corde universelle à quatre dimensions, un
nombre propre) ; la corde comme constituant unique existe, c'est la théorie des cordes à dix dimensions, qui ne prédit
rien de mesurable aujourd'hui ; les chances d'y trouver quoi que ce soit de mesurable sont à peu près nulles, et la
seule corde qui se mesure est celle des hadrons, le chemin B.

**R144 — Position, vitesse, accélération et la cadence : dix dimensions ?** Script
`matter/rebuild/ds_kinematic_ten.py`, 4/4. Pris au mot : les neuf dimensions d'espace de la corde seraient la position,
la vitesse et l'accélération d'un point sur trois axes.
*A. Le compte.* **Il est exact, et il existe deux fois en physique.** Un point qui bouge a un instant, une position,
une vitesse et une accélération : 1 + 3 + 3 + 3 = 10 grandeurs. En relativité l'événement a 4 composantes, la
quadrivitesse 4 liées par u·u = −1, la quadriaccélération 4 liées par a·u = 0 : 4 + 3 + 3 = 10 composantes
indépendantes, contraintes vérifiées à 10⁻¹⁵ sur un mouvement d'essai. Le même 1 + 3 + 3 + 3 est le nombre de symétries
de l'espace et du temps : décaler l'instant, décaler la position, changer la vitesse, tourner ; dix paramètres pour le
groupe de Galilée comme pour celui de Poincaré, et dix grandeurs conservées. Là, le quatrième trio est l'orientation,
pas l'accélération.
*B. Vitesse et accélération ne sont pas des directions libres.* Une grandeur libre dont l'énergie est un carré reçoit
kT/2 à l'équilibre. Un atome dans un solide a 3 positions et 3 vitesses : chaleur molaire 3R = 24,94 J/(mol·K) ; avec 3
accélérations de plus, 37,42. Mesuré : cuivre 24,44, aluminium 24,20, fer 25,10, argent 25,35, or 25,42, plomb 26,65,
soit 7 % au plus de 3R et 29 % au moins sous 4,5R. Un atome de gaz n'a que 3 vitesses : 3R/2 = 12,47 ; argon 12,48. Même
règle dans un circuit : la charge du condensateur et le courant de la bobine reçoivent chacun kT/2, rien d'autre.
**La position et la vitesse comptent, l'accélération ne compte pas** : elle se déduit des deux autres par la force. Et
la position et la vitesse d'un même axe font un seul degré de liberté (R121).
*C. Une accélération libre.* Si l'accélération est une donnée de plus, l'équation du mouvement monte au quatrième
ordre. Dans l'exemple le plus simple, à deux fréquences, l'énergie conservée vaut −0,945 sur un mode et +2,731 sur
l'autre : signes opposés pour toute paire de fréquences, l'un des modes rend de l'énergie sans fond (Ostrogradski,
1850). Cas réel le plus proche : le freinage de rayonnement de l'électron, du troisième ordre, dont l'accélération
s'emballe comme exp(t/τ), τ = 6,27·10⁻²⁴ s.
*D. Ce que la corde exige.* Dix directions interchangeables : 45 rotations et changements de vitesse qui les mélangent ;
la position, la vitesse et l'accélération d'un point n'en ont que 10, celles de l'espace-temps ordinaire. Dix directions
indépendantes, chacune avec ses vibrations : la vitesse et l'accélération d'une coordonnée de la corde sont ses
dérivées et n'ajoutent aucune vibration ; avec x, y, z et le temps seuls, le premier niveau a la masse au carré +3/8 au
lieu de 0, c'est l'incohérence à quatre dimensions de R127 et R132, inchangée. Des dimensions cachées repliées et
minuscules : la vitesse et l'accélération s'observent, et six directions étendues de plus feraient une gravité en 1/r⁸
(R129).
*E. Où le compte est vrai.* Comme liste des grandeurs du mouvement d'un point ; comme liste des symétries de l'espace
et du temps, avec l'orientation à la place de l'accélération ; dans un circuit, où charge, courant et tension de bobine
sont position, vitesse et accélération, ce que R121 a déjà réduit ; et en théorie des cordes pour la paire position et
partenaire de type impulsion, qui est l'échange L, C du dictionnaire, la dualité T (R127) : elle double les mêmes
dimensions, elle n'en ajoute pas, et l'accélération n'y a pas de place.
**Verdict : IDENTITÉ pour le compte, 1 + 3 + 3 + 3 = 10 grandeurs du mouvement d'un point, exact en relativité, et
nombre de symétries de l'espace-temps. EXCLU comme lecture des dix dimensions de la corde : position et vitesse d'un axe
font un seul degré de liberté, l'accélération se déduit des deux par la force, ce que la chaleur des solides mesure
(3R et non 4,5R), et la corde demande dix directions indépendantes et interchangeables là où il y en a quatre.**
Limites : les chaleurs molaires sont citées de mémoire, à vérifier à la source ; l'argument de la chaleur vaut pour la
matière ordinaire et illustre le compte des grandeurs libres, il ne dit rien d'une échelle où la corde se verrait.

**Décision (13 décembre 2026) : l'orientation à la place de l'accélération.** R144 notait que le même compte
1 + 3 + 3 + 3 existe pour les symétries de l'espace-temps avec l'orientation en quatrième trio : l'orientation est
retenue à la place de l'accélération. Les dix dimensions deviennent : un temps, trois de position, trois de vitesse,
trois d'orientation.

**R145 — Temps, position, vitesse, orientation : le groupe de Poincaré comme dix dimensions.** Script
`matter/rebuild/ds_poincare_ten.py`, 4/4.
*A. L'objet.* Ce sont les dix paramètres du groupe de Poincaré, le groupe des symétries de l'espace et du temps :
décaler l'instant, décaler la position, changer de vitesse, tourner. Son algèbre, construite en matrices, se referme
sur ses dix générateurs. Deux nombres restent inchangés par toutes ces opérations, 10 − 8 = 2 : **la masse et le spin.
Une particule élémentaire est exactement cela** (Wigner, 1939). Les huit dimensions restantes sont l'espace des états
d'une particule qui tourne : position et impulsion, six, et la direction du spin, deux. Dix grandeurs conservées leur
répondent : l'énergie, l'impulsion, le moment cinétique, le mouvement du centre de masse.
*B. Les trois trios ne sont pas trois blocs séparés.* Deux changements de vitesse à angle droit, de 0,6 c chacun,
donnent un changement de vitesse et une rotation de 12,68 degrés (sinus 0,219512, conforme à la formule à 10⁻¹² près).
À petite vitesse l'angle vaut un demi de v₁v₂/c² : c'est le facteur de Thomas (1926), et il se mesure. Dans l'hydrogène
il divise par deux l'écart de structure fine : 10 949 MHz calculé, pour 10 969 MHz mesuré ; sans lui, 21 899. **Se
déplacer dans l'espace des vitesses fait tourner dans celui des orientations.**
*C. L'orientation est une direction libre pour un corps étendu, pas pour un point.* Chaleur molaire à volume constant :
argon, un atome seul, 12,48 J/(mol·K) pour 3R/2 = 12,47 ; azote, deux atomes en ligne, 20,81 pour 5R/2 = 20,79 ; vapeur
d'eau, trois atomes en triangle, 25,27 pour 3R = 24,94. Chaque angle d'orientation reçoit sa part d'énergie, ce que
l'accélération de R144 ne faisait pas. Pour une particule sans étendue, l'orientation devient le spin : un tour complet
multiplie un spin un demi par −1, il faut deux tours pour revenir au départ, ce qui a été mesuré sur des neutrons en
1975.
*D. Ce n'est pas le dix de la corde.* (1) Une corde se propage exactement sur un groupe quand ce groupe a une mesure
des distances que toutes ses opérations respectent. Pour le groupe de Poincaré à quatre dimensions le calcul donne deux
formes possibles, de rang 6 au plus sur 10 : elles ne mesurent rien le long des quatre translations. À trois
dimensions d'espace-temps il y en a une de rang 6 sur 6 : là, cela marche, pas ici. (2) Sur la partie vitesse et
orientation, la mesure naturelle compte les trois vitesses avec un signe et les trois angles avec l'autre : si les
vitesses sont de l'espace, les angles sont du temps, trois temps de plus refermés sur eux-mêmes. (3) Si l'on force six
directions d'espace, l'espace des vitesses est courbé en creux et celui des orientations en bosse ; la corde tient une
courbure par un flux, et un creux fait d'espace seul demande un flux imaginaire, alors qu'une bosse, ou un creux qui
contient le temps, se tient avec un flux réel. (4) Le compte voisin qui marche en cordes, 3 + 3 + 4 = 10, a le bon
bilan, 15, mais son bloc creux contient le temps et quatre directions plates y sont repliées : il ne reste que deux
dimensions d'espace visibles, courbes, comme en R129. (5) La corde demande 45 opérations qui mélangent ses dix
directions ; ici il y en a dix, pour dix directions de trois natures.
*E. Où ce choix est vrai.* C'est le groupe des symétries de l'espace-temps ; c'est ce qui définit une particule par sa
masse et son spin ; deux faits mesurés en sortent, la rotation de Thomas et les deux tours du spin un demi ; et comme
espace à dix dimensions c'est l'espace-temps ordinaire muni en chaque point de tous ses repères, sur lequel la
gravitation s'écrit (Cartan, 1922 ; Kibble et Sciama, 1961) : on y retrouve la relativité générale, plus un effet du
spin trop faible pour être mesuré.
**Verdict : IDENTITÉ. Avec l'orientation, le compte est le groupe de Poincaré, le socle de la physique des
particules à quatre dimensions. EXCLU comme les dix dimensions de la corde : pas de mesure invariante des distances,
trois directions de genre temps ou un flux imaginaire. Rien de neuf à mesurer : six des dix dimensions sont des façons
de regarder l'espace-temps, pas des endroits où aller, et ce que le choix contient de vrai, la masse, le spin, la
rotation de Thomas, les deux tours, est déjà acquis.** Ce que le calcul apprend : l'intuition du compte
1 + 3 + 3 + 3 retombe sur la structure exacte de l'espace-temps à quatre dimensions, pas sur dix dimensions. Limites :
chaleurs molaires, écart de structure fine et expérience des neutrons cités de mémoire, à vérifier à la source ;
l'argument (3) vaut au premier ordre des équations de la corde, avec un flux de la sorte la plus simple ; les
références de la gravitation écrite sur ce groupe sont citées de mémoire.

**Énoncé examiné (17 décembre 2026) : un grain qui file devient une corde.** L'élément de base serait un grain, et ce
grain, quand il file, deviendrait une corde. Les deux sens possibles sont calculés, un grain seul qui va vite et des
grains mis en file. Rappel, après R145 : la relativité n'interdit pas tout objet étendu ; elle interdit un grain de
taille fixe dans le vide lui-même, parce qu'un grain a un repère où il est au repos, et un solide parfaitement rigide ;
un objet posé dans le vide peut avoir une taille, comme le proton, et la longueur de la corde est l'amplitude de ses
vibrations, pas la taille d'une pièce.

**R146 — Un grain qui file devient-il une corde ?** Script `matter/rebuild/ds_grain_to_string.py`, 4/4.
*A. Un grain seul qui file.* La relativité raccourcit un objet dans le sens de son mouvement et ne touche pas à sa
largeur : à 0,6 c la longueur est multipliée par 0,8, à 0,99 c par 0,14. Un proton du LHC, à 6,8 TeV, est large de
1,68 fm et épais de 2,3·10⁻⁴ fm, soit 7 247 fois plus large qu'épais. **Le mouvement raccourcit toujours, il n'allonge
jamais : un grain qui file devient une galette, pas un fil.** Ce qui s'allonge est son trajet, pas lui.
*B. Des grains en file.* C'est la chaîne de maillons de R131. Avec M grains, deux niveaux qui doivent coïncider
s'écartent de 1 − cos(π/2M) : 4,9 % pour 5 grains, 4,9·10⁻⁸ pour 5 000 ; l'écart tombe comme (π²/8)/M². La file de
grains devient la corde quand les grains sont nombreux.
*C. Ce que la vitesse y fait.* Dans la description de la corde où le temps est compté le long d'un rayon de lumière,
chaque grain porte la même part d'élan : le nombre de grains est proportionnel à l'élan de la corde. Un proton du LHC
en compte 14 495 fois plus qu'au repos ; avec 5 grains au repos l'écart passe de 4,9 % à 2,3·10⁻¹⁰, divisé par le carré
de ce facteur. **À la limite de la vitesse de la lumière, la file de grains est exactement la corde : c'est le sens où
l'énoncé est juste.** Mais la physique ne doit pas dépendre de la vitesse de celui qui regarde : l'écart au repos
reste, et les mesures d'isotropie le veulent sous 10⁻²⁹, soit plus de 3,5·10¹⁴ grains au repos (R131). Le grain doit
donc être infiniment fin (R132).
*D. Ce qu'un grain seul n'a pas.* Une corde a des notes ; une file de M grains en a M − 1 par direction. Un grain seul
n'en a aucune, à quelque vitesse que ce soit ; il en faut deux pour une première note, et c'est cette note répétée qui
fait monter le spin le long d'une famille de mésons. Et les grains ne vivent pas dans nos trois dimensions : chacun a
huit positions, la dernière dimension d'espace étant portée par leur nombre (R131).
*E. Où l'énoncé est vrai.* Des grains en file font une corde, lecture adoptée le 22 novembre (R131 ; Giles et
Thorn, 1977). Une corde vue à la limite de la vitesse de la lumière est une file de grains sans taille, exactement.
La théorie des cordes a une écriture où tout est fait de grains ponctuels vus à cette limite, d'où sortent cordes et
membranes (Banks, Fischler, Shenker et Susskind, 1997) : c'est la même théorie à dix ou onze dimensions, dans un autre
langage. Le fait mesuré le plus proche va dans l'autre sens : un proton lancé à grande vitesse se montre fait de grains
ponctuels (Feynman, 1969 ; mesures de Stanford, 1968).
**Verdict : EXCLU pour un grain seul, qui devient une galette et non un fil, et qui n'a aucune note. IDENTITÉ avec R131
et R132 pour des grains en file : une corde vue à très grande vitesse est exactement une file de grains sans taille,
d'autant plus nombreux qu'elle va vite. Déjà au dossier ; aucun nombre nouveau, rien de neuf à mesurer.** Ce que le
calcul apprend : le grain et la corde ne sont pas deux éléments rivaux, ce sont deux écritures du même objet, à
condition que le grain n'ait pas de taille. Limites : le sens retenu pour l'énoncé, un grain qui file, est une
interprétation ; l'énergie du LHC et les références de E sont citées de mémoire.

**Énoncé examiné (19 décembre 2026) : énergie et vide.** La masse, le spin et le reste seraient l'organisation de
l'énergie, c'est-à-dire la façon dont elle est placée dans l'espace ; il ne resterait alors que deux éléments de base,
l'énergie et le vide. Rappels, après R146. Un grain sans taille n'est que de l'énergie : il est défini par ce
qu'il porte, une part de l'élan de la corde, comme l'électron est défini par sa masse, sa charge et son spin sans
taille décelable ; et ici le grain est une part, pas une pièce. L'espace est malléable selon des règles, c'est la
relativité générale ; il n'est un voile d'énergie qu'à moitié, il contient de l'énergie mais n'en est pas fait, et il
n'a ni trame ni repère. Deux ingrédients, l'espace et l'énergie, suffisent en gros, mais le contenu demande une liste de
formes, une vingtaine de nombres mesurés ; la théorie des cordes veut descendre de deux à un.

**R147 — La masse et le spin comme organisation de l'énergie : énergie et vide suffisent-ils ?** Script
`matter/rebuild/ds_energy_and_vacuum.py`, 4/4.
*A. Où c'est vrai et mesuré : la masse du proton.* Ses trois quarks pèsent 9,0 MeV sur 938, soit 1,0 % ; en comptant
les paires de quarks qui apparaissent et disparaissent, 40 à 60 MeV, soit 4 à 6 %. **Plus de 93 % de la masse du proton
n'est la masse d'aucun grain : c'est l'énergie du mouvement des quarks et de ce qui les lie.**
*B. Où c'est vrai et mesuré : la masse et le spin des mésons.* Dans la famille du rho, masses lues à la source en R137,
le carré de la masse monte en ligne droite avec le spin : 1,117 GeV² par unité de spin, corrélation 0,996, pente
inverse 0,895 GeV⁻² pour 0,886 dans l'ajustement complet. Faire tourner la corde plus vite lui donne à la fois plus de
spin et plus de masse : **ce sont deux faces de la même organisation de son énergie.**
*C. Où cela casse : un paquet d'énergie immobile ne tient pas seul.* Un champ simple rangé en paquet a une énergie de
pentes I₂ et une énergie de hauteur I₀ ; à la taille L l'énergie vaut I₂L^(d−2) + I₀L^d en dimension d. À trois
dimensions elle baisse toujours quand le paquet rétrécit : il s'effondre (Derrick, 1964). À une dimension elle a un
creux et le paquet tient. Dans l'espace ordinaire un grumeau d'énergie ne garde donc pas sa taille sans une règle de
plus, une charge, un nœud, une tension : c'est ce que R122 avait rencontré.
*D. Où cela casse : l'électron.* Pour porter son aimantation par de l'énergie qui tourne il lui faudrait un rayon d'au
moins 386 fm (R102) ; les mesures le voient plus petit que 10⁻³ fm, soit 3,9·10⁵ fois trop petit (R100 à R103). Et il
lui faut deux tours pour revenir à lui-même (R145), alors que tout arrangement d'énergie dans l'espace ordinaire y
revient en un seul. **L'électron n'est pas une façon de placer de l'énergie dans l'espace** ; sa masse est un nombre
mesuré.
*E. Ce qui manque à « énergie et vide ».* Un porteur : l'énergie n'a pas de forme par elle-même, il faut dire de quoi
elle est l'énergie. Une étiquette : l'électron et son antiparticule ont la même masse, le même spin, la même énergie
rangée de la même façon, et des charges opposées ; la CD d'origine faisait de la charge un sens d'enroulement, ce que
l'erratum a retiré (E1). Des règles : ce qui tient un paquet n'est ni l'énergie ni le vide, c'est la loi qui les lie.
Dans la théorie des cordes le porteur est la corde, et la masse, le spin et la charge sont ses façons de vibrer :
c'est l'énoncé examiné, avec un porteur.
**Verdict : CONDITIONNEL. Vrai et mesuré pour les hadrons, où la masse et le spin sont de l'énergie organisée. Faux
pour l'électron. « Énergie et vide » ne suffisent pas : il manque ce qui porte l'énergie, ce qui distingue deux grains
de même énergie, et la règle qui tient un paquet. Avec la corde pour porteur, c'est le programme de la théorie des
cordes, que le dossier a déjà parcouru (R127 à R133).** C'était aussi le pari de départ de la CD, des particules comme
façons de fermer une ligne ; il a cassé sur l'électron. Limites : masses des quarks et terme sigma cités de mémoire, à
vérifier à la source ; l'argument C vaut pour un champ simple, sans charge ni nœud ; la partie E n'est pas un calcul.

**Hypothèse examinée (19 décembre 2026) : une intrication à 2 c dans un espace échantillonné.** L'intrication agirait à
2 fs, fs étant la cadence d'échantillonnage de l'espace, soit à deux fois la vitesse de la lumière ; un observateur
limité à c n'en verrait qu'un état sur deux. Remarque examinée le même jour : rien ne dit l'état d'un signal entre deux
échantillons ; sa continuité est présumée, pas prouvée. Rappels, après R147. La relativité et la théorie des cordes
s'accordent : la relativité y est mise dès le départ et la gravité d'Einstein en sort ; le mariage difficile est celui
de la gravité et de la mécanique quantique. L'intrication est la piste la plus sérieuse pour prouver que la gravité est
quantique, proposée en 2017 ; elle n'est pas faite (recherche du jour dans les résumés d'arXiv depuis juin 2026 : des
projets et des calculs, aucune mesure, et des articles qui contestent ce que le résultat prouverait) ; elle ne
départagerait pas les théories. Le désaccord entre la gravité et la mécanique quantique : comment l'espace se courbe
quand une masse est à deux endroits à la fois, et les infinis aux petites distances.

**R148 — Une intrication à 2 c dans un espace échantillonné ?** Script `matter/rebuild/ds_entanglement_speed.py`, 5/5.
Lecture : l'espace serait échantillonné à une cadence fs, la lumière avançant d'un pas par battement ; l'intrication
agirait au double de cette cadence ; un observateur limité à c ne verrait qu'un état sur deux.
*A. L'image du signal est exacte.* Un état qui bascule à 2 fs, regardé à la cadence fs, paraît figé : on n'en voit
qu'un. À 2,05 fs il bat lentement.
*B. La cadence de l'espace.* Un espace échantillonné a un pas ; le dossier le borne à moins de 9,3·10⁻²⁸ m (R123,
R142), soit une cadence supérieure à 3,2·10³⁵ battements par seconde. Mais un pas fixe donne aussi un repère au repos,
que les mesures excluent (R124, R131) : l'espace échantillonné est la maille.
*C. Une influence à 2 c.* Deux détecteurs à 18 km (Salart et al., 2008, arXiv:0808.3316) : la lumière met
60 microsecondes, une influence à 2 c en mettrait 30. Les deux mesures ont été faites au même instant à mieux que
6 nanosecondes près, pendant 24 heures, et les corrélations sont restées au-dessus du seuil : **il faudrait au moins
10 000 c**, si la Terre va à moins d'un millième de c dans le repère où l'influence se propagerait. Une seconde
expérience, sans échappatoire de localité, donne la même borne (Yin et al., 2013, arXiv:1303.0614). Une influence à 2 c
est exclue d'un facteur 5 000. Le seuil : sans intrication la corrélation combinée ne dépasse pas 2, la mécanique
quantique permet 2,83, et 2,42 ± 0,20 a été mesuré entre deux spins séparés de 1,3 km (Hensen et al., 2015,
arXiv:1508.05949). **Et aucune vitesse finie ne convient** (Bancal et al., 2012, arXiv:1110.3795) : si l'influence
avait une vitesse, même cachée, on pourrait s'en servir pour envoyer un message plus vite que la lumière avec des
appareils ordinaires.
*D. Ne voir qu'un état sur deux ne suffit pas.* Un objet qui passe par deux chemins à la fois donne des franges, de
contraste 1 ; un objet qui alterne entre les deux, un seul à la fois, n'en donne pas. Les franges sont mesurées, des
électrons jusqu'à de grosses molécules : être à deux endroits à la fois n'est pas être à un endroit puis à l'autre,
trop vite pour être vu.
*E. Entre deux échantillons.* L'énoncé est juste sur ce point : deux signaux différents, à 0,1 et à 1,1 fois la cadence,
donnent exactement les mêmes échantillons ; la continuité est une hypothèse. Deux moyens de savoir quand même. Changer
de cadence : le basculement à 2 fs, figé quand on regarde à fs, change 49 fois en 400 regards à 0,97 fs ; un phénomène
caché ne reste figé que pour un multiple exact, et aucune expérience n'a montré ce battement. Et le test de Bell, qui ne
regarde pas entre les mesures mais compte : quoi qu'il s'y passe, si cela reste local la corrélation combinée ne dépasse
pas 2, et elle le dépasse. **C'est une preuve sur ce qu'on ne voit pas.**
*F. Où l'énoncé est vrai.* L'image du signal ; la continuité comme hypothèse ; l'observation d'un seul état, une mesure
donnant un seul résultat ; et la limite de l'observation à c : la corrélation ne se voit qu'en comparant les deux
résultats, ce qui ne va pas plus vite que la lumière, et c'est pourquoi l'intrication ne permet d'envoyer aucun message.
**Verdict : EXCLU pour une influence à 2 c : il en faudrait plus de 10 000 c, et toute vitesse finie permettrait
d'envoyer un message plus vite que la lumière. EXCLU pour l'espace échantillonné, qui est la maille de R123. VRAI pour
la fin de l'hypothèse et pour la remarque sur l'échantillonnage : on n'observe qu'un résultat, rien d'observable ne
dépasse c, et la continuité entre deux mesures se teste par des statistiques, pas par la vue.** Limites : les quatre
articles sont lus par leurs résumés, à la source ; la borne de 10 000 c suppose un repère privilégié où la Terre est
lente ; les franges sur de grosses molécules sont citées de mémoire ; l'argument du battement est un argument de
principe, sans liste d'expériences.

**Hypothèse examinée (19 décembre 2026) : un signal de masse et un repli de l'espace.** Après R148 : entre deux
observations, une masse énorme, le signal de masse, apparaîtrait autour des deux particules intriquées ; le temps y
ralentirait, l'espace se replierait, les deux particules se trouveraient voisines, et un signal qui respecte c
suffirait à les relier.

**R149 — Des masses énormes entre deux observations, un temps ralenti et un espace replié ?** Script
`matter/rebuild/ds_mass_signal_fold.py`, 3/3, puis 6/6 avec le complément.
*A. Ce qu'une masse fait à la lumière.* Elle la retarde. Un signal qui va de la Terre à Mars en frôlant le Soleil
arrive en retard de 124 microsecondes : c'est l'effet Shapiro, mesuré depuis 1964. Le retard grandit avec la masse, et
une horloge à la surface du Soleil bat 2,1 millionièmes plus lentement. **Une masse allonge le trajet de la lumière,
elle ne le raccourcit jamais.**
*B. La masse qu'il faudrait.* Pour replier l'espace sur une distance L il faut une masse dont le rayon de trou noir
vaut L : 6,1 masses solaires pour les 18 km de l'expérience de R148, 0,44 pour 1,3 km, 400 pour 1 200 km. Pour 18 km
cela fait 1,1·10⁴⁸ joules à faire apparaître et disparaître.
*C. Entre deux échantillons.* La gravité d'une masse qui apparaît ne s'étend pas d'un coup : elle avance à c, ce qui a
été mesuré en 2017 sur une fusion d'étoiles à neutrons, à −3·10⁻¹⁵ et +7·10⁻¹⁶ près (arXiv:1710.05834). Pour replier
18 km il lui faut donc 60 microsecondes, le temps que met la lumière : **le repli ne peut pas se faire plus vite que le
signal qu'il devait aider.** Et la mécanique quantique ne prête une énergie E que pendant ℏ/E, ici 10⁻⁸² seconde,
10³⁸ fois moins que le temps de Planck.
*D. Un piège, pas un passage.* Une masse assez grosse pour replier l'espace fait un trou noir. Deux trous noirs peuvent
être reliés par un pont d'espace, mais il se referme avant qu'un signal l'ait traversé. Pour tenir un passage ouvert
il faut de l'énergie négative, pas une grosse masse (Gao, Jafferis et Wall, 2016, arXiv:1608.05687), et même alors le
passage « ne peut pas servir à violer la causalité » : il équivaut à transmettre un état avec l'aide d'un message
ordinaire, qui va à c au plus.
*E. Où l'hypothèse est vraie.* Relier l'intrication à la forme de l'espace est une conjecture publiée (Maldacena et
Susskind, 2013, arXiv:1306.0533) : deux trous noirs intriqués sont reliés par un pont d'espace, et il pourrait en être
de même pour toute paire intriquée. Dans cette conjecture le pont ne laisse rien passer, et c'est ainsi que c est
respecté. Elle vient du côté de la théorie des cordes et n'a aucune mesure.
**Verdict : EXCLU pour le mécanisme. Une masse retarde la lumière au lieu de raccourcir le trajet ; sa gravité ne se
propage qu'à c ; il en faudrait six fois celle du Soleil pour 18 km ; et elle ferait un piège, pas un passage. OUVERT
pour l'idée de fond : un pont d'espace entre deux particules intriquées est une conjecture sérieuse et non mesurée, où
le pont ne transmet rien.** Ce que le calcul apprend : l'intuition du repli rejoint une idée de recherche
actuelle ; ce qui ne tient pas est d'en faire un chemin pour un signal. Limites : trois articles lus par leurs
résumés ; la distribution d'intrication sur 1 200 km et l'article de Morris et Thorne sont cités de mémoire ; la
partie D n'est pas un calcul.

**Complément à R149 (19 décembre 2026) : n'observer que les creux ; une masse rapproche-t-elle l'espace ?** Précision
examinée : le signal de masse ne serait visible que lorsqu'il est faible, et les observations seraient des minimums
locaux de masse. Question jointe : une grosse masse rapproche-t-elle les éléments d'un espace ? Même script,
étendu : 6/6.
*F. N'observer que les creux.* **La logique est juste** : si le temps coule un million de fois moins vite
quand la masse est forte, des phases fortes qui occupent 99,9 % de la durée vue de loin ne comptent que pour 0,1 % du
temps vécu sur place ; on ne vivrait et on n'observerait que les creux. Mais quand le temps ralentit quelque part,
tout y ralentit, le signal aussi : mesuré sur place il va toujours à c, et vu de loin il met plus de temps à
traverser, 10⁶ fois plus pour un temps ralenti de mille. **La phase forte ne donne pas plus de temps au signal pour
passer, elle lui en donne moins** ; elle est sautée par tout le monde, signal compris. Le ralentissement du temps par
la gravité est lui-même mesuré jusqu'à un millimètre de hauteur, à 7,6·10⁻²¹ près (Bothwell et al., 2021,
arXiv:2109.12238).
*G. Une grosse masse rapproche les objets, pas les points de l'espace.* Elle en ajoute : le rayon d'une boule massive
est plus long que ce que sa surface laisse attendre, de GM/3c², soit 492 mètres pour le Soleil et 1,5 millimètre pour
la Terre ; à la surface du Soleil un mètre radial vaut 2,1 millionièmes de plus. C'est l'image de la toile creusée :
le creux ajoute du chemin. Le retard de la lumière de A en est la moitié, le temps ralenti l'autre moitié.
*H. Replier puis déplier.* Six masses solaires étalées sur 18 km referment l'espace en 60 microsecondes, le temps que
met la lumière. Pour une matière ordinaire, quelle que soit sa pression positive, l'accélération est toujours du côté
de la fermeture ; elle ne change de signe que pour une pression négative plus forte qu'un tiers de la densité
d'énergie, ici plus de 10³⁴ J/m³. L'énergie sombre a une pression négative, 10⁴³ à 10⁴⁴ fois trop faible. **Une masse
ordinaire sait refermer l'espace, pas le rouvrir.**
**Verdict du complément : la précision est cohérente pour l'observation des seuls creux, et ne sauve pas le
mécanisme. Le temps ralenti freine le signal autant que les horloges ; une masse ajoute de l'espace au lieu d'en
retirer ; et replier puis déplier à chaque battement demande une pression négative que rien de connu ne fournit.** Le
verdict de R149 est inchangé. Limite : F raisonne sur un signal de masse qui agit comme la gravité connue ; un signal
d'une autre nature ne serait pas un « signal de masse ».

**R150 — La boule de glu de BESIII : une corde refermée est-elle une corde dipolaire ? (19 décembre 2026).**
Question examinée : l'expérience BESIII présente le X(2370) comme une boule de glu, un hadron fait du seul lien entre
les quarks ; dans l'image de la corde c'est une corde refermée sur elle-même. Est-ce une corde dipolaire, et que vaut
la boucle fermée de R120 D ? Script `matter/rebuild/ds_glueball_closed_loop.py`, 11/11. Sources lues sur arXiv le
19 décembre. L'annonce date du 22 juillet 2026 : elle précède les veilles R118, R119 et R143, dont les recherches ne
portaient pas sur la corde fermée.
*A. Les mesures.* X(2370) : spin 0, parité négative (arXiv:2312.05324, plus de 11,7 écarts types). Masse :
2376,3 ± 8,7 (+3,2 −4,3) MeV à la première observation, 2395 ± 11 (+26 −94) avec la mesure du spin, puis
2359 (+13 −14) MeV et une largeur de 170 (+44 −29) MeV en combinant deux désintégrations, à plus de 14 et plus de 20
écarts types (arXiv:2605.26495). Les trois masses s'accordent (1,1 et 0,4 écart type) ; la largeur va de 83 à 170 MeV
selon l'analyse. Juillet 2026 (arXiv:2607.20366) : la désintégration vers K*K̄ est absente, produit des rapports
d'embranchement sous 2,7·10⁻⁶ à 90 %, marque d'un état qui ne préfère aucune sorte de quark. Les auteurs écrivent que
l'ensemble « supports » la boule de glu 0⁻⁺ la plus légère comme constituant dominant, et citent pour elle une masse
calculée entre 2,3 et 3,0 GeV : une plage de 26 %, où la masse seule ne désigne rien.
*B. Le réseau, en unités de tension.* Réseau sans quarks (arXiv:2007.06422, table 17), masse divisée par √σ :
0⁺⁺ 3,405(21) ; 2⁺⁺ 4,894(22) ; 0⁻⁺ 5,276(45) ; 0⁺⁺ excité 5,855(41) ; 4⁺⁺ 7,60(12). La masse en MeV dépend de la
tension choisie : 2559 avec les 485 MeV des auteurs (publié : 2561), 2321 avec les 440 traditionnels. Avec les
tensions du dossier, l'état 0⁻⁺ est à 2235 ± 23 MeV pour celle des spectres (R137), 4,6 écarts types sous le X(2370) ;
à 2400 ± 47 pour celle du réseau (R139), 0,8 écart type ; à 2466 ± 31 pour celle de Hagedorn (R143), 3,2 écarts types.
L'écart de 31 MeV entre les deux tensions du dossier déplace donc la masse prédite de 164 MeV, plus de dix fois
l'erreur de mesure. **Ce n'est pas un quatrième témoin de l'écart** : le rapport est celui d'un monde sans quarks, et
l'identification du X(2370) est contestée (F). La revue arXiv:2609.16790 relève la même ambiguïté d'échelle.
*C. La boucle du dossier, état pour état.* E(R) = 2πσR + κℏc/R (R120 D) a pour minimum E* = 2√(2πκ)·√σ : 3,545 √σ
pour κ = ½ et 5,013 √σ pour κ = 1, soit 1525 et 2157 MeV avec la tension de la base. **Identité : c'est la corde
fermée de Nambu–Goto dans une autre écriture.** Son spectre à quatre dimensions est M² = 4πσ(N − 1/6), donc
2κ = N − 1/6 ; le premier niveau, N = 2, vaut 4,800 √σ (κ = 11/12) et porte un spin 2 et deux spins 0 ; le niveau
N = 0 a un carré négatif, la corde fermée nue n'a pas d'état stable le plus bas (même incohérence qu'en R127). État
pour état : le demi-quantum est à +4,1 % du 0⁺⁺ du réseau ; le premier niveau à −1,9 % du 2⁺⁺, −9,0 % du 0⁻⁺, et
+41 % du 0⁺⁺, qu'il ne décrit pas. La boucle n'a ni spin ni parité : son état le plus bas se compare à la boule la
plus légère, pas au X(2370), qui correspond au troisième état du réseau ; mettre 2157 MeV en face de 2359 compare deux
états différents. Compte des essais, κ n'étant pas dérivé (pris entre ¼ et 4) : tomber à 4,1 % du 0⁺⁺ arrive 12 fois
sur cent pour les deux valeurs du dossier, et à 4,1 % de l'un des cinq états listés 51 fois sur cent. Au premier
niveau la boucle a un rayon de 0,17 fm, sous les 0,33 fm où la corde effective commence à valoir (R133).
*D. La pente.* Une corde fermée a α′ = 1/(4πσ), la moitié de la corde ouverte. Sur le réseau, du 2⁺⁺ au 4⁺⁺, la pente
vaut 0,37 ± 0,02 fois celle d'une corde ouverte de même tension ; l'ajustement publié (hep-ph/0409183) donne 0,28, et
la pente mesurée de la diffusion à haute énergie, 0,25 GeV⁻², fait 0,28 fois celle des mésons (R136). Plus faible que
celle des mésons, comme pour une corde fermée ; le ½ exact n'est pas atteint.
*E. Une chaîne de dipôles refermée.* Dans le dictionnaire (R127), le dipôle est la corde ouverte, une charge à chaque
bout, opposées. Dans l'écriture en chaîne (R131), le fil est une file de petits dipôles mis tête contre queue, dont
les charges voisines s'annulent deux à deux : il ne reste que les deux charges des bouts. Ouverte, la chaîne a un
moment égal à la charge fois l'écart entre ses bouts ; refermée, la somme des moments des maillons est nulle (contrôle
sur douze maillons en anneau). **Une boule de glu est donc une chaîne de dipôles refermée : les dipôles y sont, mais
l'objet entier n'a ni bout libre, ni pôle, ni moment.** C'est ce qui reste du fil quand ses deux pôles se sont
rejoints et annulés. Ce fil est la corde des hadrons déjà retenue (R133) ; la chaîne de dipôles est l'écriture de
1977, et la version fermée du fil est de la physique publiée.
*F. L'état de la preuve.* Recherche « X(2370) » dans les résumés d'arXiv depuis 2024 : 32 résultats. Depuis juillet,
six prépublications soutiennent la lecture ou la trouvent compatible (arXiv:2608.03362, 2608.29775, 2608.23428,
2610.00484, 2611.36507, 2612.14556, cette dernière un calcul sur réseau avec quarks étranges qui trouve un état dominé
par la glu vers 2,6 GeV et se dit une preuve de principe) ; sept la contestent ou proposent autre chose (2609.01342,
une molécule de deux baryons ; 2609.37653, une dynamique de seuil ; 2609.05908 et 2608.22394, un hybride ; 2610.11937
et 2611.24372, un signal non établi ou sans rien d'exceptionnel ; 2611.40963, une part importante de quarks légers).
La revue arXiv:2609.16790 : le meilleur candidat à ce jour, mais l'accord de masse ne discrimine pas.
**Verdict : PHYSIQUE CONNUE, rien de propre au dossier. IDENTITÉ pour la boucle de R120 (c'est la corde fermée de
Nambu–Goto) ; COÏNCIDENCE d'échelle pour son accord à 4 % avec la boule la plus légère du réseau ; rien sur le
X(2370).** Une boule de glu est la corde des hadrons refermée : une chaîne de dipôles sans bout libre, donc sans pôle
ni moment d'ensemble. La masse du X(2370) ne tranche pas entre les deux tensions du dossier. Aucun critère ne bouge ;
pas de découverte. De mémoire, à vérifier à la source : la
pente de 0,25 GeV⁻² et la date du modèle du tube de flux refermé (1985).

**Décision (19 décembre 2026) : le titre du site.** Le titre « The vacuum is a matched line » annonçait l'image
d'origine, le vide comme réseau de lignes adaptées, que l'erratum V2.11 a close. Il est remplacé par « The string is a
transmission line », avec une phrase d'accroche qui dit ce qui reste vrai : un filament à charges opposées est une
corde ouverte, et une corde porte des ondes comme une ligne de transmission (R127). Depuis le même jour la page
s'ouvre sur un sommaire de ce qui tient, six points sans prédiction nouvelle.

**R151 — L'écart de 31 MeV devant la règle publiée de la demi-largeur (calcul du 19 décembre 2026, inscrit le 22).**
Question examinée : l'écart entre la tension tirée des masses mesurées, 423,7 ± 2,5 MeV (R137), et celle tirée du
potentiel statique du réseau, 445(3)(6) MeV publiés et 455 ± 8 MeV avec la forme d'une corde (R139), est-il déjà connu
et expliqué ? R139 le disait établi sous condition : son verdict dépendait du budget d'erreur des spectres. Script
`matter/rebuild/ds_half_width_rule.py`, 8/8. Critère : `matter/rebuild/R151_CRITERE.md`. Publications lues :
`matter/rebuild/R151_PUBLICATIONS.md`.
*A. Le critère, écrit avant.* Deux contrôles. Le premier : si une source publiée traite cet écart et l'explique avec des
nombres, le chemin B se ferme avec la mention « déjà publié », quel que soit le calcul. Le second : un seul calcul
nouveau, la règle publiée de la demi-largeur, appliquée telle que publiée, sans autre pondération essayée. Seuils, en
écarts types, erreurs ajoutées en quadrature, contre 445 ± 6,7 MeV et contre 455 ± 8 MeV : sous 2 des deux côtés,
l'écart est expliqué par l'incertitude propre des masses des résonances ; au-dessus de 3 des deux côtés, il tient ; tout
autre cas est dit non tranché. Le critère est écrit le 19 décembre à 19:28 UTC ; la convention (états retenus, états
très étroits, incertitude, trois sensibilités annoncées) est recopiée de la source à 19:32 ; les choix d'exécution sont
écrits dans l'en-tête du script à 19:54, avant son premier lancement. Empreinte SHA-256 du fichier du critère :
`274dfd393ac7af761cdf3664c11225810a7570b6119602ae99a6669ce8a61648`.
*B. Les publications.* Vingt articles lus sur arXiv en texte complet et cinq en résumé, parcourus par recherche de
passages. L'imprécision d'une tension tirée d'une pente est écrite depuis 1998 : Negele (hep-lat/9804017) parle d'un
« rough argument » et ne tient pas pour un problème sérieux un désaccord de 5 à 10 % entre des paramètres du réseau
fixés ainsi et ceux tirés d'autres grandeurs ; l'écart du dossier vaut 4,8 à 6,9 %. Bali (hep-ph/0001312, table 2.2)
tabule de 424 à 480 MeV selon la lignée. Du côté du réseau, la tension dépend de la forme ajustée, 467 ou 482 MeV
(arXiv:2206.03156, cité par arXiv:2403.00754), ce que les auteurs appellent une « inherent uncertainty ». L'écart se
voit dans trois publications sans y être traité : un spectre calculé sur réseau s'accorde mieux aux masses mesurées avec
395 MeV qu'avec 444 (arXiv:1304.4437, sans quarks dynamiques) ; la pente radiale calculée vaut 3,65 à 3,95 fois √σ pour
2,65 mesurée, ce que les auteurs jugent « in the same ballpark » (arXiv:2508.05446, arXiv:2603.01583) ; la pente 0,88
GeV⁻² donne 295 MeV de température de Hagedorn pour 323(3) par le réseau, la suite étant renvoyée à plus tard
(arXiv:2603.28668). Aucune source lue ne confronte la tension des trajectoires en spin à celle du potentiel statique
moderne pour en expliquer la différence avec des nombres. **Lecture : connu, non expliqué.** Le premier contrôle n'est
pas rempli ; le calcul décide.
*C. La règle et son application.* Masjuan, Ruiz Arriola et Broniowski (Phys. Rev. D 85, 094006 (2012), arXiv:1203.4782)
prennent pour incertitude de la masse d'une résonance la moitié de sa largeur ; leur équation (4) s'écrit χ² = Σ ((M² −
M²_exp) / (ΓM))². Ils l'appliquent aux mésons légers sans étrangeté : dans l'ajustement de R137 ce sont 21 états de
quatre familles (π/b, ρ/a, η/h, ω/f) ; les 17 états des familles K*, φ, D, Ds* et Ψ sortent du calcul. Le modèle de R136
et R137 est inchangé, corde tournante à extrémités de 60 MeV, une pente commune, une ordonnée par famille : seule la
mesure d'écart change. Incertitude : Δχ² = 1 sur la pente, ordonnées réajustées, sans remise à l'échelle, comme dans la
source. Masses et largeurs du PDG 2026 lues à la source le 19 décembre, aucune de mémoire ; sept états n'y ont qu'une
mesure, sans moyenne. Deux états très étroits, η(548) et ω(782), ancrent leur famille sans peser sur les autres, chaque
famille ayant sa propre ordonnée.
*D. Contrôles du calcul.* R137 refait par import : 38 états, 423,7 ± 2,5 MeV. Avec des extrémités sans masse le problème
est une régression linéaire pondérée, de solution exacte, β = 1,1724 ± 0,0414 GeV² : le minimiseur la redonne, à 10⁻⁶
près pour la pente et à 10⁻⁴ près pour l'erreur. Famille par famille, la droite simple donne 1,124 ± 0,096 GeV² pour
ρ/a, 1,240 ± 0,069 pour η/h et 1,100 ± 0,071 pour ω/f, contre 1,19(10), 1,22(10) et 1,09(11) dans la table I de la
source, faite avec les masses de 2011 : chacune à moins d'une erreur publiée.
*E. Le résultat.* α′ = 0,8633 (+0,0317 −0,0296) GeV⁻², soit **√σ = 429,4 (+7,5 −7,7) MeV**, avec χ² = 4,28 pour 16
degrés de liberté ; le plus grand écart d'un état est de 0,95 barre, pour h3(2025). Écart au réseau : 15,6 MeV, **1,55
écart type**, contre 445 ± 6,7 MeV ; 25,6 MeV, **2,33 écarts types**, contre 455 ± 8 MeV. Avec la demi-largeur de
l'intervalle : 1,54 et 2,32 ; avec son autre côté : 1,53 et 2,31 ; par le profil complet du χ² : 1,55 et 2,34. Avec
l'ancienne valeur et l'ancienne erreur, le même script donne contre les mêmes valeurs du réseau 2,97 et 3,73 ; R139
écrivait 3,65, avec les valeurs non arrondies 454,8 ± 8,1. Pour information, contre les 467 ± 4 MeV tirés de la
température de Hagedorn (R143) : 4,41.
*F. Sensibilités annoncées d'avance, sans valeur de verdict.* (a) Les mêmes 21 états avec l'ancienne mesure d'écart :
424,0 ± 3,7 MeV, soit 2,75 et 3,52 écarts types ; le choix des états ne déplace la valeur que de 0,3 MeV. (b) La
variante en masse de la source : 429,9 ± 7,6 MeV, soit 1,49 et 2,28. (c) La pente publiée par la source pour ses
trajectoires en spin, 1,16(4) GeV², convertie en tension : 429,7 ± 7,4 MeV, soit 1,53 et 2,32. **La règle remonte la
valeur de 5 à 6 MeV et triple son incertitude, de ± 2,5 à ± 7,6 MeV.** Les deux effets comptent à parts voisines : avec
la nouvelle valeur et l'ancienne erreur l'écart vaudrait 2,18 et 3,06 ; l'incertitude l'amène à 1,55 et 2,33.
**Verdict : NON TRANCHÉ selon les seuils écrits d'avance, quel que soit le côté d'erreur retenu ; CONNU MAIS NON
EXPLIQUÉ pour les publications lues.** Avec la règle publiée de la demi-largeur la tension des spectres vaut 429,4 (+7,5
−7,7) MeV et l'écart au réseau 1,55 et 2,33 écarts types : ni sous 2 des deux côtés, ni au-dessus de 3 des deux côtés.
Ce que cela change : le verdict de R139, « écart établi », était conditionnel au budget d'erreur des spectres, et la
condition ne tient pas devant une règle publiée. **Le dossier ne présente plus cet écart comme établi. Il reste une
différence de 5 à 7 % entre deux lectures de la tension, connue des publications, que personne n'y explique avec des
nombres, et dont la signification dépend de l'incertitude qu'on donne à la masse d'une résonance.** Les nombres de R137
et de R139 ne changent pas ; leur lecture change. Le témoin de R143 reste à 4,4 écarts types, avec ses réserves ; sa
source tire aussi du comptage des états mesurés une température de 340,1 ± 0,3 MeV, soit 492 MeV de tension, au-dessus
du réseau (arXiv:2601.22902) : il ne penche pas d'un seul côté. La valeur de la base, 430,3 MeV, retirée comme
prédiction (R134), est à 0,1 écart type de cette tension des spectres, à 2,2 sous 445 ± 6,7 et à 3,1 sous 455 ± 8 : on
retrouve la lecture de R133, ni confirmée ni exclue, et elle reste retirée. Avec cette règle, aucun des deux résultats
que la feuille de route comptait pour une note courte, un écart établi à plus de trois écarts types avec son budget
d'erreur ou une réconciliation chiffrée, n'est atteint ; la note et la suite du chemin B restent des décisions de
l'auteur. Aucun nombre de la CD n'entre dans l'ajustement ni dans le verdict ; pas de découverte. Limites : le critère
n'a pas été déposé au dossier avant le calcul, et son antériorité repose sur les heures et l'empreinte notées pendant le
travail, que le lecteur ne peut pas vérifier ; les publications ont été parcourues par recherche de passages, dans leur
version d'arXiv, et non lues d'un bout à l'autre : une explication formulée avec d'autres mots a pu échapper ; sept des
21 largeurs viennent d'une seule mesure, et seule la valeur centrale des largeurs entre dans le calcul ; la règle est
contestée (Peláez, arXiv:2509.08648, section 4.10 : la largeur ne doit pas être prise pour l'incertitude de la masse) et
ses barres dépassent la dispersion observée (χ² de 0,27 par degré de liberté) : elle est prudente, et un écart qu'elle
ne confirme pas n'est pas pour autant expliqué ; le côté du réseau n'est pas réexaminé, 455 ± 8 MeV restant la lecture
de R139, faite sur un modèle publié et une seule maille ; après le premier lancement, dont la sortie est gardée
(`matter/rebuild/R151_premier_lancement.txt`), l'affichage a été retouché et des bornes de non-régression ajoutées, puis
à l'inscription le script a été renommé et a reçu un bloc d'information sans contrôle, sans que changent les données, le
modèle, la mesure d'écart ni les seuils ; aucun spécialiste n'a relu ce calcul.

**R152 — Le front que l'impulsion forme elle-même, sur la ligne à diodes (calcul du 24 décembre 2026).**
Question examinée : R140 et R141 lisent la loi de conversion d'un horizon analogue sur une ligne dont le front est
imposé, cellule par cellule, par une commande extérieure. Une forte impulsion en échelon, lancée dans une ligne de
bobines et de diodes à capacité variable, forme d'elle-même un front raide : ce front convertit-il une petite onde
en deux raies dont le rapport suit la même loi, assez nettement pour qu'un banc à une seule impulsion la lise ?
Pièces : `matter/rebuild/R152/` (critère, additif en deux versions, précisions, code scellé, résultats,
compléments). Script sans bibliothèque externe : `matter/rebuild/ds_self_formed_front.py`, 30/30.
*A. Le critère, écrit avant.* Critère gelé le 22 décembre (empreinte `2bff6430…6cc6`) : 400 cellules au plus ;
quatre lois de capacité (m = 0,5 ; 0,75 ; 1 ; 1,5) ; deux échelons (capacité abaissée à 4/9 et à 0,64 de sa valeur
au repos) ; cinq niveaux de pertes ; trois fréquences de sonde ; soit 120 cas. OUI si, dans un montage à pertes
réalistes, les deux raies font au moins 80 % du signal converti (a), suivent une exponentielle à 15 % près (b),
de température égale à κ/2π à 15 % près (c), avec une sonde encore proportionnelle à 1 % de l'échelon (d) ; NON si
a ou b manque nettement partout. Attendu écrit d'avance : non, avec une chance sur cinq que la loi sorte. Un
additif précise le montage, la lecture et la règle d'ensemble ; il ajoute une grille B, aux fréquences recalées sur
la bande mesurée, la grille gelée (A) ne pouvant pas rendre OUI : aux trois fréquences gelées la raie basse
n'existe que pour 11 couples sur 24. Huit relecteurs indépendants ont relu l'additif avant son scellement : son
contrôle du pas de temps échouait sur un front connu, ce qui aurait arrêté le calcul sans issue ; le pas de la
grille est passé de 1/6 à 1/12 et chaque cas est tiré à deux phases de sonde.
*B. Un protocole clos, puis repris.* La version 1 de l'additif a été close par « pas d'issue » à sa première étape,
comme elle le prévoyait : le contrôle du soliton traversé par une sonde n'était tenu par aucun des trois codes
écrits indépendamment, sa fenêtre de mesure contenant une part de la sonde que le soliton n'avait pas traversée.
Aucun tir avec sonde sur la ligne à échelon n'avait été fait. La version 2, datée, ramène cette fenêtre de
t_c + 60 à t_c + 40, sans toucher aux tolérances ; le contrôle y tient de peu (0,88 % pour 1 %).
*C. Contrôles.* Trois codes écrits sans se lire depuis l'additif seul s'accordent à 1,6·10⁻¹³ sur les tirs et à
1,1·10⁻⁸ sur les lectures. Raccord à R141 : rapports retrouvés à 0,06 % (seuil 5 %). Charge conservée à 4·10⁻¹⁵ ;
défaut d'énergie extrapolé à pas nul de 3,4·10⁻⁸ au plus. Soliton exact du réseau de Toda : vitesse à 9·10⁻⁶.
Témoin positif, front imposé de R141 sur 400 cellules, trois niveaux de pertes : raies à 97 % du signal au moins,
T/(κ/2π) = 0,92 à 0,93 ; rapport stable à 0,84 % entre les pas 1/12 et 1/24. Le code a été scellé par empreinte
avant le premier tir avec sonde sur la ligne à échelon.
*D. Ce que l'impulsion forme.* Dans les 30 configurations sans pertes ou à pertes en racine de la fréquence, un
bord se forme avec un horizon : sa vitesse U reste sous la vitesse d'onde derrière lui (U/c_b⁰ de 0,83 à 0,92 pour
les seize unités à pertes réalistes). Les
dix configurations à résistance constante n'ont pas de bord mesurable. Avec des pertes réalistes le bord n'est pas
stationnaire : il va 1,3 à 4,9 % sous la vitesse de saut et ralentit de 1,1 à 2,2 % entre les deux moitiés de la
ligne. Sans pertes, la tête va à 1,309 à 1,326 (échelon 4/9), pour 1,315 attendu.
*E. Le résultat.* **Issue A : CONDITIONNEL. Issue B : CONDITIONNEL.** Dans chaque grille, 0 unité tenue, 0 qui
manque nettement, 16 indéterminées. Les deux codes de l'étape 4 rendent les mêmes issues, les mêmes catégories pour
les 32 unités et les mêmes états pour les 240 cas (2 320 tirs) ; la règle refaite à la main aussi. L'échelon 0,64
n'a aucune fréquence lisible sur 400 cellules, comme annoncé. À l'échelon 4/9, quatre unités de la grille B ont
trois fréquences lisibles : en lecture stricte les deux raies n'y font que 32 à 41 % du signal, et T/(κ/2π) vaut
0,18 à 0,28 ; la lecture tolérée, qui ajuste la vitesse d'onde arrière à ±2 %, y bute au bout de sa plage, et la
règle écrite d'avance lui ôte alors toute valeur. La loi ne sort pas ; l'attendu « non » n'est pas tranché. Le
garde-fou du témoin négatif (réseau de Toda sans pertes) n'a pas été éprouvé, ses fréquences étant illisibles.
Trois vérifications adverses n'ont pas réfuté l'issue : relecture des 240 enregistrements par une lecture écrite
de zéro (mêmes nombres à 5·10⁻⁹) ; ordre des opérations d'après les dates des fichiers ; impulsions refaites par
un intégrateur d'ordre 4 du temps continu (U à 10⁻⁵). L'une note que, cherchée hors de la plage écrite, la lecture
tolérée trouverait son minimum à 1,025 à 1,032 fois c_b⁰, avec des raies à 58 à 78 % du signal : ni tenue, ni
manque net.
*F. Compléments déclarés d'avance, hors issue* (3 456 tirs, deux codes d'accord à 2·10⁻¹¹). Ligne de 1 200 cellules :
les 32 unités ont trois fréquences lisibles, le manque de place est levé ; en racine de la fréquence la lecture
tolérée reste au bout de sa plage dans les 16 unités, et les raies font 12 à 39 % du signal en lecture stricte ;
en frottement interne (résistance en parallèle des bobines), où le bord est stationnaire à 0,4 % près, aucune
lecture n'est au bout de sa plage et 6 unités sur 16 manquent nettement, aucune n'étant tenue. Front imposé
apparié, de mêmes vitesse, raideur et pertes que le bord mesuré, sur 400 cellules : la même chaîne y lit la loi
pour les quatre unités lisibles (raies à 97 à 99 %, T/(κ/2π) = 0,86 à 0,96), là où le bord auto-formé donne 0,18 à
0,28. Bord sans oscillation (frottement interne fort, un seul passage par le niveau d'horizon) : les raies sont
nettes (97 à 99 %) et suivent une exponentielle, mais de température 0,53 à 0,59 fois κ/2π, sans explication
établie ici.
**Verdict : CONDITIONNEL selon la règle écrite d'avance ; aucune unité à bord auto-formé ne tient la loi, dans la
grille ni dans aucun complément (72 montages à pertes en tout).** Là où la comparaison peut se faire, c'est le
bord formé par l'impulsion, et non la lecture, qui est en cause : un front net de mêmes paramètres est lu. Le
chemin C reste de côté ; pour un banc, le front imposé de R140 et R141 reste le seul montage dont la lecture est
montrée. Aucun nombre de la CD n'entre dans ce calcul ; il ne dit rien du vide ; la loi est connue ; pas de
découverte. Limites : le critère et l'additif n'ont pas été déposés au dossier avant le calcul, leur antériorité
repose sur les heures et les empreintes notées pendant le travail ; la règle interdit de dire « non », et le
constat ci-dessus est une lecture hors règle ; sur la ligne longue, aux pertes les plus fortes (Qb = 100), la chaîne
ne lit plus même un front imposé (exploration non déclarée d'avance), si bien que ces huit unités ne disent rien
du bord ; la lecture suppose un bord uniforme et ne suit pas sa dérive ; le contrôle du pas de temps n'a été exercé
sur aucune unité des grilles, la règle ne rejouant que les unités tenues ou manquées ; trois nombres des compléments
tiennent à moins de 1 % d'un seuil ; aucune pièce réelle n'est modélisée (tolérances, résistance en continu des
bobines, pertes des diodes, charge de la prise) ; le script du dossier ne refait qu'un sous-ensemble, le calcul
entier demandant le code de `matter/rebuild/R152/code/` ; aucun spécialiste n'a relu ce calcul.

**R153 — Un quantum élastique, étalé ou ramassé selon l'énergie de l'interaction (examen du 25 décembre 2026).**
Image examinée : l'électron serait un objet élastique indivisible, un par quantum, détendu au repos. Sans
interaction il s'étale et vibre, selon un profil décroissant ; frappé par une énergie, il se ramasse à cet endroit
en un nœud d'autant plus petit que l'énergie est grande, puis se détend. L'intrication serait un seul objet à
plusieurs bouts. Idée associée : l'électron « clignote ». Question : cette image donne-t-elle un nombre mesurable
qui diffère de la mécanique quantique sans être déjà exclu ? Script `matter/rebuild/ds_elastic_quantum.py`, 10/10.
*A. Le critère, écrit avant la recherche.* Un candidat compte s'il découle de l'image sans paramètre libre ajouté,
s'il diffère de la prédiction admise d'une quantité calculable, s'il n'est exclu par aucune borne publiée et si une
expérience réaliste peut l'atteindre. Attendu écrit d'avance : aucun.
*B. Ce que l'image retrouve.* Un seul objet à deux régimes décrit la dualité onde-particule. Une taille de nœud
égale à ħc/E est la relation de de Broglie : à 1 TeV elle vaut 2,0·10⁻¹⁹ m, sous la borne de 3,2·10⁻¹⁹ m sur le
rayon de l'électron (arXiv:2209.13084), et elle n'a pas d'échelle propre où chercher un écart. Si la chance du
nouage en un lieu suit l'énergie de vibration présente, elle va comme le carré de l'amplitude : c'est la règle de
Born, posée ici et non déduite. Un objet unique à plusieurs bouts est la fonction d'onde commune.
*C. Ce que les mesures excluent.* Douze lignes examinées, aucune ne tient ; six lectures littérales sont exclues,
les autres sont identiques à la théorie admise ou non calculables. Nœud de taille fixe à la longueur de Compton
réduite, 3,86·10⁻¹³ m, pris comme rayon de charge : exclu d'un facteur 1,2·10⁶. Nœud qui se défait seul en
dissipant de l'énergie : c'est une réduction spontanée, exclue de très loin à cette longueur par l'absence de
rayonnement spontané (arXiv:2202.01343, extrapolation). Étalement pris pour une densité de charge réelle :
l'électron de l'hydrogène se repousserait lui-même, de 8,5 eV. Deux étalements accordés à la source : plafond de
2 au test de Bell, pour 2,42 ± 0,20 mesuré sans échappatoire (arXiv:1508.05949) et 2,83 attendu. Rassemblement de
proche en proche, à la vitesse de la lumière au plus : deux détecteurs à 10 m, simultanés à 1 ns, donnent
(2,3 ± 1,2)·10⁻⁷ coïncidences pour 1,86·10⁻⁴ sans coordination (arXiv:1204.1712), soit une coordination à plus de
33 c. Variante où un morceau partiel ne déclenche rien et où la détection attend le quantum entier : elle évite
les doubles détections et prédit un retard, étendue divisée par c ; des photons longs de 87 à 108 m sont détectés
tout au long du paquet et non à sa fin, avec une résolution de 0,05 à 0,12 µs pour un retard prédit jusqu'à
0,29 µs (arXiv:quant-ph/0512023) ; et la frappe simultanée de deux détecteurs ne fait perdre aucune détection
(rapport 1,06).
*D. Ce qui reste ouvert, hors de l'image.* Une expérience de canalisation d'électrons dans le silicium (Found. Phys.
38, 659 (2008)) rapporte un creux de 8 % à 80,874 MeV, là où le pas des atomes s'accorde à l'horloge de de Broglie,
1,24·10²⁰ Hz ; le script redonne 80,88 MeV/c. Aucune confirmation publiée n'a été trouvée, et deux analyses
demandent une fréquence double (arXiv:1409.0888, arXiv:1403.4580). L'image n'en donne ni la profondeur ni la
fréquence.
**Verdict : aucun nombre propre.** Lue au pied de la lettre, chaque brique donne un nombre déjà exclu ; lue de
façon à survivre aux mesures, elle redonne la mécanique quantique. L'image vaut comme description de la dualité,
non comme modèle concurrent ; pas de découverte. Limites : pour deux voies écartées, l'expérience de 2012 ne
tranche pas le retard, ses origines de temps n'étant pas étalonnées, et l'article de 2019 qui fait ce test (Sci.
Rep., DOI 10.1038/s41598-019-48387-8) n'a pas pu être lu ; l'article de 2008 n'est connu que par un résumé de ses
auteurs ; plusieurs bornes sont citées de mémoire (raies de l'hydrogène, collisions) ; les extrapolations à la
longueur de Compton sont des ordres de grandeur ; l'image ne fixe pas elle-même le choix entre ses lectures, et
c'est pour cela qu'elle ne donne pas de nombre ; le critère n'a pas été déposé au dossier avant la recherche ;
aucun spécialiste n'a relu cet examen.

**R154 — Le nœud de Johns, la symétrie miroir et une famille de nœuds à main (relecture du 25 décembre 2026).**
Question examinée : le théorème 4 du manuscrit V2.9.2 (unicité du nœud condensé symétrique de Johns, repris en
R106) tient-il à la relecture, et sous quelles hypothèses exactement ? Script sans bibliothèque externe
`matter/rebuild/ds_johns_node_family.py`, 56/56.
*A. Le cadre.* Douze ports, six bras à deux polarisations, lignes égales, sans branches ajoutées. On cherche les
matrices de diffusion réelles, orthogonales, compatibles avec la symétrie du cube. Les douze ports se rangent en
quatre blocs de dimension 3 : champ électrique, champ magnétique, et deux blocs sans champ uniforme.
*B. Avec les miroirs.* Sous le groupe complet du cube, 48 éléments, l'espace des matrices invariantes est de
dimension 4 et toutes y sont symétriques : c'est la forme à quatre coefficients de la dérivation historique, dont
les règles de couplage sont donc les symétries miroir. Il y a seize solutions, un signe par bloc ; la conservation
de la charge et du flux en laisse quatre ; une seule propage à la vitesse 1/2 dans toutes les directions à la limite
continue : le nœud de Johns. Aucune famille continue.
*C. Sans les miroirs.* Le manuscrit n'écrit que les 24 rotations. L'espace invariant passe à la dimension 8, dont
6 symétriques, et il reste deux familles à un angle. La famille dite de rotation est anisotrope (vitesses 0,707 et
0,577 selon la direction). L'autre, S(θ) = U(θ/2) S_Johns U(θ/2)ᵀ, est symétrique, orthogonale, conserve charge et
flux, et son image dans un miroir est S(−θ) : elle a une main. Tous ses membres sauf θ = π gardent la vitesse 1/2
isotrope à la limite continue. Ils s'écartent de Johns à nombre d'onde q fini : les deux ondes, circulaires, se
dédoublent, de demi-écart q²·tan(θ/2)/8·(1 − I₄/2) à l'ordre dominant, avec I₄ = 4(n_x²n_y² + n_y²n_z² + n_z²n_x²) ;
un mode lent de pulsation q²·tan(θ/2)/8·I₄ apparaît hors des axes, par lequel la loi de Gauss est perdue ; les
modes parasites passent de π à π ± θ.
*D. Lecture.* Le théorème tient tel qu'énoncé : sa cinquième condition, l'absence de dédoublement des
polarisations, exclut θ ≠ 0. Mais sous les seules rotations c'est elle qui fait tout le travail ; avec les miroirs
elle devient inutile, l'isotropie à la limite continue suffisant. Le manuscrit attribue par ailleurs une main à la
tresse et aucune au nœud : si une main est admise, seule cette cinquième condition écarte la famille.
*E. Utilité.* Aucune trouvée. À dix mailles par longueur d'onde l'erreur de vitesse au pire vaut 0,57 % pour Johns
et 8,45 % pour θ = 1 : elle passe du second au premier ordre. La perte de la loi de Gauss interdit l'emploi en
simulation, et le dédoublement, anisotrope, ne représente pas un milieu chiral.
*F. Ce que disent les publications lues (ajout du 25 décembre).* Cinq thèses en accès libre ont été lues, quatre
de l'université technique de Munich et une de Virginia Tech. La forme à quatre coefficients y est justifiée « par
symétrie », sans groupe nommé. Deux d'entre elles écrivent que la solution de Johns est « one of four possible
solutions » sous cette forme, la charge et l'unitarité (mediaTUM 601502, p. 29 ; mediaTUM 620327, éq. 4.26), et
renvoient pour les trois autres à un mémoire de 1995 qui n'a pas pu être lu ; ce nombre recoupe les quatre
solutions de la partie B. Les propriétés S réelle, symétrique, S² = 1 y figurent. N'y figurent pas : la lecture par
le groupe du cube, les décomptes 16 et 8, le cas des rotations seules, la famille à main et sa dispersion. Un nœud
dit « rotated » y est décrit : c'est le nœud de Johns dans une base de polarisations tournée de 45°, sans
paramètre libre, et non la famille S(θ). **Lecture : connu en partie.** Que plusieurs solutions existent est
publié ; ce que l'entrée précise est le critère qui retient celle de Johns. La famille à main n'a pas été trouvée
dans ces lectures, ce qui ne l'établit pas comme nouvelle.
**Verdict : le théorème tient ; sa portée est précisée.** Le nœud de Johns est unique sous la symétrie complète du
cube avec la seule isotropie continue ; sous les rotations seules il existe une famille à main, écartée par
l'absence de dédoublement. Pas de découverte : le nœud est de Johns (1987), et la relecture complète du manuscrit
n'a relevé aucune physique nouvelle. Limites : la bibliographie n'est lue qu'en partie : cinq thèses, dont une sur quelques pages seulement, et
aucun des articles d'origine (Johns 1987, les dérivations de 1993 à 1997, les nœuds généralisés, les milieux
chiraux), les sites des revues n'étant pas joignables ; le rapprochement entre les quatre solutions publiées et
celles de la partie B n'est pas vérifié terme à terme ; les lois en q² sont un
ajustement numérique à cinq chiffres, non une démonstration ; la matrice est comparée à celle du dossier, non à
l'article de 1987 élément par élément ; parois, sources et maillage fini ne sont pas étudiés ; aucun spécialiste
n'a relu ce calcul.
