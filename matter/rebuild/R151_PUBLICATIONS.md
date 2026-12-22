# R151 — Publications : la tension tirée des masses contre celle du réseau

Premier des deux contrôles écrits dans `R151_CRITERE.md`. Lecture du 19 décembre 2026 ; citations et nombres
revérifiés contre les textes le 22 décembre, à l'inscription au dossier.

## Verdict

**Connu mais non expliqué.**

Raisons, chacune appuyée sur une phrase lue à la source (sections ci-dessous) :

1. L'imprécision de 5 à 10 % d'une tension tirée d'une pente est écrite depuis 1998 par un spécialiste du réseau
   (Negele), et la dépendance à la trajectoire est tabulée depuis 2001 (Bali : de 424 à 480 MeV selon la lignée).
2. Du côté du réseau, les auteurs écrivent eux-mêmes que la tension dépend de la forme ajustée (TUMQCD : 467 ou
   482 MeV, « inherent uncertainty » ; Bulava et al. : 445 MeV, écart aux précédentes mis sur le compte de la brisure
   de la corde).
3. L'écart lui-même est visible dans trois publications, sans y être traité : Bali et al. 2013 (un spectre calculé
   sur réseau s'accorde mieux aux masses mesurées avec 395 MeV qu'avec 444 MeV), Bonanno et al. 2025 (pente radiale
   calculée 3,65 à 3,95 contre 2,65 mesurée, en unités de la tension), Marczenko, McLerran et Redlich 2026 (295 MeV
   de température de Hagedorn d'après la pente 0,88 GeV⁻², contre 323 d'après le réseau).
4. Aucune source lue ne confronte la tension des trajectoires en spin (424 à 430 MeV) à celle du potentiel statique
   moderne (445 à 482 MeV) pour en expliquer la différence avec des nombres. Le seul mécanisme chiffré trouvé, la
   détente du fil par création de paires (Badalian, Bakker, Simonov 2002 ; Badalian et Bakker 2019), part d'une
   tension fixée par la pente elle-même, 0,18 GeV², et ne la compare pas à la valeur du réseau. Le dossier l'a déjà
   appliqué à la corde tournante avec la tension du réseau (R138) : il ne ferme pas l'écart dans ce modèle.

Le premier contrôle de `R151_CRITERE.md` (« une source publiée traite cet écart et l'explique avec des nombres »)
n'est donc pas rempli par ce qui a été lu. Le second, le calcul (`ds_half_width_rule.py`), décide.

## Ce que vaut cette lecture

- Lu à la source : arXiv (résumé et texte complet extrait du PDF). Vingt articles en texte complet, cinq en résumé
  seul. Les citations ci-dessous ont été retrouvées mot pour mot dans le texte extrait ; les formules et les symboles,
  que l'extraction éclate, sont transcrits. Les textes n'ont pas été lus d'un bout à l'autre : ils ont été parcourus
  par recherche de passages (tension, pente, réseau, largeur). Une phrase pertinente formulée avec d'autres mots a pu
  échapper.
- Recherche par moteur : huit requêtes en termes de physique seulement (confrontation pente contre réseau, règle de
  la demi-largeur, revues, déterminations de la tension en 2025 et 2026, critiques de la règle). Aucune n'a fait
  remonter une confrontation directe pour les trajectoires en spin.
- Non lu : les versions publiées en revue (seules les versions d'arXiv le sont) ; les bases de citations ; les
  ouvrages. Les références de revue sont celles qu'affiche la page arXiv de chaque article.
- Les conversions d'une pente en tension, √σ = √(β/2π) = 1/√(2πα′), sont marquées « conversion de cette note » :
  elles ne figurent pas dans les sources.
- Rien dans ce fichier ne vient de mémoire.

## (a) Quelqu'un a-t-il confronté les deux tensions ?

**J. W. Negele**, « Understanding Hadron Structure Using Lattice QCD », arXiv:hep-lat/9804017 (1998), cours ;
section 3, équations (3.28) et (3.29).
> « √σ = [2πα′]^(−1/2) = 420 MeV. Clearly this flux tube model is a drastic oversimplification, especially for low
> angular momentum states for which the finite width of the tube, the structure of the end caps, and the lack of
> localization of the quarks could all produce large corrections. »
> « I will not regard it as a serious problem if lattice parameters determined from this rough argument disagree at
> the 5 to 10% level relative to those determined from other observables such as direct calculation of hadron
> masses. »

L'écart du dossier vaut 4,8 % (424 contre 445) à 6,9 % (424 contre 455) : il tombe dans la marge annoncée. La
phrase donne des causes possibles, pas de calcul.

**G. S. Bali**, « QCD forces and heavy quark bound states », Phys. Rept. 343 (2001) 1, arXiv:hep-ph/0001312 ;
section 2.1, table 2.2 « String tensions from Regge trajectories » (√σ en MeV) : π, b1 : 469(6) ; ρ, a2 : 429(2) ;
ω, f2 : 436(8) ; φ, f2′ : 437(5) ; K, K1 : 480(4) ; K*, K2* : 424(5).
> « For the two Regge trajectories starting with a pseudo-scalar (π and K), one finds values, 470 MeV < √σ <
> 480 MeV, while all other numbers scatter between 424 and 437 MeV. The value extracted from the ρ, a2, …
> trajectory, which is the most linear one, is √σ = (429 ± 2) MeV. »
> « Interestingly, the slope of the Cornell potential is in qualitative agreement with √σ ≈ 430 MeV, the estimate
> of the string tension from Regge trajectories of light mesons »
> Section 4.10 : « the value, √σ = 440 MeV, for the string tension, is intended to serve as a guide to what one
> might expect in "real" QCD. »

En 2001 les deux tensions passent pour concordantes (« qualitative agreement ») : le réseau de l'époque, sans quarks
dynamiques, n'a pas d'échelle propre, et la tension y est posée à 440 MeV.

**J. Greensite**, « The Confinement Problem in Lattice Gauge Theory », Prog. Part. Nucl. Phys. 51 (2003) 1,
arXiv:hep-lat/0301023 ; section « What is Confinement? », équations (8) et (9).
> « the slope of the Regge trajectories is approximately α′ = 1/(2πσ) ≈ 0.9 GeV⁻² implying an energy/unit length of
> the line between the quarks […] of magnitude σ ≈ 0.18 GeV² ≈ 0.9 GeV/fm »
> « the slopes of the different trajectories are slightly different »

Conversion de cette note : 0,18 GeV² donne 424 MeV. Aucune confrontation au potentiel statique.

**G. S. Bali, F. Bursa, L. Castagnini, S. Collins, L. Del Debbio, B. Lucini, M. Panero**, « Mesons in large-N
QCD », JHEP 06 (2013) 071, arXiv:1304.4437 ; sections 2 et 3.9.
> « Using the ad hoc value σ = 1 GeV/fm »
> « F̂∞ fixes the lattice spacing to a = 0.10 fm and the string tension to σ = (395 MeV)². This value leads to a
> better agreement between the large-N meson spectrum and the experimental masses than the previously used estimate
> σ = (444 MeV)² »

Constat publié : un spectre de mésons calculé sur réseau en unités de la tension s'accorde mieux aux masses mesurées
avec une tension plus basse. Calcul sans quarks dynamiques, à grand nombre de couleurs ; pas d'explication.

**C. Bonanno, M. García Pérez, A. González-Arroyo, K.-I. Ishikawa, M. Okawa**, « Non-perturbative determination
of meson masses and low-energy constants in large-N QCD », arXiv:2508.05446 (août 2025 ; la page arXiv n'affiche pas
de référence de revue) ; section 3.4, équations (3.26) à (3.34). Actes : arXiv:2603.01583 (mars 2026), section 3.
> « This definition stems from the combination of the physical value of the string tension [111], √σ = 445 MeV »
> (la référence [111] est Bulava et al. 2024)
> « μr/√σ = 3.65(21) (π radial trajectory) » ; « μr/√σ = 3.95(24) (ρ radial trajectory) »
> « These numbers can be compared with the slope found from a linear fit in n to experimental π and ρ mass data:
> μr/√σ ≈ 2.65 »
> Actes : « Conversion to "physical units" is done for illustrative purposes only. We used √σ = 445 MeV » ;
> « Interestingly, our large-N result is larger but in the same ballpark of the physical determination from
> experimental meson mass data »

C'est la seule confrontation directe trouvée entre la tension du réseau et une pente mesurée. Elle porte sur les
trajectoires radiales, à grand nombre de couleurs et à la limite chirale. Le désaccord vaut 38 à 49 % sur μr
(conversion de cette note : 3,65 / 2,65 et 3,95 / 2,65) et il est jugé « in the same ballpark ». Les trajectoires
en spin ne sont qu'évoquées, en note. Masse du ρ calculée : 1,783(47) √σ à la limite chirale, soit 793 ± 21 MeV
avec 445 (conversion de cette note) : pas de désaccord visible sur cet état.

**M. Marczenko, L. McLerran, K. Redlich**, « Hadron spectra and thermodynamics for all quark flavors from a
universal Hagedorn temperature », Phys. Rev. D 114, 114017 (2026), arXiv:2603.28668 (version 2, 10 décembre 2026) ;
introduction et section II.
> « Within the four-dimensional string model, the Hagedorn temperature is linked to the fundamental QCD string
> tension through TH/√σ = √(3/(2π)). Recent lattice determinations of σ imply TH = 300-340 MeV [25, 26], in
> agreement with the independent determination TH = 323(3) MeV from light-hadron thermodynamics [27]. »
> « We considered both fixed TH = 323(3) MeV and TH ≃ 295 MeV implied by the corresponding Regge slope
> α′ ≈ 0.88 GeV⁻² adopted in Ref. [32]. Neither prescription preserves the simultaneous agreement with the
> open-charm meson and charmed-baryon pressures and the correlations of conserved charges […] A systematic and
> detailed determination of effective endpoint corrections is left for future work. »

La référence [32] est l'article de 2014 de Sonnenschein et Weissman, celui que le dossier reproduit. C'est le
troisième témoin de R143. Conversions de cette note : 295 MeV correspond à 427 MeV de tension, 323(3) à
467,4 ± 4,3, la fourchette 300 à 340 à 434 à 492. Les deux valeurs sont posées côte à côte ; la différence n'est pas
discutée et la suite est renvoyée à plus tard.

**M. Marczenko, K. Redlich**, « Evidence for quark-diquark structure of baryons from fluctuations of conserved
charges », Phys. Rev. C 114, 025205 (2026), arXiv:2601.22902 ; sections III et IV.
> « Using phenomenologically relevant values √σ ≃ 450–500 MeV [38], one obtains TH of the order of 300 MeV »
> « The recent estimates, √σ = 0.485(6) GeV [40] and √σ = 0.4817(97) GeV [46], give TH = 0.335(4) GeV and
> TH = 0.3329(67) GeV, respectively. »
> « This procedure yields a Hagedorn temperature TH = 323(3) MeV. »

> Section III, ajustement du nombre cumulé d'états du PDG entre 0,77 et 2 GeV : « The resulting value is
> TH = 340.1 ± 0.3 MeV. »

Les références [40] et [46] sont un calcul sans quarks dynamiques (Athenodorou et Teper) et TUMQCD. Le comptage des
états mesurés y donne 340 MeV de température (492 MeV de tension, conversion de cette note), le réseau 323 (467) :
par cette voie les masses mesurées donnent une tension plus haute que le réseau, à l'inverse des pentes. Ce témoin
ne penche donc pas d'un seul côté.

**Y. Makeenko**, « An interplay between static potential and Reggeon trajectory for QCD string », arXiv:1103.2269
(Phys. Lett. B, 2011) : relie les deux objets en théorie ; aucune valeur mesurée n'y est confrontée.
**R. Kitano, M. Nakamura, N. Yokoi**, arXiv:1202.3260 (Phys. Rev. D 86, 014510) : résumé seul, sans rapport direct.

## (b) La règle de la demi-largeur

**P. Masjuan, E. Ruiz Arriola, W. Broniowski**, « Systematics of radial and angular-momentum Regge trajectories
of light non-strange qq̄-states », Phys. Rev. D 85, 094006 (2012), arXiv:1203.4782.

- La règle, section II (« Uncertainties of resonance positions ») :
  > « even for broad states we expect the masses obtained from various methods to be compatible within their
  > corresponding M ± Γ/2 intervals »
  > « we refer to this mass uncertainty estimate of the resonance mass as the half-width rule »
  Résumé : « weight of each resonance inversely proportional to its half-width squared, (Γ/2)² ».
- Mise en pratique : équation (4), χ² = Σ ((Mn² − M²n,exp) / (Γn Mn))². Note 2 : variante en masse, « which does not
  alter much in the results ». Section III : « In all our M²-plots we take, in line with the half-width rule, the
  error to be given by ΔM² = ±ΓM. »
- États : « all light-quark states with baryon number zero listed in the 2011 edition of the Particle Data Tables »,
  hors étrangeté.
- États très étroits. Trajectoires radiales : « the stable π(140) state is not used in the fit » (note 3 : « One
  expects a strong non-linearity for the Goldstone bosons ») ; « the first state, η(548), is not used in the linear
  fit » ; ω(782) est gardé. Trajectoires en spin, table I : l'état fondamental fixe l'ordonnée, sans erreur
  (η : M²(0) = 0,30(0) GeV² ; π : 0,018(0)).
- Pentes en spin, table I (β en GeV², α′ en GeV⁻²) : η 1,22(10) et 0,82(7) ; ρ 1,19(10) et 0,84(7) ; π 1,29(11) et
  0,78(7) ; a2 1,09(18) et 0,92(15) ; a0 1,02(12) et 0,98(12) ; f2 1,15(16) et 0,87(12) ; f0 1,20(17) et 0,83(12) ;
  f0′ 1,13(12) et 0,88(9) ; ω 1,09(11) et 0,92(9).
  > Section IV : « The weighted average result for the angular trajectories yields β = 1.16(4) GeV². »
  > Même section : « If one considers, instead, the spread of central values […] one obtains β = 1.15(8) GeV² »
- Pente radiale : « a = 1.35(4) GeV² » ; les deux pentes diffèrent « at a statistically significant level of
  4.5 standard deviations ».
- Tension : l'article n'en donne aucune et ne cite pas le réseau pour la tension. Conversion de cette note :
  1,16(4) GeV² donne 429,7 ± 7,4 MeV ; 1,15(8) donne 427,8 ± 14,9 MeV.

Avec la règle, la valeur centrale ne bouge presque pas (430 contre 424 MeV) ; c'est l'incertitude qui change, de
± 2,5 à ± 7 ou ± 15 MeV.

**Objection publiée à la règle. J. R. Peláez**, « Light Meson Resonances », arXiv:2509.08648 (septembre 2025) ;
section 4.10.
> « The complex part of αi is related to the width of the state (and should not be considered the uncertainty in the
> mass, as is very often incorrectly done) »
> « with a universal slope α′ ≃ 0.8 GeV⁻², is a fairly good approximation for many mesons and baryons » ; « In the
> case of QCD, this string picture is just a toy model »

Conversion de cette note : 0,8 GeV⁻² donne 446 MeV, et la fourchette qu'il cite, 0,8 ± 0,1, couvre 420 à 477 MeV.

**S. S. Afonin**, « Linearity, Nonlinearity and Universality of Regge Trajectories in Light Mesons: a Statistical
Approach », arXiv:2607.11583 (juillet 2026).
> « Experimental uncertainties in the masses of light mesons are not simply experimental errors as considered in
> statistics […] the extracted resonance mass is reaction-dependent (this is not an error but a manifestation of the
> underlying physics) »
> « the standard χ² method (weighted least-squares) yields unreliable results and requires modification »

Il ajuste sans poids. Table 5, 73 points : avec une pente commune au nombre radial et au moment orbital,
1,142 ± 0,039 GeV² ; avec deux pentes, 1,121 ± 0,045 pour la radiale et 1,162 ± 0,044 pour l'orbitale, celle que
l'article égale à 2πσ. Conversion de cette note : 426,3 ± 7,3 MeV pour la pente commune, 430,0 ± 8,1 pour la pente
orbitale. Aucune mention du réseau.

## (c) Les sources déjà citées au dossier, et celles des mêmes auteurs

**J. Bulava, F. Knechtli, V. Koch, C. Morningstar, M. Peardon**, « The quark-mass dependence of the potential
energy between static colour sources in the QCD vacuum with light and strange quarks », Phys. Lett. B 854 (2024)
138754, arXiv:2403.00754.
> Résumé : « the QCD string tension is found to be √σ = 445(3)stat(6)sys MeV »
> Section 5 : « A recent determination in Nf = 2 + 1 + 1 QCD [47] gives √σ = 467(7) MeV or 482(7) MeV depending on
> the type of Cornell fits to the ground state potential used for distances below 1 fm. This shows there are
> important physical effects in the string tension generated by the phenomenon of string breaking. »

La tension y sert aux modèles de fragmentation (modèle de Lund, Pythia). Le mot « Regge » n'apparaît pas.

**TUMQCD (N. Brambilla, R. L. Delgado, A. S. Kronfeld, V. Leino, P. Petreczky, S. Steinbeißer, A. Vairo,
J. H. Weber)**, « Static energy in (2+1+1)-flavor lattice QCD: Scale setting and charm effects », Phys. Rev. D
107, 074503 (2023), arXiv:2206.03156 ; sections III.B et IV.B, équations (4.18) à (4.22).
> « r0 = 0.4547 ± 0.0064 fm » ; « √(σ r0²) = 1.077 ± 0.016 (A = Ar0) » ; « √(σ r0²) = 1.110 ± 0.016 (A = π/12) »
> « The difference between the results in Eqs. (4.21) and (4.22) must be regarded as a measure of the inherent
> uncertainty of defining the string tension in QCD in an intermediate regime between Coulomb behavior at small
> distances and string breaking at large distances. »
> « As the string tension is not the main objective of this work, we simply present both choices »

Conversion de cette note : 467,4 ± 9,6 et 481,7 ± 9,7 MeV (Bulava et al. citent 467(7) et 482(7)).

**J. Sonnenschein, D. Weissman**, « Rotating strings confronting PDG mesons », JHEP 08 (2014) 013,
arXiv:1402.5603. Le mot « lattice » n'y figure pas. Section 3.3, sur la mesure d'écart :
> « A more common definition of χ² would have the standard deviation σi = ΔMi² in the denominator, but we have used
> Mi². We do this mostly for reasons of practicality. The high accuracy to which some of the meson's masses are
> known makes χ² (when defined using σi as the denominator) vary greatly with very small changes in the fitting
> parameters. »

Leur mesure d'écart pèse donc chaque état par sa masse, pas par une erreur de mesure : le ± 2,5 MeV que le dossier en
tire (R136, R137) est une dispersion autour du modèle, pas une incertitude de mesure. Une autre phrase de l'article,
« it is hard to estimate the realistic value of the error in such a measurement » (section 4), porte sur les masses
d'extrémité tirées de trajectoires de trois points, pas sur la tension.
**Des mêmes auteurs** : « Quantizing the rotating string with massive endpoints », JHEP 06 (2018) 148,
arXiv:1801.00798 : théorique, pas de nouvel ajustement ni de réseau. « Excited mesons, baryons, glueballs and
tetraquarks », Eur. Phys. J. C 79 (2019) 326, arXiv:1812.01619 : le réseau n'y est cité que pour les boules de glu.
**J. Sonnenschein**, « Holography Inspired Stringy Hadrons », arXiv:1602.00704 (2016), section 6 :
> « To get the masses M in MeV one has to fix the scale by setting the value of T. This introduces an additional
> uncertainty in the obtained values. » ; « a typical value of the string tension √T = 430 MeV (α′ = 0.84 GeV⁻²) »

**A. M. Badalian, B. L. G. Bakker**, « Dynamics of the quark-antiquark interaction and the universality of Regge
trajectories », Phys. Rev. D 100, 034010 (2019), arXiv:1901.10280 ; résumé, introduction et section VI.
> « the leading RT in the (M², J)-plane has a linear behavior with the slope βJ(exp.) = 2πσ = 1.13(1) GeV², which
> corresponds to the value of the string tension σ = 0.180(2) GeV² in the string models »
> « Precisely such a linear CP with string tension σ = 0.18 GeV², fixed by the slope of leading angular-momentum
> RT, was used in the relativistic models »
> « if the conventional value of σ = 0.180 GeV² is taken, then all parameters of the RT (5) are significantly
> larger that those extracted from the experimental data […] the orbital slope βl = 1.44 GeV² is by 21% larger than
> βl(exp.) = 1.13 GeV² of the leading RT. »
> « Due to the flattening effect the radial slope βn and the orbital slope βl of the Regge trajectories decrease by
> ∼ 30% as compared to those in linear CP, while the string correction decreases only the orbital slope by the
> value ∼ 10%. »
> « in lattice QCD a flattening of the CP at r ≳ 1.2 fm is seen with large uncertainties »

Conversion de cette note : 0,180(2) GeV² donne 424,3 ± 2,4 MeV, la valeur du dossier. Ici le lien entre pente et
tension dépend du modèle à 10 ou 30 % près, et la tension est fixée par la pente : la valeur du réseau n'est pas
confrontée. C'est la fonction d'aplatissement de cet article que R138 a appliquée à la corde tournante.
**A. M. Badalian, B. L. G. Bakker, Yu. A. Simonov**, « Light meson radial Regge trajectories », Phys. Rev. D 66,
034026 (2002), arXiv:hep-ph/0204088 ; introduction et section IV.
> « the string between a light quark and antiquark is not modified by open channels and has the same string tension
> σ0 ≃ 0.18 GeV² as the string between a static quark Q and antiquark Q̄ »
> « (α′L)⁻¹ = (6.95 ± 0.02)σ0 » ; « σ0 ∼ 0.18 − 0.19 GeV² defines the common scale of the modified string potential
> and can be fixed by the Regge slope of the leading L-trajectory »

Table II de cet article, tension moyenne vue par les états de la trajectoire principale pour σ0 = 0,19 GeV² :
0,188 ; 0,187 ; 0,184 ; 0,179 ; 0,168 GeV² pour L = 0 à 4. Conversion de cette note : de 434 à 410 MeV, pour
436 MeV au départ. C'est un mécanisme chiffré qui va dans le bon sens, mais il part de l'égalité des deux tensions
et ne traite pas l'écart à la valeur moderne du réseau.
**A. M. Badalian, B. L. G. Bakker**, Phys. Rev. D 93, 074034 (2016), arXiv:1603.04725 : résumé seul.

**S. S. Afonin, revues plus anciennes** : « Towards understanding broad degeneracy in non-strange mesons », Mod.
Phys. Lett. A 22 (2007) 1359, arXiv:hep-ph/0701089 ; « Properties of new unflavored mesons below 2.4 GeV », Phys.
Rev. C 76, 015202 (2007), arXiv:0707.0824 ; avec I. V. Pusenkov, Phys. Rev. D 90, 094020 (2014), arXiv:1411.2390.
Résumés seuls : ils portent sur le regroupement des masses et la forme des trajectoires, pas sur la tension du
réseau. Les textes n'ont pas été lus.

## (d) 2025 et 2026

- Aucune nouvelle valeur de la tension par le potentiel statique au point physique n'a été trouvée après Bulava et
  al. (2024). Même constat que R143, par une autre recherche.
- Bonanno et al. (août 2025, actes de mars 2026) : première confrontation chiffrée entre la tension du réseau et
  une pente mesurée, pour les trajectoires radiales (voir (a)).
- Peláez (septembre 2025) : objection à l'emploi de la largeur comme incertitude de la masse (voir (b)).
- Marczenko et Redlich (janvier 2026), Marczenko, McLerran et Redlich (mars, révisé en décembre 2026) : la
  température de Hagedorn comme troisième lecture de la tension (voir (a)).
- Afonin (juillet 2026) : ajustement sans poids de 73 états, pente commune 1,142 ± 0,039 GeV² (voir (b)).

## Tableau : les tensions lues, en MeV

| Origine | Valeur | Source | Nature |
|---|---|---|---|
| Pente, lignée du ρ | 429 ± 2 | Bali 2001, table 2.2 | publiée |
| Pentes, six lignées | 424 à 480 | Bali 2001, table 2.2 | publiée |
| Pente « typique » | 430 | Sonnenschein 2016 | publiée |
| Pente 0,180(2) GeV² | 424,3 ± 2,4 | Badalian et Bakker 2019 | conversion de cette note |
| Pentes en spin, demi-largeur | 429,7 ± 7,4 | Masjuan et al. 2012, β = 1,16(4) | conversion de cette note |
| Même source, dispersion | 427,8 ± 14,9 | Masjuan et al. 2012, β = 1,15(8) | conversion de cette note |
| Pente commune sans poids, 73 états | 426,3 ± 7,3 | Afonin 2026 | conversion de cette note |
| Même source, pente orbitale | 430,0 ± 8,1 | Afonin 2026 | conversion de cette note |
| Corde tournante, 38 états | 423,7 ± 2,5 | dossier, R137 | calcul du dossier |
| Potentiel statique | 445(3)(6) | Bulava et al. 2024 | publiée |
| Même potentiel, forme d'une corde | 454,8 ± 8,1 | dossier, R139 | calcul du dossier |
| Potentiel statique, deux formes | 467,4 ± 9,6 ; 481,7 ± 9,7 | TUMQCD 2023 | conversion de cette note |
| Température de Hagedorn 323(3) | 467,4 ± 4,3 | Marczenko et Redlich 2026 | conversion (R143) |
| Constante de désintégration, grand N | 395 | Bali et al. 2013 | publiée |
