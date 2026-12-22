# Le secteur hadronique de la base — consolidation (R109, 25 septembre 2026)

Tout ce qui suit est recalculé d'un bloc par `hadron_sector.py` (6/6), à partir des entrées de la
base, avec les comparaisons à l'expérience et au réseau et les sensibilités. Les étapes d'origine
sont dans `BASE.md` (R16–R49, R72) ; ce chapitre les réordonne en une seule chaîne.

## 1. Ce que ce secteur est, et ce qu'il n'est pas

- **Des rapports, ancrés sur ƛ_e.** Aucune masse absolue ; tout est une longueur en unités de
  ƛ_e = ℏc/m_e ou une énergie en unités de m_e c², comme la base l'exige (`CONSTRAINTS.md` §1).
- **Indépendant de l'électron.** Rien n'utilise la position de la charge de l'électron, son
  moment, son spin ni son rayon, tous exclus ou suspendus en R100–R108. La seule grandeur de
  l'électron qui entre est m_e, par ƛ_e. L'ancre du secteur est une longueur,
  ℓ₁(9) = (2π/3)·ƛ_e·3^{−2π} = 0,8128 fm ; « le quark est l'électron à l'échelle 9 » se lit
  E_quark = (m_e/2)·3^{2π}, et sous la lecture champ de R104 le facteur 2π/3 est posé, pas dérivé
  de la géométrie de l'électron.
- **Un secteur d'objets étendus.** Le proton mesure 0,84 fm ; les brins chargés à 0,8 fm y sont
  légitimes, là où ils ne l'étaient pas pour l'électron (G_E = 1 à 10⁻³ fm, R100).

## 2. Les entrées

| entrée | valeur | statut | où |
|---|---|---|---|
| ℏc, α, m_e | CODATA | données | — |
| l'exposant p de l'échelle ℓ₁(n) = ℓ₁(3)(3/n)^p | 2π (épinglé par μ et τ à 0,15 % ; fenêtre 6,2758–6,2926) | reparamétré | R14, R55, R73 |
| le compte de brins du nucléon | 9 (p = uud, n = udd, trois brins par quark) | structurel, non dérivé | R28 |
| la section du ruban | carrée, w_e = 4ƛ_e/π², w/ℓ₁ = 6/π³ à toute échelle | conditionnel (g = 2 et trois jonctions, R46, représentation aujourd'hui fermée) | R17, R46, R71 |

## 3. Les règles

1. **Un quantum de circulation par circuit fermé**, d'énergie πℏc/trajet (R40, R47 ; dérivation
   conditionnelle depuis une boucle mère brisée, R87). Posé. R120 : c'est la corde de Nambu–Goto de tension σ à
   J = ½ (√(πσ) = πℏc/ℓ₁(9) = 763 MeV), identité de définitions.
2. **Trois brins par fermion**, charges {−1/3, 0, +1/3} ; u = (+,+,0), d = (−,0,0) ; la couleur
   est la position du brin impair ; p et n ont neuf brins (R28). Dérivé du spectre de charge, brins
   posés.
3. **Un circuit par quark** : des 30 partitions des 9 brins en circuits, seule {3, 3, 3} donne
   Σ1/k = 1, la part statique que μ_p exige (R41). Dérivé sous la règle 1.
4. **Un seul anneau porte le spin et le moment** ; les circuits de quark sont statiques (R72).
5. **La charge d'un quark est sur ses brins chargés** (deux pour u, un pour d) ; la section du
   ruban est la coupure du terme propre (plaque : a = w/4) ; les bras sont à 120° avec les charges
   aux bouts (R43–R45).
6. **Le pôle est la forme de plus basse énergie** dans la section, le bouchon cubique (R5, R72).
7. **La circulation se partage comme la charge** : 2/3, 2/3, −1/3 (R72). Posé (c'est le partage
   de SU(6)).

## 4. La chaîne

1. ℓ₁(9) = (2π/3)ƛ_e·3^{−2π} = 0,8128 fm ; w₉ = w_e·3^{−2π} = 0,1573 fm.
2. Circuit de quark : E_q = πℏc/(3ℓ₁(9)) = 254,2 MeV. Trois circuits : 762,7 MeV = 81,3 % de m_p.
3. Anneau : S = R·E/c = ℏ/2. Trois lectures : masse + spin, E = m_p − 763 = 176 MeV, R = 0,562 fm ;
   μ_p avec e sur l'anneau, R = μ_p ƛ_p = 0,587 fm, E = 168 MeV ; Δ − N = 2E (trois circulations
   alignées, 3ℏ/2), E = 147 MeV, R = 0,672 fm, d'où N = 910 MeV (−3,1 %) et Δ = 1203 MeV (−2,3 %)
   avec un seul rayon. Le rayon n'est pas fixé par la base.
4. Écart n − p : le brin neutre de plus du neutron est un DQD complet, d'énergie bifilaire
   4πK/(9ℓ₁(9)) = (2α/3)·3^{2π}·m_e c² = 2,474 MeV, la partie forte ; le Coulomb du proton, mutuel
   K/(√3ℓ₁) = 1,023 MeV (nul pour p, −0,34 pour n) et propre sur les brins chargés, donne
   1,324 MeV (plaque) ou 1,269 MeV (bouchon).
5. Tension forte : πℏc/ℓ₁(9)² = 938 MeV/fm, √σ = (3/(2√π))·3^{2π}·m_e c² = 430,3 MeV.
6. Force nucléaire : une paire de pôles unitaires, K/s = 2 MeV à s = 0,720 fm.
7. Le pion n'est pas fait de circuits (R42 D) : c'est l'anneau fermé à r_e/2, 2m_e/α = 140,05 MeV.

## 5. Les résultats

| grandeur | base | mesuré / réseau | écart | statut | R |
|---|---|---|---|---|---|
| spectre de charge, couleur, 9 brins | {0, ±1/3, ±2/3, ±1} | idem | exact | dérivé (brins posés) | R28 |
| circuit de quark | 254 MeV | quark constituant ~313 | −19 % | conditionnel (2π, 9) | R41 |
| part statique du nucléon | 763 MeV | 770–813 (μ_p) | −1 à −6 % | dérivé sous la règle 1 | R41 |
| nucléon, total | 910–938 MeV | 938,3 | −3 à 0 % | conditionnel (rayon posé) | R72, R48 |
| Δ − N | 250–351 MeV ; 294 avec R = 0,672 | 294 | ±15 % | conditionnel (rayon) | R48 |
| m_n − m_p, partie forte | 2,474 MeV | 2,52 ± 0,29 (BMW) | 1σ | dérivé | R42 |
| m_n − m_p, total | 1,27 (bouchon), 1,32 (plaque) MeV | 1,293 | −1,9 %, +2,4 % | conditionnel (section, forme du pôle) | R44, R45, R72 |
| part QED implicite | −1,20 MeV | −1,00 ± 0,16 (réseau) ; −0,58 ± 0,16, −0,71 ± 0,06 (dispersif) | 1,3σ ; 3,9σ, 8σ | conséquence, en tension | R44, R117 |
| μ_p/μ_n | −3/2 | −1,460 | +2,7 % | posé (partage) | R72 |
| √σ | 430,3 MeV (σ = 0,185 GeV²) | Regge–Cornell 0,18–0,19 GeV² (424–436) ; réseau dynamique 445 ± 7 (2+1, 2024) ; 458–481 (cités) | centre de la bande phénoménologique ; 2,2σ ; 4–7σ | conditionnel (un quantum par bras), en tension ; **retirée comme prédiction le 22 novembre 2026 : la tension de la corde effective est celle du réseau (R134)** ; avec la forme d'une corde le potentiel publié du réseau donne 455 ± 8 MeV, 3,0 écarts types au-dessus de la base (R139) ; avec la règle publiée de la demi-largeur les spectres donnent 429,4 (+7,5 −7,7) MeV, la base en est à 0,1 écart type, sans portée puisqu'elle est retirée (R151) | R39, R40, R117, R119, R134, R139, R151 ; veille du 13 décembre 2026 (R143) : la température de Hagedorn tirée de la thermodynamique des hadrons sur le réseau, 323 ± 3 MeV, donne √σ = 467 ± 4 MeV par la relation de la corde à quatre dimensions, du côté du réseau |
| pente de Regge α′ = 1/(2πσ) | 0,859 GeV⁻² | 0,888 (ρ–a₂–ρ₃) ; 0,92–0,96 (N, Δ) ; avec masses d'extrémité : 0,74 (η/h) à 0,92 (ω/f), pente commune de six familles 0,883 ± 0,014 | −3 % ; −7 à −10 % ; −2,7 % (1,7 écart type), dans l'enveloppe 0,853–0,903 | conditionnel (σ de la base), non concluant : la pente varie de 20 % selon la famille ; dans l'ajustement publié de neuf familles refait à l'identique, 0,885 ± 0,010 (424 ± 2,5 MeV), la base est à 2,5 écarts types ; avec les masses du PDG 2026, 0,886 ± 0,011 et 2,6 écarts types ; Δ(2420) corrigé à 2450 MeV, pente du Δ 0,89 et non 0,92 ; la détente publiée du fil ne réduit pas l'écart au réseau (2,9 à 3,0 écarts types) ; écart entre la tension du réseau tirée avec la forme d'une corde et celle des spectres : 31 MeV, 3,65 écarts types, 2,97 avec l'enveloppe des familles ; avec la règle publiée de la demi-largeur sur les 21 états légers sans étrangeté, pente 0,863 (+0,032 −0,030) GeV⁻², tension 429,4 (+7,5 −7,7) MeV, écart au réseau de 1,55 et 2,33 écarts types : non tranché, l'écart n'est plus présenté comme établi | R120, R133, R136, R137, R138, R139, R151 |
| boucle fermée, E* = 2√(2πκ)·√σ | 3,545 √σ au demi-quantum (1525 MeV) ; 4,800 √σ au premier niveau de la corde fermée | réseau sans quarks : 0⁺⁺ 3,405(21), 2⁺⁺ 4,894(22), 0⁻⁺ 5,276(45) ; X(2370) de BESIII, 0⁻⁺, 2359 (+13 −14) MeV | +4,1 % ; −1,9 % ; −9,0 % | coïncidence d'échelle : κ n'est pas dérivé, et l'accord arrive par hasard entre une fois sur neuf et une fois sur deux ; la boucle n'a ni spin ni parité et ne dit rien du X(2370) ; l'état 0⁻⁺ du réseau vaut 2400 ± 47 MeV avec la tension du réseau et 2235 ± 23 avec celle des spectres, sans que cela fasse un témoin de l'écart (rapport sans quarks, identification contestée) | R120, R150 |
| force nucléaire | 2 MeV à 0,72 fm | deutéron 2,22 | échelle | calibré | R20, R22 |
| pion | 140,05 MeV | 139,57 | +0,34 % | identification (2m_e/α), coïncidence connue | R16 |
| r_p | ℓ₁(9) = 0,813 ; enveloppe 0,836 fm | 0,841 | −3,3 % ; −0,6 % | coïncidences | R43, R49 |
| m_p = 4ℏc/r_p | 3,998 | 4 | 0,05 % | coïncidence | R20 |
| μ(Δ⁺⁺) | 6,4 μ_N | 3,7–7,5 | dedans | enregistré | R48 |

## 6. Les sensibilités

- **L'exposant** dans la fenêtre des données (6,2758 à 6,2926) : part statique 757–771 MeV,
  √σ 427–435 MeV, partie forte de n − p 2,45–2,50 MeV, total 1,26–1,28 MeV : tout bouge de moins
  de 2 %. L'exposant n'est pas ce qui décide.
- **Le compte 9** : 8 donnerait 364 MeV et √σ = 205 MeV, 10 donnerait 1479 MeV et 834 MeV
  (facteur 3^{2π/…} par brin) : c'est l'entrée qui pèse. Elle vient du contenu uud/udd à trois
  brins par quark, pas d'un ajustement.
- **La largeur du ruban** à un facteur 2 : n − p de 1,13 à 1,41 MeV (−12 à +9 %) ; le logarithme
  se compense presque entre u et d. L'écart n − p ne teste w qu'à un facteur 2 près.
- **Le rayon de l'anneau**, 0,56 à 0,67 fm : part circulante 176 à 147 MeV, N de 938 à 910 MeV.
  C'est le seul nombre non fixé qui pèse sur m_p ; √3 fois le rayon de circuit (0,672 fm) et
  l'enveloppe de trois circuits tangents (0,836 fm = r_p à 0,6 %) sont deux coïncidences de la
  même étoile, sans mécanisme (R49).

## 7. Ce qui est posé, ce qui est coïncidence, ce qui est ouvert

- Posé : le quantum par circuit ; les charges des brins ; le partage 2/3, 2/3, −1/3 ; la forme du
  pôle ; la section carrée ; le compte 9 ; l'exposant (reparamétré).
- Toutes les précisions de ce chapitre sont au niveau du hasard pour une grammaire de cette complexité (R126,
  `look_elsewhere.py` : 224 expressions simples par décade, accord au pour-cent attendu pour chaque cible, aucun
  accord ne survit à la correction du nombre de cibles) ; seule une dérivation ou une prédiction avant mesure
  distinguerait une formule.
- Coïncidences enregistrées, non revendiquées : r_p comme enveloppe de trois circuits ;
  m_p c² = 4ℏc/r_p ; l'anneau à √3 rayons de circuit ; le pion à 2m_e/α.
- Ouvert : ce qui fixe le rayon de l'anneau (et donc m_p à 3 % près ; R113 : pas S = ℏ/2, qui est
  une identité à tout rayon, ni la circulation collective, ni un extremum d'énergie ; et si les
  circuits de quark sont des cercles, l'anneau doit porter un nombre pair de quanta, 1,34 fm ;
  R114 : à ce rayon μ_p = 6,4 μ_N avec le partage, et les 0,44 e que le moment exige dépassent r_p :
  exclu ; la charge circulante sur l'anneau n'a le rayon de charge à aucun rayon ; R115 : les
  circuits de quark à R_c donnent le rapport −3/2 avec SU(6) mais μ_p à −34 % : ce qui porte le
  moment du nucléon est ouvert, seul le rapport tient) ; ce qui épingle l'anneau
  fermé du pion à r_e/2 ; pourquoi 9 et pourquoi 2π (R116 : pas par l'adaptation à Z₀, qui fixe des rapports
  transverses e^π et e^{2π} sans le compte de brins ; 9 = 3 × 3 est le compte, 2π reste reparamétré) ; μ_p exige 0,87 e en circulation au rayon de
  0,67 fm, pas une charge propre (R49) ; les autres lectures de la part circulante donnent le
  neutron de +1,5 à +7 % (R41) ; la section w n'a plus de dérivation depuis que la représentation
  de l'électron à trois jonctions est fermée (R103) : elle reste une entrée à un facteur 2 près.
- Identité (R120) : la règle 1 est la corde de Nambu–Goto à J = ½ ; l'énergie d'anneau du nucléon (176 MeV) est
  l'ordonnée de Regge α₀(N) = −0,26 ; la boucle fermée avec tension a un rayon (0,13 fm) et pèse 2 × 763 MeV ; le
  terme de Lüscher (−64 MeV à ℓ₁(9)) n'est pas dans la base et sort la part statique de 770–813 MeV.
- Fermé en route : nucléons et quarks sur l'échelle des leptons ; masses par comptes de brins ;
  « un joint = un nombre » ; l'enroulement comme force ; le tube de flux ; la densité de charge
  fixe (R18–R31, R33–R39).

## 8. Ce qui tuerait le secteur

- Une détermination sur réseau de la partie QCD de m_n − m_p qui s'écarte de 2,47 MeV de plus que
  son ±0,29 actuel, ou de √σ hors de 420–440 MeV de plus que les 2 % que l'exposant permet : les
  formules (2α/3)·3^{2π}·m_e c² et (3/(2√π))·3^{2π}·m_e c² n'ont aucun nombre libre. État en
  octobre 2026 (R117) : les déterminations dispersives de la part QED (Gasser–Leutwyler–Rusetsky
  0,58 ± 0,16 ; règle de somme 2026 0,71 ± 0,06) mettent la partie QCD à 1,87–2,00 MeV, à 3,7–8σ de
  la formule, mais contredisent aussi le réseau BMW (1,00 ± 0,16) ; une valeur réseau au point
  physique de la partie QCD sous 2,2 MeV à ±0,1 tue la formule. √σ = 445 ± 7 (2024, 2+1 saveurs)
  est à 2,2σ : une seconde détermination au point physique hors de 427–435 à plus de 3σ tue l'autre.
  Veille du 1er novembre 2026 (R118) : rien de neuf ; la coupe QCD/QED dépend du schéma de
  séparation (Cao et al. le notent), seul le total est sans schéma : 1,27–1,32 contre 1,2933 MeV.
  Veille du 21 novembre 2026 (R119) : la bande 420–440 est celle de la phénoménologie (Regge, Cornell), pas du
  réseau ; toutes les déterminations réseau à quarks dynamiques sont au-dessus de la base (445 ± 7 vérifiée ;
  458, 467, 481 citées, non vérifiées à la source), et le σ du réseau est une quantité de fenêtre (brisure vers
  1,1 fm) : la formule doit dire quelle tension elle vise avant qu'un « plus de 3σ » la tue. R120 : la même tension lue en
  corde de Nambu–Goto donne α′ = 0,859 GeV⁻², sous toutes les trajectoires mesurées (−3 à −10 %) et hors de la
  fenêtre de l'exposant : la tension de la base est basse par le compte 9, dans les deux lectures.
- Un écart Δ − N ou un rapport de moments que plus aucun rayon d'anneau unique ne reproduit à
  15 % et 3 %.
- Une règle qui fixerait le rayon de l'anneau et donnerait m_p à mieux que 3 % serait le premier
  vrai test prédictif ; jusque-là le secteur est un ensemble de rapports à 1–3 % avec deux entrées
  structurelles.

## 9. Fichiers

- `hadron_sector.py` : la chaîne entière en un calcul, 6/6 ; `nucleon_ring_radius.py` (R113) : le
  rayon de l'anneau n'est pas fixé par S = ℏ/2, 5/5 ; `data_update_2026.py` (R117) : les deux
  meilleurs nombres contre 2024–2026, 4/4 ; `ring_at_134.py` (R114) : l'anneau à 1,34 fm
  exclu par μ_p et r_p, 4/4 ; `circuit_moments.py` (R115) : le moment par les circuits à R_c,
  rapport oui, grandeur non, 4/4 ; `veille_nov2026.py` (R118), 4/4, et `veille_21nov2026.py` (R119), 5/5 :
  les veilles de novembre 2026 ; `nambu_goto_regge.py` (R120) : la corde de Nambu–Goto avec le σ de la base, 5/5 ; `look_elsewhere.py` (R126) :
  l'effet look-elsewhere sur toutes les précisions du chapitre, 4/4.
- Étapes d'origine : `closed_ring_scale.py` (R16), `quark_star.py` (R20), `quark_y.py` (R22),
  `junction_valence.py` (R24), `nucleon_moments.py` (R25), `three_strand.py` (R28),
  `mode_rule.py` (R29), `pitch_search.py` (R39), `circuit_rule.py` (R40),
  `circuit_partition.py` (R41), `pn_splitting.py` (R42), `coulomb_geometry.py` (R43),
  `log_constant.py` (R44), `partner_screening.py` (R45), `ribbon_width.py` (R46),
  `delta_shape.py` (R48), `ring_radius.py` (R49), `pole_shape.py`, `nucleon_single_count.py` (R72).
