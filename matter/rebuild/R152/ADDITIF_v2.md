# Additif au critère du front auto-formé, écrit avant toute simulation de la ligne non linéaire

Date : 22 décembre 2026 ; version 2 du 24 décembre 2026 (section 14). Le critère du même jour (« Le front que l'impulsion crée elle-même : critère écrit avant le
calcul », empreinte SHA-256 2bff643026fd090fdea440b80afa2cf481c9f35ad5acbbf31f4a9f1e26cf6cc6) reste gelé : pas un mot
n'en est récrit. Cet additif le précise là où sa lettre ne suffit pas pour calculer, et lui ajoute une grille
complémentaire. Il est scellé par empreinte avant tout tir de la ligne non linéaire. En cas de désaccord entre les
deux textes, le critère gelé l'emporte pour tout ce qu'il fixe : seuils, lois, échelons, pertes, grille, sonde,
tolérances des contrôles, issues, attendu, règle « aucun réglage après coup ». L'additif l'emporte pour les
définitions opératoires, que le critère ne donnait pas. Les écarts à la lettre du critère sont ceux de la liste de
la section 2, et eux seuls.

Cet additif a été relu avant son scellement par huit relecteurs indépendants, sans simulation de la ligne non
linéaire (dossier `relecture/` ; version relue : empreinte 3e38c2c9…8063). Leurs constats sont intégrés ici ; le
principal : le contrôle du pas de temps, tel qu'il était écrit, échouait sur un front connu, ce qui aurait arrêté
le calcul sans issue.

État au moment de l'écriture. Accord de l'auteur reçu pour le calcul. Préparation faite par seize études
indépendantes, sans aucune simulation temporelle de la ligne non linéaire : cinématique du bord (deux calculs
séparés, 610 nombres concordants à 2·10⁻¹⁴ près), réseau de Toda, forme du bord, modèle de pertes, quatre lectures
adverses du critère, trois protocoles de lecture, quatre recherches de publications. Seuls ont tourné des calculs
algébriques, des profils stationnaires résolus sur le réseau, et les scripts de référence R140 et R141 (front imposé,
ligne linéaire). Les rapports sont dans `theorie/`, `critiques/`, `protocoles/`, `lit/` ; ils éclairent, ils ne lient
pas : seuls le critère gelé et cet additif fixent le calcul.

## 1. Ce que la préparation a établi, sans simulation

1. **Vitesse du bord.** Pour un bord stationnaire entre le repos et un palier uniforme, la conservation de la charge
   et du flux donne, exactement pour l'échelle discrète, U² = V₂/(L Q(V₂)) et I₂ = U Q(V₂) = V₂/(L U), avec
   1 < U < c₂ pour toute capacité décroissante (démontré deux fois ; même formule lue dans arXiv:2401.05261 et
   arXiv:2408.01463). U n'est donc pas libre : 1,230 à 1,275 pour l'échelon 4/9, 1,120 à 1,132 pour l'échelon 0,64,
   et non le 1,2 imposé en R140 et R141. Tout choc de ce type remplit la condition d'horizon.
2. **Bande de la raie basse.** À ces vitesses la bande où la raie basse existe tombe à 0,166 à 0,218 (échelon 4/9)
   et 0,069 à 0,080 (échelon 0,64), contre 0,256 en R140. Avec les trois fréquences du critère (0,40 ; 0,66 ; 0,90
   en pulsation), la raie basse n'existe que pour 11 couples (cas, fréquence) sur 24, jamais aux trois fréquences
   d'un même cas, et nulle part à 0,90. La condition b, qui demande trois fréquences, n'est alors évaluable nulle
   part : si la vitesse mesurée confirme la vitesse de saut, **le critère gelé ne peut pas rendre OUI, quel que soit
   le comportement de la ligne**. C'est un défaut du critère, repéré avant tout calcul ; ce n'est pas un résultat.
3. **Pertes.** R141 ne code aucune loi en fréquence : deux résistances constantes, choisies selon que la bobine est
   devant ou derrière un front imposé qui ne porte aucun courant. Un échelon auto-formé porte le courant continu I₂ ;
   lui appliquer la résistance des raies ferait tomber le bord à 21 à 35 % de V₂ (Qb = 200) ou 4 à 11 % (Qb = 100) à
   la cellule de lecture (estimé). La lettre du critère, « résistance montant comme la racine de la fréquence »,
   demande une résistance nulle en continu ; elle ne dit pas comment la réaliser dans le temps.
4. **Sans pertes**, aucun bord stationnaire n'existe entre deux états uniformes : il faudrait évacuer 6,4 à 6,7 %
   (échelon 4/9) ou 3,7 % (échelon 0,64) de la puissance entrante (démontré). Le bord devient une zone
   d'oscillations qui s'élargit.
5. **Contrôle 5.** Derrière un soliton isolé la ligne revient au repos : aucune des deux raies n'y existe, pour
   aucune loi, intégrable ou non (démontré). Ce contrôle éprouve le code ; il ne dit rien de la raison 2 du critère.
6. **Lecture.** Le critère ne fixe ni la longueur exacte, ni le point de lecture, ni la définition de l'action, ni
   la correction des pertes, ni le sens de « 300 fois les raies, soit 50 dB », ni les quantificateurs du verdict. Selon ces
   choix, les mêmes enregistrements de R141 donnent un rapport de 0,92 à 5,4 fois la référence.
7. **Publications.** Antériorité « voisine » dans les quatre recherches : aucun calcul ni mesure trouvé de la
   conversion d'une sonde en deux raies par le front qu'une impulsion forme elle-même dans une ligne à diodes, lu
   comme un horizon. Détail en section 12.

## 2. Ce qui ne change pas

- Les sept seuils : 80 %, 15 %, 15 %, 5 %, 300 fois pour OUI ; 50 % et 30 % pour NON ; les trois issues, auxquelles
  s'ajoutent des mentions et le cas « pas d'issue » (section 9).
- Les quatre lois (m = 0,5 ; 0,75 ; 1 ; 1,5), les deux échelons, les cinq niveaux de pertes, la forme 4 × 2 × 5 × 3
  de la grille, la sonde à 10⁻³ V₂, les deux tirs de signes opposés, la lecture de la tension en une cellule fixe.
- Le OUI et le NON réservés aux pertes réalistes : Qb = 200 ou 100, résistance en racine de la fréquence.
- Les tolérances chiffrées des cinq contrôles ; leurs objets sont précisés, avec les écarts déclarés ci-dessous.
- L'attendu daté (non ; une chance sur cinq) et ses deux raisons. Les ajouts de la section 11 ne les remplacent pas.
- « Aucun réglage après coup. » Tout ce qui suit est fixé avant le premier tir de la ligne non linéaire.

Écarts déclarés à la lettre du critère, et eux seuls : (1) contrôle 2, énergie jugée sur le défaut extrapolé à pas
nul ; (2) contrôle 5, jugé aux pas 1/96 et 1/24 ; (3) portée de sa dernière phrase (section 10.1, point 5) ;
(4) pertes en racine réalisées par un seul opérateur, non par les deux résistances de R141 ; (5) portes de
lisibilité, lecture tolérée, colonne de translation exclue du bilan comme la porteuse ; (6) deux phases de sonde
par cas ; (7) « pas d'issue » et mentions d'un OUI ; (8) pari rapporté à l'issue B. Pour (1) et (2), le rapport
donne aussi les valeurs au pas de la grille.

## 3. Montage, précisé

### 3.1 Équations, unités, bouts

L = 1 par bobine, C(0) = 1, φ = 1. Ligne de N = 400 condensateurs (cellules 0 à 399) et 399 bobines ; lecture à la
cellule 267. Condensateur n : charge Q_n, tension V_n = V(Q_n), avec Q(V) = ((1+V)^(1−m) − 1)/(1−m) pour m ≠ 1 et
Q(V) = ln(1+V) pour m = 1 ; en sens inverse V(Q) = (1 + (1−m) Q)^(1/(1−m)) − 1 pour m ≠ 1 et V(Q) = exp(Q) − 1 pour
m = 1. Bobine n, entre les cellules n et n+1 : courant I_n. Sans pertes : dQ_n/dt = I_{n−1} − I_n et
L dI_n/dt = V_n − V_{n+1}. Si une charge sort du domaine de la loi (1 + (1−m) Q ≤ 0), le tir s'arrête et le cas est
rapporté « hors domaine ». Aux cellules 0 et 399 le test porte sur 2Q : 1 + 2 (1−m) Q ≤ 0.

Front imposé. Pour le contrôle 1, le témoin positif et le complément H3, le même pas de temps sert une ligne
linéaire à capacité commandée : V_n = Q_n/C_n(t), avec C_n(t) = 1 − (1 − 1/c_b²) · ½ (1 − tanh((n − U (t − t₀))/W)),
W étant la raideur du front en cellules ; κ est alors la pente de 1/√C au point où 1/√C = U, comme en R140 :
κ = U³ (1 − 1/U²)(1/U² − 1/c_b²) / ((1 − 1/c_b²) W), soit 0,475200 pour U = 1,2, c_b = 1,5, W = 0,5. En front
imposé, C_n est pris à l'instant t du pas, s = 2/C_n(t) aux bouts, ε = 10⁻³, et il n'y a pas d'échelon de f.é.m.

Bouts comme en R141 : demi-condensateur aux cellules 0 et 399 (charge Q = ½ Q(V), soit V = V(2Q)) ; générateur de
résistance interne 1 à la cellule 0 ; résistance 1 à la cellule 399. Le traitement du pas aux bouts est celui de
R141, où l'inverse de la capacité est remplacé par le rapport s = V/Q de la cellule de bout à l'instant courant
(s = 2 pour |Q| < 10⁻⁸) : Q⁺ (1 + a) = Q (1 − a) + Δt (v_s − I_0) à l'entrée et Q⁺ (1 + a) = Q (1 − a) + Δt I_398 à la
sortie, avec a = ½ Δt s. I_0 et I_398 sont les courants de l'étape 2 du même pas, s est celui de l'étape 1. Ce pas
de bout est d'ordre 1 en Δt pour la loi des diodes, d'ordre 2 pour la ligne linéaire.

### 3.2 Schéma et pas de temps

Saute-mouton de R140 et R141 : charges aux pas entiers, courants aux demi-pas. Un pas, de t à t + Δt : (1) tensions
V_n = V(Q_n) ; (2) courants ; (3) variables de mémoire des pertes ; (4) charges, la f.é.m. du générateur étant prise
à t + Δt/2. Le premier pas part de t = 0 : charges à t = 0, courants et mémoires à t = −Δt/2, tous nuls. La
tension enregistrée au pas entier t est celle de l'étape 1. **Pas de la grille : Δt = 1/12.** Le pas 1/6 de R141
ne sert qu'au contrôle 1 : la relecture a montré qu'il n'est pas convergé à 2 % sur un front connu (rapport déplacé
de 2,1 à 2,2 % à la plus haute fréquence, phase de sonde éliminée), alors que le pas 1/12 l'est (0,5 à 0,7 %). La
condition de stabilité Δt < 1/c_max, c_max étant la plus
grande vitesse d'onde locale atteinte, est vérifiée après coup sur chaque tir.

### 3.3 Générateur

f.é.m. totale v_s(t) = e(t) + p(t).

- Échelon : e(t) = E₂ · ½ (1 + tanh((t − t₀)/0,9102392)), soit 2 unités de 10 à 90 %, tenu jusqu'à la fin du tir.
  E₂ = V₂ + I₂ avec I₂ = √(V₂ Q(V₂)) : c'est la f.é.m. qui laisse V₂ derrière un bord stationnaire (une f.é.m. de
  2 V₂ serait 6 à 12 % trop forte). Valeurs au tableau 3.6. Le palier obtenu est mesuré et rapporté,
  sans retouche.
- Sonde : p(t) = 2 s ε f(ω_p (t − t₀ + 1)) · ½ (1 + tanh((t − 30)/6)) · ½ (1 − tanh((t − (t₀ − 1))/3)), avec
  ε = 10⁻³ V₂ et s = 0 (impulsion seule), ±1, ±2 ou ±10. C'est le protocole de R141, à ceci près que la phase est
  repérée à la coupure et que chaque cas est tiré deux fois, f = sin puis f = cos (section 5) : la relecture a
  montré que le rapport lu sur un seul tir dépend de cette phase, de 3 à 13 % selon les pertes, et que la moyenne
  des deux tirs en quadrature ramène cet effet sous 0,7 %.
- Horaire : t₀ = (1/6) × entier le plus proche de 6 (N/v_p + 60), v_p étant la vitesse de groupe v(k_p) de la
  relation 3.5 au pas de la grille, pertes de la configuration comprises, avec k_p = Re k(ω_p). Le t₀ d'un cas est
  calculé une fois, au pas de la grille, et repris tel quel aux autres pas. Pour l'impulsion seule, t₀ = 30. Fin
  du tir à t₀ + 400. Les fenêtres de lecture finissent avant t₀ + 320, avant tout retour du bout de ligne au point
  de lecture ; ce retour peut arriver dès t₀ + 369 (échelon 4/9, sans pertes) : les nombres comptés « jusqu'à la
  fin du tir » en section 6 peuvent le contenir, et le rapport le signale.

### 3.4 Pertes : un seul opérateur pour toute la ligne et tout le signal

Aucune zone, aucune bascule : la même impédance de pertes est en série avec chaque bobine, devant comme derrière le
bord, pour la sonde comme pour l'impulsion. Qb est le facteur de qualité de la cellule à la pulsation Ωs, porteuse
nominale du cas : Ωs = U_saut k_s, k_s étant la racine de U_saut k = 2 c₂ sin(k/2), en temps continu (tableau 3.6).
Ωs est fixé avant le tir et ne dépend d'aucune mesure.

- **Aucune perte.**
- **Racine de la fréquence, Qb = 200 et 100** (pertes réalistes). Cinq sections « résistance R_j en parallèle avec
  une inductance L_j = R_j τ_j », en série avec chaque bobine : Z(s) = Σ_j R_j s τ_j/(1 + s τ_j). Résistance nulle
  en continu, égale à Ωs L/Qb à Ωs, à 3,1 % au plus de la loi en racine sur [0,003 ; 4] (2,1 % avant la
  normalisation à Ωs). Qb est la valeur du temps continu : dans le schéma, le facteur de qualité d'une onde libre
  à Ωs vaut 0,999 Qb au pas 1/12.
  τ_j = 0,3750011311 ; 2,458892714 ; 16,12302704 ; 105,719131 ; 693,2032448.
  ρ_j = 1,577468631 ; 0,5240620506 ; 0,2170087337 ; 0,07519423656 ; 0,05717774114.
  R_j = A ρ_j, avec A = (Ωs/Qb) / Σ_j ρ_j (Ωs τ_j)²/(1 + (Ωs τ_j)²). Exemple : m = 1, échelon 4/9, Qb = 200 donne
  A = 0,007969.
- **Résistance constante, Qb = 200 et 100** (borne pessimiste, hors OUI et NON). Résistance série R₀ = Ωs L/Qb,
  continu compris, sans section. Il est écrit d'avance que le bord y est attendu à 21 à 35 % de V₂ (Qb = 200) ou 4
  à 11 % (Qb = 100) à la cellule de lecture.

Pas des bobines, les trois niveaux étant le même pas (R₀ = 0 et pas de section : sans pertes ; R₀ = 0 et cinq
sections : racine ; R₀ > 0 sans section : constante). Coefficients : a_j = Δt/(2 τ_j) ; g_j = R_j/(1 + a_j) ;
β = Δt (R₀ + Σ_j g_j)/(2 L) ; cI = (1 − β)/(1 + β) ; cV = (Δt/L)/(1 + β) ; cJ_j = cV g_j ; e_j = (1 − a_j)/(1 + a_j) ;
f_j = a_j/(1 + a_j). Pas : I_n⁺ = cI I_n⁻ + cV (V_n − V_{n+1}) + Σ_j cJ_j i_{j,n}⁻ ; puis
i_{j,n}⁺ = e_j i_{j,n}⁻ + f_j (I_n⁺ + I_n⁻). Tout est nul au départ. Exemple chiffré d'un pas : `pertes.json`, clé
`exemple_de_controle` (calculé au pas 1/6), du dossier `theorie/T5_modele_de_pertes/` ; toute écriture du pas doit le redonner à 10⁻⁹
près.

### 3.5 Relation de dispersion du schéma

Onde en exp(i(ωt − kn)) autour d'un état uniforme de capacité C ; θ = ω Δt ; s_d = (2i/Δt) tan(θ/2) :

    4 sin²(k/2) = − cos²(θ/2) · C · s_d (s_d L + R₀ + Σ_j R_j s_d τ_j/(1 + s_d τ_j))

Sans pertes : sin(θ/2) = (Δt/√(LC)) sin(k/2), la dispersion de R140. Pour un nombre d'onde réel k, le mode oscillant
a une pulsation complexe ; on note Ω(k) sa partie réelle, γ(k) = 2 Im ω son taux de perte d'énergie, v(k) = dΩ/dk sa
vitesse de groupe. Pour une pulsation réelle ω, k(ω) est complexe ; on note k_p sa partie réelle. **Toutes les
fréquences attendues se calculent avec cette relation, pertes et pas de temps compris**, jamais avec la dispersion
du temps continu ni avec celle de la ligne sans pertes.

### 3.6 Constantes nominales des huit couples (loi, échelon)

Elles servent à régler le générateur et les pertes, et de point de départ aux itérations. Aucune n'est utilisée à
la place d'une mesure.

| loi m | échelon r | V₂ | Q₂ | I₂ | U_saut | c₂ | V_h | f.é.m. E₂ | Ωs | bande nominale |
|---|---|---|---|---|---|---|---|---|---|---|
| 0,5 | 4/9 | 4,062500 | 2,500000 | 3,186887 | 1,274755 | 1,50 | 1,640625 | 7,249387 | 2,477887 | 0,165852 |
| 0,75 | 4/9 | 1,948334 | 1,241483 | 1,555257 | 1,252741 | 1,50 | 0,823743 | 3,503591 | 2,557551 | 0,190897 |
| 1 | 4/9 | 1,250000 | 0,810930 | 1,006808 | 1,241547 | 1,50 | 0,541440 | 2,256808 | 2,594681 | 0,204086 |
| 1,5 | 4/9 | 0,717071 | 0,473714 | 0,582827 | 1,230334 | 1,50 | 0,318350 | 1,299898 | 2,629743 | 0,217596 |
| 0,5 | 0,64 | 1,441406 | 1,125000 | 1,273414 | 1,131923 | 1,25 | 0,641602 | 2,714820 | 1,729379 | 0,068758 |
| 0,75 | 0,64 | 0,813121 | 0,641589 | 0,722281 | 1,125769 | 1,25 | 0,371506 | 1,535401 | 1,765619 | 0,074222 |
| 1 | 0,64 | 0,562500 | 0,446287 | 0,501035 | 1,122675 | 1,25 | 0,260399 | 1,063535 | 1,783260 | 0,077021 |
| 1,5 | 0,64 | 0,346522 | 0,276452 | 0,309510 | 1,119580 | 1,25 | 0,162537 | 0,656032 | 1,800543 | 0,079857 |

L'échelon 4/9 est C(V₂)/C(0) = 4/9 exactement (le critère écrit 0,444). V₂ = r^(−1/m) − 1. V_h est le niveau où la
vitesse d'onde locale c(V) = (1+V)^(m/2) vaut U_saut. La bande nominale est celle du temps continu, sans pertes.

## 4. Deux grilles

**Grille A, celle du critère gelé, inchangée.** 120 cas ; pulsations de sonde 0,40 ; 0,66 ; 0,90. Elle est calculée
et rapportée en entier. Il est annoncé ici, avant tout calcul, qu'elle ne peut pas rendre OUI si la vitesse mesurée
confirme la vitesse de saut (section 1, point 2) :

| loi m | échelon r | bande w_lim nominale | w/w_lim à 0,40 | à 0,66 | à 0,90 | raie basse |
|---|---|---|---|---|---|---|
| 0,5 | 4/9 | 0,16701 | 0,68 | 1,18 | 1,73 | oui ; non ; non |
| 0,75 | 4/9 | 0,19221 | 0,54 | 0,95 | 1,40 | oui ; oui ; non |
| 1 | 4/9 | 0,20548 | 0,49 | 0,85 | 1,26 | oui ; oui ; non |
| 1,5 | 4/9 | 0,21907 | 0,44 | 0,76 | 1,13 | oui ; oui ; non |
| 0,5 | 0,64 | 0,06911 | 0,81 | 1,46 | 2,26 | oui ; non ; non |
| 0,75 | 0,64 | 0,07460 | 0,72 | 1,30 | 2,02 | oui ; non ; non |
| 1 | 0,64 | 0,07741 | 0,67 | 1,23 | 1,91 | oui ; non ; non |
| 1,5 | 0,64 | 0,08026 | 0,63 | 1,16 | 1,81 | oui ; non ; non |

Valeurs nominales : U_saut et c₂ du tableau 3.6, dispersion du schéma au pas 1/12 sans pertes. Elles ne servent
qu'à annoncer ; le calcul emploie U et c_b mesurés et la relation 3.5 avec les pertes. Pour un cas dont la raie
basse est absente, seuls les tirs s = ±1 sont faits ; la fenêtre et l'ajustement sont ceux de la section 7.2.

**Grille B, recalée, déclarée ici avant tout calcul.** Mêmes lois, mêmes échelons, mêmes cinq niveaux de pertes,
mêmes seuils, même lecture : 120 cas. Seules changent les trois fréquences de sonde, fixées par une règle écrite
d'avance et non par une valeur : pour chaque configuration (loi, échelon, niveau de pertes), on mesure sur
l'impulsion seule la vitesse U du bord et la vitesse d'onde c_b⁰ derrière lui (section 6), on en tire la limite
w_lim⁰ de la bande de la raie basse (section 7.1), et les trois pulsations de sonde sont celles dont la pulsation
vue du bord, w = U k_p − ω_p, vaut 0,3 ; 0,5 ; 0,7 fois w_lim⁰. Aucune lecture de sonde n'entre dans ce choix. Si la
configuration est sans bord, sans horizon ou non mesurée (section 6), les pulsations sont les valeurs nominales
ci-dessous (calculées sans pertes et employées telles quelles) et la configuration garde son état.

| loi m | échelon r | sondes nominales de la grille B | fenêtre T_f | battements haute, basse | haute, porteuse | porteuse, basse |
|---|---|---|---|---|---|---|
| 0,5 | 4/9 | 0,1812 ; 0,2988 ; 0,4118 | 68 ; 52 ; 36 | 2,15 ; 2,88 ; 3,00 | 0,94 ; 1,13 ; 1,02 | 1,21 ; 1,76 ; 1,97 |
| 0,75 | 4/9 | 0,2258 ; 0,3697 ; 0,5051 | 80 ; 61 ; 42 | 2,49 ; 3,33 ; 3,46 | 1,08 ; 1,28 ; 1,15 | 1,41 ; 2,04 ; 2,30 |
| 1 | 4/9 | 0,2518 ; 0,4104 ; 0,5573 | 87 ; 67 ; 46 | 2,67 ; 3,55 ; 3,70 | 1,15 ; 1,36 ; 1,22 | 1,52 ; 2,20 ; 2,48 |
| 1,5 | 4/9 | 0,2804 ; 0,4543 ; 0,6127 | 94 ; 72 ; 50 | 2,84 ; 3,79 ; 3,94 | 1,22 ; 1,43 ; 1,28 | 1,63 ; 2,35 ; 2,66 |
| 0,5 | 0,64 | 0,1558 ; 0,2559 ; 0,3511 | 34 ; 27 ; 19 | 0,90 ; 1,23 ; 1,29 | 0,40 ; 0,50 ; 0,47 | 0,50 ; 0,73 ; 0,82 |
| 0,75 | 0,64 | 0,1759 ; 0,2877 ; 0,3924 | 37 ; 29 ; 21 | 0,97 ; 1,34 ; 1,41 | 0,43 ; 0,54 ; 0,51 | 0,54 ; 0,79 ; 0,90 |
| 1 | 0,64 | 0,1868 ; 0,3047 ; 0,4143 | 38 ; 30 ; 21 | 1,01 ; 1,39 ; 1,47 | 0,45 ; 0,56 ; 0,53 | 0,56 ; 0,82 ; 0,94 |
| 1,5 | 0,64 | 0,1983 ; 0,3224 ; 0,4368 | 39 ; 31 ; 22 | 1,05 ; 1,44 ; 1,53 | 0,47 ; 0,58 ; 0,55 | 0,58 ; 0,86 ; 0,98 |

Mêmes valeurs nominales que pour la grille A (schéma au pas 1/12, sans pertes) ; fenêtres et battements de la
section 7.2. Deux annonces, faites avant tout calcul :

- L'échelon 0,64 ne laisse, à la cellule 267 d'une ligne de 400, que 0,9 à 1,5 battement entre les deux raies,
  sous le minimum de 2,0 : ses fréquences seront « fenêtre trop courte », et ses huit unités réalistes ne pourront
  être ni tenues ni manquées par a ou b.
- L'échelon 4/9 est lui-même sur le fil. Au nominal, la première fréquence de la loi m = 0,5 n'a que 1,21
  battement entre porteuse et raie basse pour un minimum de 1,2, et les pertes la font passer dessous pour
  Qb = 100. La fenêtre change de 13 à 29 % pour 1 % sur U. Si le bord arrive à la cellule 267 abaissé comme la
  section 11 l'attend, la plupart des unités réalistes de cet échelon perdent leur première fréquence : 0 à 2
  unités sur 16 auraient trois fréquences lisibles (calcul des relecteurs). L'issue B serait alors CONDITIONNEL,
  la condition manquante étant la lisibilité, donc une ligne plus longue.

La ligne n'est pas allongée et le point de lecture n'est pas déplacé dans les grilles : le critère gelé fixe 400
cellules au plus. Le complément H4 refait les deux échelons sur une ligne trois fois plus longue.

**Ce que chaque grille décide.** Les deux issues sont rendues avec les mêmes règles (section 9) et rapportées côte à
côte, sans retouche. L'issue A est le verdict du critère gelé, lu avec les conventions de la section 9 ; il est
annoncé qu'elle sera CONDITIONNEL si la vitesse mesurée confirme la vitesse de saut, puisqu'aucune unité n'y a
trois fréquences lisibles. L'issue B n'est pas ce verdict : c'est la même épreuve, aux mêmes seuils, à des
fréquences où la raie basse existe. Décision de cet additif, prise avant tout calcul, les deux issues étant au
rapport : **la réponse à la question posée se lit sur l'issue B**, parce qu'une épreuve qui ne peut pas dire oui ne
répond pas à la question. L'auteur peut révoquer cette décision jusqu'au scellement de l'additif, plus après.

Règlement de l'attendu, fixé d'avance. La loi « sort » si l'issue B est OUI sans mention : le pari d'une chance sur
cinq porte sur cet événement. L'attendu « non » est dit confirmé si l'issue partielle de l'échelon 4/9 de la
grille B est NON ; il est dit non tranché dans tout autre cas, CONDITIONNEL compris. Le même règlement est donné à
côté pour la grille A.

## 5. Tirs et ordre des opérations

Par configuration : un tir impulsion seule (s = 0). Par cas (configuration et fréquence) : douze tirs, s = ±1, ±2,
±10 à chacune des deux phases de sonde (sin, cos). Pour chaque phase : demi-différence h_d(s) = (V⁺ − V⁻)/2, part
due à la sonde ; demi-somme h_s(s) = (V⁺ + V⁻)/2, fond. Sans autre mention, h_d et h_s désignent ceux de s = ±1.
Chaque phase est lue à part (sections 7 et 8). Le rapport R du cas est la moyenne des deux R ; la part a, λ, λ₂
et K du cas sont la moins favorable des deux valeurs ; les deux valeurs sont rapportées. L'écart entre h_s et le
tir impulsion seule est rapporté.

Ordre imposé :

1. scellement du code de simulation et des mesures de la section 6 (archive et empreinte) ; contrôles 1, 2 et 5 ;
   témoin positif avec ses contrôles 3 et 4. Aucun n'emploie une sonde sur la ligne non linéaire à échelon ;
2. tirs impulsion seule des 40 configurations, au pas 1/12 et au pas 1/24 ; états, U, κ, c_b⁰, fréquences de la
   grille B ;
3. scellement : une archive du code entier (simulation, pertes, générateur, lecture, règle d'ensemble), de la
   table de l'étape 2 et des sorties de l'étape 1 refaites avec ce code ; son empreinte SHA-256 est inscrite avec
   l'heure dans `horodatage.txt` avant l'étape 4 ;
4. tirs avec sonde, chaque enregistrement de la cellule 267 étant gardé ; lecture, contrôles 3 et 4 des cas,
   issues A et B ;
5. compléments de la section 10.4.

Avant l'étape 3, aucun tir avec sonde n'est fait sur la ligne non linéaire à échelon. Les issues du code scellé
sont rapportées telles quelles, même si une faute y est trouvée ensuite ; toute correction est listée avec sa
raison, tous les cas sont relus, et l'issue corrigée est rapportée à côté. Si les deux diffèrent, l'issue scellée
est rendue et l'autre est une exploration, sauf si la correction répare un défaut que le contrôle 1 ou le témoin
positif montre sans recours aux tirs des grilles. La preuve après coup est la relecture des enregistrements gardés
par l'archive scellée.

## 6. Mesures sur l'impulsion seule

Elles fixent l'état de chaque cas avant toute lecture de la part due à la sonde.

- **Passage du bord.** À la cellule n, instant t_n du premier passage montant de V_n par le niveau V_h, par le
  polynôme de degré 3 passant par les quatre échantillons les plus proches du passage, deux avant et deux après ;
  pente dV_n/dt prise sur ce polynôme.
- **Vitesse U et niveau d'horizon.** V_h = U^(2/m) − 1 et U = inverse de la pente de la droite des moindres carrés
  de t_n contre n sur les cellules 64 à 267, par itération depuis U_saut, arrêtée quand deux valeurs successives
  de U diffèrent de moins de 10⁻⁹, 50 tours au plus. Si le niveau de l'itéré courant n'est pas franchi à toutes
  ces cellules, U est abaissé par pas de 10⁻³ jusqu'à ce qu'il le soit, puis l'itération reprend. Rapportés aussi : U sur les
  cellules 64 à 165, 166 à 267 et 267 à 389 (constance), et U sur les seules cellules 67, 167, 267 (ce qu'un banc
  à trois prises lirait).
- **Pente κ.** κ_n = c′(V_h) |dV_n/dt| / U au premier passage, avec c′(V) = (m/2)(1+V)^(m/2 − 1). κ de la
  configuration : moyenne des κ_n sur les cellules 64 à 267, là où naissent les raies lues. Rapportés aussi : κ à la
  cellule 267, le plus petit et le plus grand κ_n. T_H = κ/2π.
- **Passages par le niveau.** Nombre de passages de V_267 par V_h, dans les deux sens, du premier à la fin de la
  plus longue fenêtre de lecture de la configuration, et jusqu'à la fin du tir.
- **Milieu derrière le bord.** c_b⁰ = √(moyenne de (1+V_267)^m) sur les 60 unités de temps qui commencent 2 unités
  après le passage du bord à la cellule 267 : il sert à la règle de la grille B et à la longueur T_f de la fenêtre
  de chaque cas. c_b du cas est la même moyenne sur cette fenêtre ; les fréquences attendues l'emploient, et la
  fenêtre n'est pas recalculée.
  Rapportés aussi : le palier moyen, sa dérive entre les deux moitiés de la fenêtre, la demi-excursion des
  oscillations, la plus haute et la plus basse tension atteintes.
- **États**, dans cet ordre : « pas de bord » si aucun U supérieur à 1,001 n'a son niveau franchi à toutes les
  cellules 64 à 267 ; « bord non mesuré » si l'itération ne converge pas, si le tir est hors domaine ou instable,
  ou si c_b⁰ ≤ U < 1,02 c_b⁰ ; « pas d'horizon » si 1,02 c_b⁰ ≤ U, c'est-à-dire si aucune vitesse de la plage de
  la lecture tolérée n'a d'horizon ; par fréquence, « raie basse absente » si w ≥ w_lim ; « fenêtre trop courte »
  si la section 7.2 n'est pas tenue ; sinon « lisible ».

Un bord qui dérive est lu et jugé sans exemption pour le OUI : sa dérive n'excuse aucune condition non tenue.
Rapportés pour chaque unité : l'écart entre U des cellules 64 à 165 et U des cellules 166 à 267, et les pulsations
attendues recalculées avec ce dernier.

## 7. Lecture des raies

### 7.1 Fréquences attendues

Avec la relation 3.5 : sonde au repos (C = 1), de pulsation ω_p, nombre d'onde k_p, vitesse de groupe v_p, taux
γ_p ; pulsation vue du bord w = U k_p − ω_p, avec k_p = Re k(ω_p). Derrière le bord (C = 1/c_b²),
g(k) = U k − Ω(k) : k_c est le point où g prend sa plus petite valeur sur ]0 ; π[ et w_lim = −g(k_c) ; porteuse
k_s, racine de g = 0 au-delà de k_c ; raie haute k_hi > k_s, racine de g = +w ; raie basse k_lo, racine de g = −w
entre k_c et k_s. Avec le réseau en racine, g a aussi un petit maximum positif et une racine près de k = 0,001 :
ils ne sont pas retenus. U et c_b sont ceux mesurés sur l'impulsion seule ; les fréquences sont calculées : la
lecture stricte n'en ajuste aucune, la lecture tolérée n'ajuste que la vitesse c_b′ (section 7.4).

### 7.2 Fenêtre et validité

Origine τ = 0 : instant du passage du bord à la cellule 267 mesuré sur l'impulsion seule (section 6), reporté sur
les tirs avec sonde par le décalage t₀ − 30 ; pour un front imposé, t₀ + 267/U. Les instants sont t = p Δt, p
entier ; la fenêtre contient les échantillons tels que 2 − 10⁻⁹ ≤ τ < 2 + T_f, et τ′ = τ − 2 est pris à sa valeur
exacte. Fenêtre de τ = 2 à τ = 2 + T_f, avec
T_f = (267 − n_g)(1/v_lo − 1/U) − 3 et n_g = 6 v_p U/(U − v_p) + 5 (règle de R141 : en deçà de n_g le bord a
rattrapé une sonde affaiblie par sa coupure). Un cas est « lisible » si la fenêtre contient au moins 2,0 battements
entre raie haute et raie basse, 0,65 entre raie haute et porteuse, 1,2 entre porteuse et raie basse. Ce sont, à
l'arrondi inférieur, les plus petites valeurs que R141 a lues avec succès (2,03 ; 0,67 ; 1,25 pour ses trois
fréquences) : en dessous, rien ne dit que la lecture sépare les trois ondes. Nombre de battements entre deux
ondes : écart de leurs pulsations au point fixe, fois T_f, divisé par 2π. T_f, les battements et l'état de chaque
cas se calculent avec c_b⁰.

Pour un cas « raie basse absente », T_f = (267 − n_g)(1/v_s − 1/U) − 3, v_s étant la vitesse de groupe de la
porteuse ; l'ajustement a quatre colonnes (raie haute, porteuse) plus la translation ; la part rapportée est celle
de la raie haute seule ; ni part à blanc ni condition d. Si T_f ≤ 0, ou si la fenêtre a moins de 14 échantillons,
aucun ajustement n'est fait : l'état est « fenêtre trop courte ».

Rapportée pour chaque cas, sans effet sur son état : la part à blanc, moyenne de la part a (section 8) que le même
ajustement, sans colonne de translation ni pertes, rend pour une sinusoïde pure d'amplitude constante, sur 31
pulsations également espacées de Ω_lo − 4π/T_f à Ω_hi + 4π/T_f, bornes comprises, et 8 phases 2π j/8, la
sinusoïde étant cos(Ω τ′ + phase). Elle dit ce qu'un signal étranger
obtiendrait : 0,39 à 0,42 dans la géométrie de R141, 0,25 à 0,38 pour l'échelon 4/9 nominal, 0,50 à 0,70 pour
l'échelon 0,64 nominal.

### 7.3 Lecture stricte

Moindres carrés de h_d sur la fenêtre, colonnes exp(−β_j τ′/2) cos(Ω_j τ′) et exp(−β_j τ′/2) sin(Ω_j τ′) pour la
raie haute, la raie basse et la porteuse, τ′ = τ − 2, avec β_j = (γ_j/v_j − γ_p/v_p)/(1/v_j − 1/U) : une onde lue
plus tard a voyagé plus longtemps. Septième colonne, dite de translation : la dérivée temporelle, sur la fenêtre,
de la demi-somme h_s du même couple de tirs (différence centrée), parce que la dérivée temporelle de l'impulsion est
une solution du problème linéarisé : une sonde qui avance ou retarde le bord laisse ce terme dans la
demi-différence. Elle est omise si h_s est nul (front imposé). Moindres carrés par décomposition en valeurs
singulières, colonnes ramenées à la norme 1, valeurs singulières sous 10⁻⁸ fois la plus grande écartées ; le rang
est rapporté. Les amplitudes A_hi et A_lo sont celles du début de la fenêtre, comme en R141 : R porte encore le
facteur exp(−2 (β_lo − β_hi)), de 0,95 à 0,99, et le rapport ramené au passage du bord est rapporté à côté.
Porteuse et translation sont ajustées puis exclues de tout bilan.

Rapport des actions, celui de R140 et R141 (flux d'action à travers le bord) :
R = (A_lo/A_hi)² F(k_lo)/F(k_hi), avec F(k) = |U − v(k)| cos(θ(k)/2) / (2 c_b sin(k/2)) et θ = Ω(k) Δt.
Sont rapportés l'action de chaque raie, A² F(k), leur rapport R, et le rapport non corrigé des pertes.

### 7.4 Lecture tolérée

Même ajustement, avec une seule vitesse c_b′ commune aux fréquences lisibles et aux deux phases de la
configuration, cherchée entre 0,98 c_b⁰ et 1,02 c_b⁰ (81 valeurs également espacées, bornes comprises ; puis
section dorée entre les deux voisines de la meilleure, jusqu'à un intervalle de 10⁻⁶) pour rendre minimale la
somme, sur ces fréquences et ces phases, du carré moyen du résidu divisé par le carré moyen de h_d sur la fenêtre.
Fenêtres inchangées. Une valeur de c_b′ où une raie basse cesse d'exister est écartée. Si la meilleure des 81
valeurs est une borne, la lecture tolérée est dite « au bord » et ne tient aucune condition. Les fréquences, β_j, F
et, pour la condition d, les raies et la bande emploient c_b′ ; c_b′ est celui trouvé sur h_d(1).

Cette lecture couvre l'incertitude sur le milieu derrière un bord suivi d'oscillations : deux estimateurs
raisonnables de c_b diffèrent de 0,3 %, et la relecture a mesuré que la lecture stricte ne supporte pas 0,1 %
d'erreur sur U ou c_b (rapport déplacé de 5 à 25 % aux niveaux à pertes). La lecture tolérée ne couvre pas une
dérive de U : 1 % sur U déphase la raie basse d'environ 5 radians sur la fenêtre.

## 8. Les quatre conditions

- **a.** À chaque fréquence, part a = P_raies/(P_raies + P_résidu) : carré moyen, sur la fenêtre, de la somme des
  deux raies ajustées, et carré moyen du résidu de l'ajustement complet. La condition est tenue si les trois
  fréquences sont lisibles et si la plus petite des trois parts atteint 0,80. Elle manque nettement si une
  fréquence lisible au moins a une part sous 0,50. Rapportés à côté : la part obtenue sans la colonne de
  translation ; la part où la translation ajustée reste au dénominateur (lettre du critère, seule la porteuse
  exclue) ; le carré moyen de la raie basse ajustée seule, divisé par celui du résidu.
- **b.** Trois fréquences lisibles exigées. Droite des moindres carrés non pondérés de ln R contre w, ordonnée
  libre : c'est l'estimateur de température de R141. Écart e_i = R_i/R_ajusté,i − 1. Tenue si le plus grand |e_i|
  ne dépasse pas 0,15 ; manque nettement s'il dépasse 0,30. Le préfacteur ajusté et la droite passant par l'origine
  (préfacteur 1, plus stricte) sont rapportés à côté.
- **c.** T = −1/pente de cette droite. Tenue si T/(κ/2π) est entre 0,85 et 1,15. Une pente positive ou nulle ne
  tient pas c.
- **d.** Avec la sonde à 1 % de l'échelon (s = ±10), à chacune des trois fréquences : proportionnalité
  λ = rms(h_d(10)/10 − h_d(1))/rms(h_d(1)) ≤ 0,05 sur la fenêtre ; et fond K ≤ 300, K étant le rapport de deux
  tensions efficaces sur la fenêtre : celle de h_s(10), niveau et pente retirés par moindres carrés, dans la bande
  [Ω_lo − 4π/T_f ; Ω_hi + 4π/T_f], et celle de la somme des deux raies ajustées sur h_d(10). Fond dans la bande,
  pour les n échantillons y_j de la fenêtre : √(2 Σ_q |X_q|² / (n Σ_j p_j²)), avec X_q = Σ_j p_j y_j exp(−i ω_q t_j),
  p_j = sin²(π j/n), la somme portant sur les pulsations ω_q = 2π q/(n Δt) de la bande. 300 fois en tension font
  49,5 dB : c'est le « 50 dB » du critère. Rapportés à côté : K à 10⁻³ V₂, le même rapport sans restriction de
  bande, et le rapport de la plus haute tension du tir à l'amplitude de la raie basse.

Avec moins de trois fréquences lisibles, b, c et d ne sont ni tenues ni manquées : non évaluables ; a ne peut pas
être tenue et peut manquer nettement. Une telle unité ne peut être que « manque nettement » ou « indéterminée ».

## 9. Règle d'ensemble

Unité de jugement : la configuration réaliste (loi, échelon, Qb) en racine de la fréquence, soit 16 unités par
grille. Les 24 configurations sans pertes ou à résistance constante sont calculées et rapportées ; elles ne fondent
ni OUI ni NON.

- Une unité est **tenue** si a, b, c, d sont tenues dans la lecture tolérée, si le contrôle 3 est tenu à ses trois
  fréquences et si le contrôle 4 est tenu (section 10.1). La lecture stricte est rapportée à côté, avec c_b′/c_b⁰ ;
  elle n'entre pas dans « tenue », parce qu'elle ne supporte pas l'incertitude de mesure de U et c_b.
- Une unité **manque nettement** si son état est « pas de bord » ou « pas d'horizon », ou si a manque nettement
  dans la lecture stricte et dans la lecture tolérée, ou si b manque nettement dans la lecture stricte et dans la
  lecture tolérée ; et, dans ces deux derniers cas, si elle manque aussi nettement au pas moitié. Une condition
  qui ne manque que dans une lecture, ou a dans l'une et b dans l'autre, laisse l'unité indéterminée.
- Sinon l'unité est **indéterminée**, avec la condition qui manque ou l'état qui empêche de lire. L'état « bord
  non mesuré » rend l'unité indéterminée.

**OUI** si une unité au moins est tenue. **NON** si les seize manquent nettement. **CONDITIONNEL** sinon, avec le
décompte des seize unités, le nombre de fréquences lisibles de chacune et, pour chacune, ce qui manque. « Non
évaluable » se dit d'une condition qui n'a pas ses fréquences lisibles, et ne vaut jamais « manque nettement » ;
« pas de bord » et « pas d'horizon », établis sur l'impulsion seule, valent « manque nettement ».

Mentions d'un OUI, écrites d'avance ; elles ne changent pas l'issue, mais un OUI qui en porte une n'est pas « sans
mention » au sens du règlement de la section 4 :

- « niveau de la loi non tenu » si l'unité qui le fonde ne tient pas b et c avec la droite passant par l'origine
  (préfacteur 1) : plus grand |R_i/exp(−w_i/T₀) − 1| ≤ 0,15 et T₀/(κ/2π) entre 0,85 et 1,15. La droite d'ordonnée
  libre, lettre du critère, ne juge que la forme et la pente : un rapport trois fois trop grand à toutes les
  fréquences la tiendrait ;
- « raie basse non distincte du résidu » si, à une fréquence, le carré moyen de la raie basse seule est sous celui
  du résidu ;
- « a tenue grâce à la colonne de translation » si la part où la translation reste au dénominateur est sous 0,50 ;
- « non éprouvé par le témoin négatif » si ce témoin n'a pas trois fréquences lisibles (ci-dessous).

Mention d'un NON : pour chaque unité qui manque par a ou b, l'écart de U entre les deux moitiés de la ligne est
rapporté ; s'il dépasse 0,1 %, l'unité porte la mention « bord qui dérive : une lecture à fréquences fixes peut
manquer des raies présentes », et le complément H3 de cette unité est donné à côté.

La même règle est appliquée à part aux huit unités de chaque échelon, et ces deux issues partielles sont rapportées
avec l'issue d'ensemble. Il est annoncé d'avance que l'échelon 0,64, non lisible sur 400 cellules (section 4), a
toutes les chances de rester indéterminé : l'issue d'ensemble ne pourra alors être que OUI ou CONDITIONNEL, la
condition manquante étant une ligne plus longue, et c'est l'issue partielle de l'échelon 4/9 qui porte
l'information. Il est annoncé de même que l'échelon 4/9 peut n'avoir presque aucune unité à trois fréquences
lisibles (section 4) : le rapport donne ce nombre à côté de chaque issue.

Garde-fous, écrits d'avance :

- pas d'issue, et le rapport dit pourquoi, si l'un de ceux-ci n'est pas tenu : contrôles 1, 2 et 5 ; témoin
  positif (a, b, c dans les deux lectures, aux trois niveaux) ; contrôles 3 et 4 sur le témoin positif. Tous sont
  faits à l'étape 1, puis refaits avec le code scellé avant l'étape 4. Un contrôle 3 ou 4 manqué par un cas des
  grilles n'ôte pas l'issue : il n'a que l'effet écrit en 10.1. Un « pas d'issue » clôt le protocole : une reprise
  après correction est un nouveau protocole, daté, et le rapport garde les deux ;
- si le témoin négatif (section 10.3), à l'un au moins des deux échelons, a ses trois fréquences lisibles et tient
  a, b et c dans la lecture tolérée, tout OUI, d'ensemble ou partiel, est rendu CONDITIONNEL avec la mention
  « lecture non discriminante dans une zone d'oscillations ». S'il n'a pas trois fréquences lisibles, ce qui est
  attendu, le garde-fou est dit « sans objet » et tout OUI porte la mention « non éprouvé par le témoin négatif ».

## 10. Contrôles, témoins, compléments

### 10.1 Les cinq contrôles, objets précisés

1. **Raccord à R141.** Pas 1/6 (seul emploi de ce pas), une seule phase de sonde, celle de R141
   (p en sin(ω_p t), t₀ = N/v_p + 60 avec v_p sans pertes), front imposé de la section 3.1 (W = 0,5, U = 1,2, c_b = 1,5), géométrie
   et lecture de R141 (195 cellules, lecture à la cellule 150, pas 1/6, six colonnes, U et c_b nominaux), sans
   pertes, sondes de pulsation vue du front x κ/2π avec κ = 0,475200 : les rapports à x = 1,5 ; 2 ; 2,5 sont à 5 %
   de ceux que R141 lit, 0,2116 ; 0,1318 ; 0,0694.
2. **Conservation.** Impulsion seule, m = 1 et m = 0,5, échelon 4/9. Courants comptés, pour chaque pas de t à
   t + Δt : i_g = v_s(t + Δt/2) − s₀ (Q₀ + Q₀⁺)/2 et i_c = s₃₉₉ (Q₃₉₉ + Q₃₉₉⁺)/2, s₀ et s₃₉₉ étant les rapports de
   la section 3.1 employés dans ce pas : ce sont les courants que le pas réalise. Charge, au pas de la grille, lue
   à t₀ + 300 et à la fin du tir : |Σ_n Q_n − Δt Σ (i_g − i_c)| ≤ 10⁻⁶ Δt Σ i_g. Énergie fournie à la ligne :
   Δt Σ i_g (V₀ + V₀⁺)/2 ; énergie rendue au bout : Δt Σ i_c (V₃₉₉ + V₃₉₉⁺)/2 ; défaut = énergie de la ligne +
   énergie rendue + énergie dissipée − énergie fournie. Le défaut relatif, rapporté à l'énergie fournie et lu à
   t₀ + 300, est mesuré aux pas 1/6, 1/12, 1/24, 1/48, 1/96 ; son ordre de décroissance est rapporté, et sa valeur
   extrapolée à pas nul doit être sous 10⁻⁶ : extrapolation de Richardson à l'ordre mesuré sur les trois pas les
   plus fins (ordre 2 attendu pour la ligne linéaire, ordre 1 pour la loi des diodes à cause du pas de bout). Un
   schéma de cet ordre ne tient pas 10⁻⁶ au pas de la grille ; le défaut à ce pas est rapporté. Énergie d'un
   condensateur : ∫ V dQ depuis le repos ; énergie des bobines au pas entier : ½ L I⁻ I⁺. Même épreuve pour m = 1,
   échelon 4/9, racine, Qb = 100 : s'ajoutent l'énergie des sections au pas entier, Σ_j ½ L_j i_j⁻ i_j⁺, et
   l'énergie dissipée jusqu'au pas entier de lecture t_L : Δt [Σ D(t) sur les pas entiers t < t_L, plus ½ D(t_L)],
   avec D(t) = R₀ Ī² + Σ_j R_j (Ī − ī_j)², Ī = (I⁻ + I⁺)/2, ī_j = (i_j⁻ + i_j⁺)/2, les signes ⁻ et ⁺ désignant les
   valeurs aux demi-pas t − Δt/2 et t + Δt/2. Les énergies lues à t_L emploient les mêmes valeurs.
3. **Linéarité.** λ₂ = rms(h_d(2)/2 − h_d(1))/rms(h_d(1)) ≤ 0,01 sur la fenêtre, pour chaque cas qui a une fenêtre
   (états « lisible », et « fenêtre trop courte » avec T_f > 0). Pour un cas sans fenêtre le contrôle est sans
   objet. Il doit tenir sur le témoin positif. Un cas réaliste qui ne le tient pas est dit « non linéaire à 10⁻³ »
   et ne peut pas fonder un OUI.
4. **Pas de temps.** Le rapport R (moyenne des deux phases, lecture stricte) bouge de moins de 2 % quand le pas est
   divisé par deux, de 1/12 à 1/24, à sonde identique : mêmes pulsations ω_p et mêmes t₀ aux deux pas, ceux du pas
   1/12. Au pas fin, U, c_b⁰ et κ sont remesurés sur l'impulsion seule, et w, les raies, β_j, F et la fenêtre sont
   recalculés par la relation 3.5 à ce pas. Il doit tenir sur le témoin positif, aux trois niveaux, à l'étape 1.
   Sur les grilles, l'état, les conditions et la catégorie d'une unité sont ceux du pas 1/12. Toute unité tenue ou
   qui manque nettement est rejouée au pas 1/24. Une unité tenue le reste si elle l'est aussi au pas 1/24 et si R
   y bouge de moins de 2 % à chaque fréquence. Une unité qui manque nettement le reste si elle manque aussi
   nettement au pas 1/24 ; le mouvement de R n'y entre pas. Sinon l'unité est indéterminée, « pas de temps non
   convergé ». U, κ et la part a aux deux pas sont rapportés. Mesuré par la relecture sur le témoin positif, phase
   éliminée : 0,5 à 0,7 % au plus entre 1/12 et 1/24, contre 2,1 à 2,2 % entre 1/6 et 1/12.
5. **Soliton, loi m = 1, sans pertes.** Soliton exact du réseau de Toda, de paramètre q = 1,163843 :
   V_n(t) = sinh²q / cosh²(X_n), X_n = q (n − n₀) − t sinh q ; Q_n = ln(1 + V_n) ;
   I_n(t) = sinh q · (tanh X_{n+1} − tanh X_n) ; vitesse sinh q / q = 1,241547 ; crête sinh²q = 2,087928.
   5a : ligne de 400 cellules, soliton posé par ces formules en n₀ = 60 (charges à t = 0, courants à t = −Δt/2),
   pas 1/96. Crête à la cellule n : plus grande valeur de V_n dans le temps, par la parabole des trois échantillons
   voisins du maximum ; vitesse : droite des moindres carrés des instants de crête sur les cellules 100 à 300.
   Exigé : vitesse à 10⁻⁴ de la valeur exacte en valeur relative, crêtes égales à 10⁻⁴ près en valeur relative sur
   ces cellules. Valeurs au pas 1/12 rapportées. 5b : pas 1/24, ligne de 400 cellules ; la sonde de la section 3.3
   (pulsation 0,40, amplitude 10⁻³ fois la crête, s = ±1) remplit la ligne et est coupée comme d'habitude ; à
   pas entier t₀, sans échelon (e = 0), le soliton centré en n₀ = 30 est ajouté : Q_n ← Q_n + ln(1 + V_n) avec les
   formules prises à t = 0, et I_n ← I_n + I_n pris à t = −Δt/2 ; t₀ est celui de la règle de 3.3 pour la
   pulsation 0,40, sans pertes. À la cellule 267, t_c étant
   l'instant de la crête (lu sur la demi-somme) : ajustement de la demi-différence par une sinusoïde à la pulsation
   de la sonde (deux colonnes, sans constante) sur [t_c − 60 ; t_c − 10] puis sur [t_c + 10 ; t_c + 40] (version
   2 : la fenêtre s'arrêtait à t_c + 60 ; voir la section 14). Les deux phases de sonde sont tirées et exigées ;
   l'amplitude efficace de la sonde est l'amplitude de la première fenêtre divisée par √2 ; fin du tir à t₀ + 270. Exigé : amplitudes égales à 1 % près, et résidu efficace
   de la seconde fenêtre sous 1 % de l'amplitude efficace de la sonde. Valeurs au pas 1/12 rapportées. Ce contrôle
   éprouve le code. La phrase du critère « Ce contrôle confirme ou dément la raison 2 ci-dessus. » est gardée dans
   son objet : le contrôle 5b confirme la raison 2 pour le soliton isolé s'il est tenu, et la dément sinon. Pour
   l'échelon, où ce contrôle ne dit rien (section 1, point 5), la raison 2 est dite confirmée si, à échelon et Qb
   égaux, l'unité m = 1 de la grille B n'est pas tenue alors qu'une voisine (m = 0,75 ou 1,5) l'est ; démentie si
   l'unité m = 1 est tenue ; non tranchée dans les autres cas.

### 10.2 Témoin positif

La chaîne entière doit reconnaître un front qui suit la loi. Front imposé de R141 (U = 1,2, c_b = 1,5, raideur
d'une demi-cellule), ligne de 400 cellules, lecture à la cellule 267, pas 1/12, deux phases de sonde, trois
niveaux : sans pertes ; racine Qb = 200 ; racine Qb = 100, avec Ωs = 2,714646. Fréquences par la règle de la
grille B (0,3 ; 0,5 ; 0,7 de w_lim), w_lim et pulsations étant calculés à chaque niveau par la relation 3.5 au pas
1/12, pertes comprises ; sans pertes : w_lim = 0,25730 et sondes 0,3729 ; 0,5901 ; 0,7759. U et c_b nominaux ; κ
tiré du profil imposé (0,475200). Exigé : a, b et c tenues dans les deux lectures, aux trois niveaux, et contrôles
3 et 4. La condition d n'a pas d'objet (pas de fond). Le témoin est aussi relu avec U, puis c_b, décalés de ±0,1 %
et ±0,3 % ; ces lectures sont rapportées, sans être exigées.

Essais préalables, faits avant le scellement sur la ligne linéaire à front imposé, au pas 1/6. Avec le code de
référence R141 et ses pertes : part a de 0,996 à 1,000 ; écart b de 0,8 à 1,2 % ; T/(κ/2π) = 0,948 ; 0,955 ; 0,950.
Avec les pertes de la section 3.4 (codes des relecteurs, une phase) : part a d'au moins 0,991 ; écart b d'au plus
1,6 % ; T/(κ/2π) = 0,946 ; 0,896 ; 0,917 en lecture stricte et 0,944 ; 0,896 ; 0,932 en lecture tolérée. En
moyenne de deux phases : 0,942 ; 0,924 ; 0,900 au pas 1/6 et 0,926 ; 0,908 ; 0,886 au pas 1/24. Le témoin tient
donc, à 4 à 8 points du plancher de 0,85 ; sur les trois fréquences de R141 la chaîne lisait 0,897.

Annoncé d'avance : cette marge ne vaut qu'à U = 1,2. Le même front imposé (W = 0,5 ; c_b = 1,5), pris aux vitesses
nominales de la grille, donne T/(κ/2π) = 0,78 ; 0,82 ; 0,85 ; 0,87 pour m = 0,5 ; 0,75 ; 1 ; 1,5 (calcul d'un
relecteur, pas 1/6, une phase) : un front aussi raide ne tient pas c pour trois lois sur quatre, par l'effet connu
du réseau sur un front d'une demi-cellule. Ces quatre fronts sont calculés et rapportés avec le témoin, sans être
exigés ; le complément H3 dit ce qu'il en est pour la raideur que la ligne forme d'elle-même.

### 10.3 Témoin négatif

Loi m = 1 sans pertes, les deux échelons, fréquences de la grille B. Le réseau de Toda est intégrable : une petite
onde y traverse un soliton sans conversion (démontré), et sur le palier la sonde ressort en une raie unique (calculé
par la théorie de modulation). Le témoin est lu échelon par échelon. S'il a trois fréquences lisibles et tient a, b
et c dans la lecture tolérée, c'est que la lecture prend pour deux raies converties les composantes liées d'une
seule onde dans la zone d'oscillations, et le garde-fou de la section 9 s'applique. Il est annoncé que ses
fréquences seront plutôt « fenêtre trop courte » (c_b⁰/U attendu près de 1,08 et 1,05 ; exigé : 1,17 à 1,18) :
dans ce cas le témoin est dit sans pouvoir, et le rapport écrit que le garde-fou n'a pas été éprouvé.

### 10.4 Compléments déclarés d'avance, hors issue

Ils éclairent un NON ou un CONDITIONNEL ; ils ne changent aucune issue.

- **H1, frottement interne.** Résistance R_p = Qb Ωs L en parallèle avec chaque bobine, Qb = 200 et 100, sans autre
  perte ; huit couples, règle de fréquences de la grille B. Ces pertes conservent charge et flux : un bord
  stationnaire existe (calculé sur le réseau). Pas : I_n⁺ = I_n⁻ + (Δt/L)(V_n − V_{n+1}), puis
  Q_n ← Q_n + Δt (I_{n−1}⁺ − I_n⁺) + (Δt/R_p)(V_{n−1} − 2 V_n + V_{n+1}), tensions prises au début du pas ; aux
  bouts, la différence est limitée au seul voisin. Dispersion : z − 2 + 1/z + a + b (1 − 1/z) = 0, avec
  z = exp(iθ), a = Δt² · 4 sin²(k/2)/(LC), b = (Δt/(R_p C)) · 4 sin²(k/2). Pour H1, H2 et le frottement interne de
  H4, cette relation remplace la relation 3.5 dans toutes les fréquences attendues.
- **H2, bord sans oscillation.** Comme H1 avec Qb = 25 (échelon 4/9) et Qb = 40 (échelon 0,64), valeurs fixées ici
  et non retouchées, où un seul passage par le niveau d'horizon est attendu. C'est le plus proche d'un horizon
  unique que la ligne forme d'elle-même. Annoncé d'avance : les deux raies y sont amorties d'un facteur e en
  amplitude en 5 à 9 unités de temps, soit un tiers de battement : H2 renseigne sur le bord, guère sur les raies.
- **H3, front imposé apparié.** Pour chaque unité réaliste de la grille B qui a un bord et un horizon : front
  imposé de la section 3.1, de mêmes U et c_b⁰ que le bord mesuré, sa raideur W étant celle qui donne le κ mesuré ;
  mêmes pertes, même règle de fréquences, même lecture. Il dit ce que la même chaîne lirait sur un front net de
  mêmes paramètres. Pour chaque unité, T/(κ/2π) du front apparié est rapporté à côté du sien ; une condition
  manquée à la fois par l'unité et par son front apparié est rapportée comme telle.
- **H4, ligne longue.** Les deux échelons, 1 200 cellules, lecture à la cellule 801 ; quatre lois ; pertes en
  racine de la fréquence, Qb = 200 et 100, et frottement interne de H1, Qb = 200 et 100. Tout est mis à l'échelle :
  cellules 192 à 801 pour U et κ, 801 à la place de 267 dans les formules de fenêtre, fin du tir à t₀ + 1 200.
  Fenêtres nominales de 74 à 147 unités de temps et 3,4 à 5,8 battements entre les deux raies pour l'échelon
  0,64 ; 124 à 319 unités et 7,3 à 13,4 battements pour l'échelon 4/9. Il dit si la lisibilité manquante peut être
  levée par une ligne plus longue. La règle de la section 9 y est appliquée telle quelle et son résultat est
  rapporté sous le nom « issue H4 », hors verdict.

## 11. Attendus ajoutés avant le calcul

Sans remplacer l'attendu du critère (non ; une chance sur cinq ; deux raisons).

- **Troisième raison.** Derrière un bord auto-formé, le train d'oscillations est à la porteuse, entre les deux
  raies, et deux de ses quanta sont presque accordés à la paire de raies (désaccord en nombre d'onde de −0,016 à
  −0,144). S'il les couple, le rapport lu se rapproche de 1 et la température lue dépend de l'amplitude du train et
  de la distance de lecture, non de κ (effet décrit pour un horizon blanc dans arXiv:1801.03840). De plus la sonde
  déplace le bord, ce qui met dans la demi-différence un terme linéaire que les contrôles 1 et 3 ne voient pas.
- **Nombres attendus**, tous estimés, à comparer aux tirs : vitesse du bord égale à U_saut à mieux que 1 % quand le
  bord est stationnaire ; sans pertes, tête à 1,315 (échelon 4/9) et 1,162 (échelon 0,64), premier pic de 2,1 à
  2,5 V₂ ; en frottement interne, premier pic de 1,54 à 1,67 V₂, 6 à 8 retours sous le niveau d'horizon pour
  Qb = 200 et 3 à 4 pour Qb = 100 (échelon 4/9), T_H de 0,064 à 0,069 (échelon 4/9) et 0,025 à 0,026 (échelon
  0,64) ; en racine de la fréquence, bord abaissé de 20 à 22 % (Qb = 200) et de 35 à 38 % (Qb = 100) à la cellule
  267, vitesse dérivant de 0,4 à 1,1 % ; fond de 200 à 600 fois les raies avec la sonde à 10⁻³ V₂.
- **Sonde à 1 % de l'échelon.** La ligne au repos est elle-même non linéaire : la distance de raidissement d'une
  sonde d'amplitude A et de nombre d'onde k vaut 2/(m k A), soit 300 à 650 cellules pour l'échelon 4/9 aux deux fréquences basses de la grille B, pour la sonde
  dix fois plus forte de la condition d. Son deuxième harmonique atteindrait de l'ordre de 10 à 25 % d'elle au
  point de lecture (estimé), et sa réponse ne serait plus proportionnelle à quelques pour cent près : la
  condition d pourrait manquer pour cette seule raison.
- **Ce que vaudrait un OUI** : pour des pièces exactes, deux impulsions identiques hors la sonde, une prise sans
  charge, et la fenêtre de polarisation des diodes que donnent les tensions extrêmes rapportées.

## 12. Publications, complément du 22 décembre 2026

Antériorité « voisine » : non trouvé, après quatre recherches indépendantes, de calcul ni de mesure de la conversion d'une
petite onde en deux raies par le front qu'une impulsion forme elle-même dans une ligne à diodes, lu comme un
horizon. Une recherche ne prouve pas une absence. Voisins : solitons de ligne proposés comme horizons, conversion de
sonde non calculée (Universe 7, 334, 2021, lu en résumé seulement ; arXiv:2212.12234 ; arXiv:2605.11565) ; petite
onde sur le choc d'une ligne non linéaire, calcul sans dispersion ni horizon
(arXiv:2408.01463) ; profil et vitesse du choc (arXiv:2401.05261, arXiv:2507.20473, arXiv:solv-int/9502001) ; onde
sur choc dispersif en fluide (arXiv:1812.06593) ; ondulation derrière un horizon blanc (arXiv:1801.03840) ; mesure,
dans une ligne supraconductrice, du décalage en fréquence d'un paquet d'ondes qui croise de face le front d'une
impulsion forte, donc un front auto-formé mais sans horizon et avec une seule onde transmise (arXiv:2603.12436) ;
effet de la dissipation sur des analogues en ligne supraconductrice (arXiv:2606.28505) ; bancs à
diodes varicap de 64 et 160 cellules (arXiv:2611.31074, arXiv:2407.02874) ; conversion mesurée en fibre optique
(arXiv:0711.4796, arXiv:1808.09244) et en canal à eau (arXiv:1008.1911).

À nuancer dans le critère gelé : une mesure existe d'un front de vitesse intermédiaire sur une ligne électrique à
température ambiante, front imposé cellule par cellule sur une ligne microruban à condensateurs commutés, une onde
de 18,5 MHz y donnant trois ondes (arXiv:2607.26778, 2026). La loi thermique n'y est pas testée et l'horizon n'y est
qu'évoqué. Elle touche l'antériorité du front imposé (R140, R141) plus que celle du front auto-formé.

Restent non lus à la source : Universe 7, 334 (2021) en entier, un article de 1959 connu par son titre, un extrait
de 2012. Si l'un contient le calcul visé, il sera cité et ce calcul deviendra une reproduction.

## 14. Version 2 du 24 décembre 2026 : ce qui change, et pourquoi

Le protocole de la version 1 de cet additif (copie gardée : `ADDENDUM_v1_scelle.md`, empreinte 9f9ca007…0138) a été
clos par « pas d'issue » à l'étape 1, comme sa section 9 le prévoit : le contrôle 5b n'était tenu par aucun des
trois codes écrits indépendamment, avec les mêmes nombres (écart d'amplitude de −2,9 à −5,1 %, résidu de 20 à
27 %). La cause est dans le contrôle, non dans les codes : sa seconde fenêtre allait jusqu'à t_c + 60, alors que la
part de la sonde entrée derrière le point d'ajout du soliton, que le soliton n'a pas traversée et qui n'est donc
pas déphasée, arrive à la cellule 267 à t_c + 51. La fenêtre contenait deux ondes de phases différentes. À cette
date, aucun tir avec sonde n'avait été fait sur la ligne non linéaire à échelon : aucun résultat de la question
posée n'était connu. Tirs faits sous la version 1 : contrôles 1, 2 et 5, témoin positif, et impulsions seules
sans sonde de la loi m = 1, échelon 4/9. Ceci est un nouveau protocole, daté ; le rapport garde les deux.

Seul changement d'un contrôle : la seconde fenêtre du contrôle 5b devient [t_c + 10 ; t_c + 40]. Tolérances
inchangées (1 % et 1 %). Il est su avant ce scellement que, sur cette fenêtre, les trois codes lisent un écart
d'amplitude de +0,80 à +0,88 % et un résidu de 0,02 à 0,21 % : le contrôle est tenu de peu, et le déphasage mesuré
(0,766 rad) est celui que la théorie du réseau de Toda donne (0,762).

Précisions, choix littéraux faits par les trois équipes et fixés ici pour que les codes s'accordent ; aucune ne
touche un seuil :

- 3.5 et 7.3 : v_p et γ_p sont ceux du mode de nombre d'onde réel k_p = Re k(ω_p).
- 3.2 : pour la stabilité, c_max = (1 + V_max)^(m/2), V_max étant la plus haute tension du tir ; c_b pour un front
  imposé.
- 6 : passage montant = premier couple d'échantillons avec V < V_h puis V ≥ V_h ; c_b⁰ sur les échantillons de
  t₂₆₇ + 2 inclus à t₂₆₇ + 62 exclu ; les abaissements de U par 10⁻³ ne comptent pas dans les 50 tours ; « pas de
  bord » dès que U atteint 1,001.
- 7.3 : la colonne de translation est omise si la valeur efficace de la dérivée de h_s est sous 10⁻⁹ fois celle de
  h_d sur la fenêtre ; la différence centrée est calculée sur tout l'enregistrement puis restreinte à la fenêtre ;
  le « rapport non corrigé des pertes » est le même ajustement avec tous les β_j nuls.
- 7.4 : une lecture tolérée « au bord » ne tient aucune condition et n'en manque aucune nettement.
- 8 a : la part où la translation reste au dénominateur est P_raies/(P_raies + carré moyen de la somme du résidu et
  de la translation ajustée).
- 8 d : les pulsations ω_q sont celles de la moitié positive du spectre.
- 10.1, contrôle 1 : fenêtre à la lettre de R141 (premier échantillon tel que t ≥ t_f + 2, temps comptés depuis
  lui, partie entière de T_f/Δt échantillons).
- 10.1, contrôle 2 : l'énergie d'un demi-condensateur de bout est la moitié de celle d'un condensateur entier de
  charge 2Q ; L_j = R_j τ_j ; valeur extrapolée = d₃ − (d₂ − d₃)/(2^p − 1), d₁, d₂, d₃ étant les défauts aux pas
  1/24, 1/48, 1/96 et p l'ordre mesuré sur ces trois pas ; elle est jugée en valeur absolue.
- 10.1, contrôle 5a : « crêtes égales » se lit (max − min)/moyenne sur les cellules 100 à 300 ; fin du tir à
  t = 215 ; l'écart à la crête exacte est rapporté.
- 10.2 : pour les relectures décalées, l'origine et la longueur des fenêtres restent celles des valeurs
  nominales ; fréquences, β_j et F sont recalculés avec la valeur décalée, et la lecture tolérée cherche autour du
  c_b décalé. Les quatre fronts aux vitesses de la grille sont faits sans pertes, au pas 1/12, aux deux phases.

## 13. Ce qui n'est pas fait

Dans les deux grilles, ligne non allongée et point de lecture non déplacé, même pour l'échelon 0,64 (seul le
complément H4, hors issue, allonge la ligne). Pas de tirage de pièces à tolérance ;
pas de résistance en continu des bobines ; pas de pertes propres aux diodes hors du complément H1 ; pas de gigue
entre les deux impulsions d'une paire ; pas de charge de la prise. Aucun composant réel n'est choisi. Le calcul ne
dit rien du vide ni de la CD : c'est un analogue sur une ligne électrique. La loi est connue ; un oui ne serait pas
une découverte, il dirait seulement qu'un banc plus simple pourrait lire cette loi.
