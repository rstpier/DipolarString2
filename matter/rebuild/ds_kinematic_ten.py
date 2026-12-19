#!/usr/bin/env python3
"""R144 -- Position, vitesse, acceleration et la cadence : dix dimensions ?

Enonce examine (13 decembre 2026) : les dix dimensions seraient la position, la vitesse et l'acceleration selon x, y
et z, soit neuf, et la cadence (le temps) pour dixieme. C'est le pendant mecanique de l'enonce du 21 novembre (R121),
trois dimensions « massiques », trois de stockage capacitif, trois de stockage inductif et le temps : la charge d'un
condensateur joue la position, le courant la vitesse, la tension aux bornes d'une bobine l'acceleration.

Pris au mot : les neuf dimensions d'espace de la corde seraient la position, la vitesse et l'acceleration d'un point
sur trois axes. Ce script calcule ce que l'enonce impose et ce qu'il casse.

  A. Le compte. Il est exact, et il existe deux fois en physique.
  B. Vitesse et acceleration sont-elles des directions libres ? Ce que la chaleur des solides et des gaz en dit.
  C. Une acceleration libre : ce que devient un systeme dont l'acceleration ne se deduit pas de l'etat.
  D. Ce que la corde exige de ses dix dimensions.
  E. Ou le compte est vrai.
  Verdict : IDENTITE pour le compte, 1 + 3 + 3 + 3 = 10 grandeurs du mouvement d'un point, exact en relativite.
  EXCLU comme lecture des dix dimensions de la corde : la vitesse compte avec la position pour un seul degre de
  liberte, l'acceleration ne compte pas du tout, et la corde demande dix directions independantes et interchangeables.

Valeurs de table citees de memoire, a verifier a la source : chaleurs molaires de six metaux et de l'argon a 25 C.
"""
from math import cos, sin, sqrt, pi, exp, log10

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

R_GAS = 8.314462618            # J / (mol K)
KB = 1.380649e-23              # J / K

def minkowski(a, b):
    return -a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

def worldline(t):
    """Mouvement d'essai : helice parcourue a vitesse variable (c = 1). Renvoie la vitesse et sa derivee, a trois composantes."""
    w, r, vz, eps = 0.7, 0.5, 0.3, 0.2
    ph = w * t + eps * sin(0.9 * t); dph = w + 0.9 * eps * cos(0.9 * t); ddph = -0.81 * eps * sin(0.9 * t)
    v = (-r * sin(ph) * dph, r * cos(ph) * dph, vz)
    dv = (-r * cos(ph) * dph * dph - r * sin(ph) * ddph, -r * sin(ph) * dph * dph + r * cos(ph) * ddph, 0.0)
    return v, dv

def four_vectors(t):
    v, dv = worldline(t)
    v2 = sum(c * c for c in v); g = 1 / sqrt(1 - v2)
    dg = g ** 3 * sum(a * b for a, b in zip(v, dv))                 # d gamma / dt
    u = (g, g * v[0], g * v[1], g * v[2])                            # quadrivitesse
    a = tuple(g * c for c in (dg, dg * v[0] + g * dv[0], dg * v[1] + g * dv[1], dg * v[2] + g * dv[2]))   # d u / d tau
    return u, a

def ostrogradsky_energy(x, x1, x2, x3, w1, w2):
    """Energie conservee de L = x''^2/2 - (w1^2 + w2^2) x'^2/2 + w1^2 w2^2 x^2/2, dont l'equation est du quatrieme ordre."""
    return 0.5 * x2 * x2 - 0.5 * (w1 * w1 + w2 * w2) * x1 * x1 - x1 * x3 - 0.5 * w1 * w1 * w2 * w2 * x * x

def main():
    print("R144 -- position, vitesse, acceleration et la cadence : dix dimensions ?\n")

    # A
    print("A. Le compte")
    n_jet = 1 + 3 * 3
    worst_u = worst_a = 0.0
    for i in range(41):
        u, a = four_vectors(0.37 * i)
        worst_u = max(worst_u, abs(minkowski(u, u) + 1)); worst_a = max(worst_a, abs(minkowski(a, u)))
    n_rel = 4 + (4 - 1) + (4 - 1)
    n_galilee = 1 + 3 + 3 + 3; n_poincare = 4 + 4 * 3 // 2
    print(f"    Un point qui bouge : son instant, sa position, sa vitesse, son acceleration, soit 1 + 3 + 3 + 3 = {n_jet} grandeurs.")
    print(f"    En relativite : l'evenement a 4 composantes ; la quadrivitesse en a 4 liees par u.u = -1 (ecart {worst_u:.1e} sur un mouvement d'essai) ;")
    print(f"    la quadriacceleration en a 4 liees par a.u = 0 (ecart {worst_a:.1e}). Composantes independantes : 4 + 3 + 3 = {n_rel}. Le compte est exact.")
    print(f"    Le meme 1 + 3 + 3 + 3 = {n_galilee} est le nombre de symetries de l'espace et du temps : decaler l'instant, decaler la position,")
    print(f"    changer la vitesse, et tourner. Groupe de Galilee {n_galilee}, groupe de Poincare {n_poincare} ; dix grandeurs conservees : l'energie, l'impulsion,")
    print("    le mouvement du centre de masse, le moment cinetique. La, le quatrieme trio est l'orientation, pas l'acceleration.\n")
    check("A. compte : 10 grandeurs cinematiques ; en relativite 4 + 3 + 3 = 10 composantes independantes, contraintes verifiees a 1e-12 ; 10 symetries de Galilee et de Poincare",
          n_jet == 10 and n_rel == 10 and worst_u < 1e-12 and worst_a < 1e-12 and n_galilee == 10 and n_poincare == 10,
          f"{n_jet} ; {n_rel} ; ecarts {worst_u:.1e} et {worst_a:.1e} ; {n_galilee} et {n_poincare}")

    # B
    print("B. Vitesse et acceleration sont-elles des directions libres ?")
    print("    Une direction libre garde de l'energie pour elle. A l'equilibre chaque grandeur libre dont l'energie est un carre recoit kT/2.")
    c3, c45, c15 = 3 * R_GAS, 4.5 * R_GAS, 1.5 * R_GAS
    solids = {"cuivre": 24.44, "aluminium": 24.20, "fer": 25.10, "argent": 25.35, "or": 25.42, "plomb": 26.65}     # J/(mol K), de memoire
    argon_cv = 12.48                                                                                              # de memoire
    print(f"    Atome d'un solide : 3 positions et 3 vitesses, 6 carres : chaleur molaire 3R = {c3:.2f} J/(mol K). Avec 3 accelerations de plus : {c45:.2f}.")
    print("    Mesure : " + " ; ".join(f"{k} {v:.2f}" for k, v in solids.items()) + ".")
    dev = max(abs(v / c3 - 1) for v in solids.values()); far = min(1 - v / c45 for v in solids.values())
    print(f"    Ecart a 3R : {100*dev:.0f} % au plus. Ecart a 4,5R : {100*far:.0f} % au moins.")
    print(f"    Atome d'un gaz, sans ressort : 3 vitesses seulement : 3R/2 = {c15:.2f}. Mesure pour l'argon : {argon_cv:.2f}.")
    vn = sqrt(KB * 300 / 1e-12)
    print(f"    Meme regle dans un circuit : la charge du condensateur et le courant de la bobine recoivent chacun kT/2, rien d'autre.")
    print(f"    Bruit d'un condensateur de 1 pF a 300 K : racine(kT/C) = {1e6*vn:.0f} microvolts.")
    print("    -> la position et la vitesse comptent, l'acceleration ne compte pas : elle n'est pas une grandeur libre, elle se deduit des")
    print("       deux autres par la force. Et position et vitesse d'un meme axe font un seul degre de liberte, pas deux (R121).\n")
    check("B. chaleur : six metaux a moins de 8 % de 3R et a plus de 25 % sous 4,5R ; argon a moins de 1 % de 3R/2 ; bruit de 64 microvolts pour 1 pF",
          dev < 0.08 and far > 0.25 and abs(argon_cv / c15 - 1) < 0.01 and abs(1e6 * vn - 64.4) < 0.5,
          f"3R = {c3:.2f} ; ecart {100*dev:.1f} % ; 4,5R = {c45:.2f}, marge {100*far:.0f} % ; argon {argon_cv:.2f} pour {c15:.2f} ; {1e6*vn:.1f} microvolts")

    # C
    print("C. Une acceleration libre")
    w1, w2, amp = 1.0, 1.7, 1.0
    e_modes = []
    for w in (w1, w2):
        es = []
        for i in range(9):
            t = 0.4 * i
            es.append(ostrogradsky_energy(amp * cos(w * t), -amp * w * sin(w * t), -amp * w * w * cos(w * t), amp * w ** 3 * sin(w * t), w1, w2))
        e_modes.append((sum(es) / len(es), max(es) - min(es)))
    print("    Si l'acceleration est une donnee de plus, l'equation du mouvement monte au quatrieme ordre. Exemple le plus simple, deux frequences")
    print(f"    {w1} et {w2} : l'energie conservee vaut {e_modes[0][0]:+.4f} sur le premier mode et {e_modes[1][0]:+.4f} sur le second (constantes a {max(e_modes[0][1], e_modes[1][1]):.0e} pres).")
    print("    Les deux signes sont opposes pour toute paire de frequences : l'un des modes rend de l'energie sans fond. C'est le theoreme")
    print("    d'Ostrogradski (1850). Aucun systeme stable connu n'a d'acceleration libre.")
    re, c = 2.8179403262e-15, 2.99792458e8
    tau = 2 * re / (3 * c)
    print(f"    Cas reel le plus proche : la force de freinage du rayonnement de l'electron, du troisieme ordre. Sans force, l'acceleration")
    print(f"    s'emballe comme exp(t / tau), tau = {tau:.2e} s : multipliee par {exp(1e-22/tau):.1e} en 1e-22 s.\n")
    check("C. acceleration libre : energies de signes opposes sur les deux modes, constantes a 1e-9 ; valeurs (w1^2 - w2^2) w1^2 / 2 et (w2^2 - w1^2) w2^2 / 2 ; tau = 6,27e-24 s",
          e_modes[0][0] * e_modes[1][0] < 0 and max(e_modes[0][1], e_modes[1][1]) < 1e-9
          and abs(e_modes[0][0] - 0.5 * w1 ** 2 * (w1 ** 2 - w2 ** 2)) < 1e-9 and abs(e_modes[1][0] - 0.5 * w2 ** 2 * (w2 ** 2 - w1 ** 2)) < 1e-9
          and abs(tau / 6.27e-24 - 1) < 0.002, f"{e_modes[0][0]:+.4f} et {e_modes[1][0]:+.4f} ; tau = {tau:.3e} s")

    # D
    print("D. Ce que la corde exige de ses dix dimensions")
    so19, poinc4 = 10 * 9 // 2, 10
    def first_level(n, fermions):                                    # masse au carre du premier niveau, en unites de 1/alpha'
        return (0.5 - (n - 2) / 16) if fermions else (1 - (n - 2) / 24)
    m4, m10 = first_level(4, True), first_level(10, True)
    print(f"    Dix directions interchangeables : {so19} rotations et changements de vitesse qui les melangent. La position, la vitesse et")
    print(f"    l'acceleration d'un point n'en ont que {poinc4}, celles de l'espace-temps ordinaire, et aucune ne change une position en vitesse.")
    print("    Dix directions independantes : chacune porte ses propres vibrations. La vitesse et l'acceleration d'une coordonnee de la corde")
    print("    sont les derivees de cette coordonnee : elles n'ajoutent aucune vibration. Avec x, y, z et le temps seuls, le premier niveau a")
    print(f"    la masse au carre {m4:+.3f} au lieu de {m10:+.3f} : c'est l'incoherence a quatre dimensions de R127 et R132, inchangee.")
    print("    Dimensions cachees : celles de la corde sont repliees et minuscules. La vitesse et l'acceleration s'observent et ne sont pas")
    gexp = 9 - 1
    print(f"    bornees a une petite taille ; six directions etendues de plus feraient une gravite en 1/r^{gexp} (R129).\n")
    check("D. corde : 45 transformations contre 10 ; premier niveau a +3/8 avec quatre coordonnees independantes et a 0 avec dix ; gravite en 1/r^8 pour neuf directions etendues",
          so19 == 45 and poinc4 == 10 and abs(m4 - 0.375) < 1e-12 and abs(m10) < 1e-12 and first_level(26, False) == 0 and gexp == 8,
          f"{so19} contre {poinc4} ; {m4:+.3f} et {m10:+.3f} ; 1/r^{gexp}")

    # E
    print("E. Ou le compte est vrai")
    print("    1. Comme liste des grandeurs du mouvement d'un point : exact, dix en relativite (A).")
    print("    2. Comme liste des symetries de l'espace et du temps, avec l'orientation a la place de l'acceleration : dix aussi (A).")
    print("    3. Dans un circuit : charge, courant, tension aux bornes de la bobine, c'est position, vitesse, acceleration. C'est l'enonce")
    print("       du 21 novembre, et R121 l'a reduit : charge et courant sont une seule coordonnee et sa vitesse.")
    print("    4. En theorie des cordes, la position et son partenaire de type impulsion existent cote a cote : c'est l'echange L, C du")
    print("       dictionnaire, la dualite T (R127). Il double les memes dimensions, il n'en ajoute pas. L'acceleration n'y a pas de place.\n")

    print("Verdict : le compte est exact, et c'est un vrai nombre de la physique a quatre dimensions. Mais ce n'est pas le dix de la corde :")
    print("position et vitesse d'un axe font un seul degre de liberte, l'acceleration se deduit des deux par la force, et la chaleur des")
    print("solides le mesure, 3R et non 4,5R. La corde demande dix directions independantes et interchangeables ; ici il y en a quatre.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
