#!/usr/bin/env python3
"""R151 -- L'ecart de 31 MeV devant la regle publiee de la demi-largeur appliquee a l'ajustement du dossier.

Critere, seuils et convention : R151_CRITERE.md, ecrits le 19 decembre 2026 avant le premier ajustement de ce type
(heures et empreinte au registre, R151). Ce script ne fait que les executer. Il reutilise par import le calcul de R136
(ds_b1_reproduction.py) et les masses de R137 (ds_pdg2026_update.py). L'autre controle du critere, la lecture des
publications, est dans R151_PUBLICATIONS.md.

Question. La tension tiree des masses mesurees vaut 423,7 +- 2,5 MeV (R137). Ce +- 2,5 est la dispersion de
l'ajustement, tous les etats pesant autant. La regle publiee (Masjuan, Ruiz Arriola, Broniowski, Phys. Rev. D 85,
094006 (2012), arXiv:1203.4782) prend pour incertitude de la masse d'une resonance la moitie de sa largeur. Avec
cette regle, l'ecart au reseau tient-il encore ?

  A. Controle : l'ajustement de R137 refait par import, 423,7 +- 2,5 MeV.
  B. L'ajustement a la demi-largeur : les 21 etats des quatre familles legeres sans etrangete, modele de R136 et R137
     inchange (corde tournante, extremites de 60 MeV, une pente commune, une ordonnee par famille), mesure d'ecart de
     l'equation (4) de la source : chi2 = somme ((E^2 - M^2) / (Gamma M))^2. Incertitude : Delta chi2 = 1 sur la pente,
     ordonnees reajustees, sans remise a l'echelle.
  C. Ecarts contre 445 +- 6,7 MeV (publie) et 455 +- 8 MeV (forme d'une corde, R139) ; pour information 467 +- 4 (R143).
  D. Verdict selon les seuils de R151_CRITERE.md : sous 2 des deux cotes, l'ecart est explique par l'incertitude propre
     des masses des resonances ; au-dessus de 3 des deux cotes, il tient ; sinon, non tranche.
  E. Sensibilites annoncees, sans valeur de verdict : (a) memes 21 etats, ancienne mesure d'ecart ; (b) variante en
     masse de la note 2 de la source ; (c) tension que donne la pente publiee par la source, 1,16(4) GeV^2.
  F. Pour memoire, ajoute a l'inscription au dossier, sans controle ni valeur de verdict : part de la valeur et part
     de l'incertitude dans la baisse de l'ecart ; position de la valeur de la base, retiree comme prediction (R134).

Choix d'execution, ecrits ici avant le premier lancement :
  1. Dans l'equation (4) le denominateur est Gamma M avec la masse et la largeur mesurees : c'est la barre d'erreur
     que la source trace sur ses points, Delta M^2 = +- Gamma M.
  2. Largeurs et masses : PDG 2026, lues sur pdg.lbl.gov le 19 decembre 2026 (table de synthese des mesons, fiches de
     rho5(2350) et f6(2510), fiche « Further States »). Aucune n'est citee de memoire : le verdict est donne une fois.
     Seule la valeur centrale d'une largeur entre dans le calcul ; son erreur est tabulee pour memoire.
  3. rho(770) : masse et largeur de Breit-Wigner du rho neutre, la masse que prend R137.
  4. L'intervalle Delta chi2 = 1 peut etre dissymetrique. Erreur retenue pour l'ecart au reseau : le cote de
     l'intervalle tourne vers le reseau, celui des tensions hautes. L'autre cote et la demi-largeur de l'intervalle
     sont affiches ; si le verdict changeait avec ce choix, ce serait dit.
  5. Controles du calcul, independants des donnees du verdict : avec des extremites sans masse le probleme est une
     regression lineaire ponderee, qui a une solution exacte ; le minimiseur doit la redonner, pente et erreur. La
     meme solution exacte, famille par famille, est comparee a la table I de la source (masses de 2011).

Apres le premier lancement (sortie gardee telle quelle dans R151_premier_lancement.txt) : affichage des largeurs
retouche, et bornes de non-regression ajoutees aux controles B4, C, D et E autour des valeurs obtenues. Ni les
donnees, ni le modele, ni la mesure d'ecart, ni les seuils n'ont change entre les deux lancements.

A l'inscription au dossier, le 22 decembre 2026 : le script, nomme ds_demi_largeur.py pendant le calcul, prend son nom
actuel, importe ses voisins depuis son propre repertoire, et cite le critere sous son nom de depot (CRITERE.md pendant
le calcul). Titre et en-tete accordes au registre. Le bloc F est ajoute : il n'affiche que des differences deja
calculees, sans controle. Donnees, modele, mesure d'ecart, seuils et controles A a E inchanges.

Lancement : python3 ds_half_width_rule.py
"""
from math import pi, sqrt
import ds_b1_reproduction as b1
import ds_pdg2026_update as up

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

SYN = "table de synthese des mesons"
FUR = "fiche Further States"
# (famille, J, nom, masse, erreur, largeur, erreur) en MeV, puis l'origine. PDG 2026 : F. Takahashi et al. (Particle
# Data Group), Int. J. Mod. Phys. A 41, 2630011 (2026) ; fichiers rpp2026-sum-mesons.pdf, rpp2026-list-rho5-2350.pdf,
# rpp2026-list-f6-2510.pdf et rpp2026-list-further-states.pdf de pdg.lbl.gov, lus le 19 decembre 2026.
STATES = [
    ("pi/b",    1, "b1(1235)",     1229.5,   3.2,   142.0,     9.0,     SYN),
    ("pi/b",    2, "pi2(1670)",    1670.6,   2.9,   258.0,     9.0,     SYN + " ; masse +2,9 -1,2 ; largeur +8 -9"),
    ("pi/b",    3, "b3(2030)",     2032.0,   12.0,  117.0,     11.0,    FUR + " ; une seule mesure (ANISOVICH 02)"),
    ("pi/b",    4, "pi4(2250)",    2250.0,   15.0,  215.0,     25.0,    FUR + " ; une seule mesure (ANISOVICH 01F)"),
    ("rho/a",   1, "rho(770)",     775.26,   0.23,  147.4,     0.8,     SYN + " ; rho neutre, Breit-Wigner"),
    ("rho/a",   2, "a2(1320)",     1318.2,   0.6,   107.0,     5.0,     SYN),
    ("rho/a",   3, "rho3(1690)",   1688.8,   2.1,   161.0,     10.0,    SYN),
    ("rho/a",   4, "a4(1970)",     1967.0,   16.0,  324.0,     18.0,    SYN + " ; largeur +15 -18"),
    ("rho/a",   5, "rho5(2350)",   2330.0,   35.0,  400.0,     100.0,   "fiche rho5(2350) ; seule mesure retenue (ALDE 95)"),
    ("rho/a",   6, "a6(2450)",     2450.0,   130.0, 400.0,     250.0,   FUR + " ; une seule mesure (CLELAND 82B)"),
    ("eta/h",   0, "eta(548)",     547.862,  0.017, 0.00131,   0.00005, SYN + " ; largeur 1,31 +- 0,05 keV"),
    ("eta/h",   1, "h1(1170)",     1166.0,   6.0,   375.0,     35.0,    SYN),
    ("eta/h",   2, "eta2(1645)",   1617.0,   5.0,   181.0,     11.0,    SYN),
    ("eta/h",   3, "h3(2025)",     2025.0,   20.0,  145.0,     30.0,    FUR + " ; une seule mesure (ANISOVICH 02B)"),
    ("eta/h",   4, "eta4(2330)",   2328.0,   38.0,  240.0,     90.0,    FUR + " ; une seule mesure (ANISOVICH 00J)"),
    ("omega/f", 1, "omega(782)",   782.66,   0.13,  8.68,      0.13,    SYN),
    ("omega/f", 2, "f2(1270)",     1275.4,   0.8,   186.6,     2.8,     SYN + " ; Breit-Wigner ; largeur +2,8 -2,2"),
    ("omega/f", 3, "omega3(1670)", 1667.0,   4.0,   168.0,     10.0,    SYN),
    ("omega/f", 4, "f4(2050)",     2018.0,   11.0,  237.0,     18.0,    SYN),
    ("omega/f", 5, "omega5(2250)", 2250.0,   70.0,  320.0,     95.0,    FUR + " ; une seule entree (BUGG 04)"),
    ("omega/f", 6, "f6(2510)",     2470.0,   50.0,  260.0,     40.0,    "fiche f6(2510) ; moyenne du PDG"),
]
FAMILIES = ("pi/b", "rho/a", "eta/h", "omega/f")
ML = b1.UNIV_MASS["u"]                        # 60 MeV, valeur de l'article de 2014
LATTICE = (("reseau, tension publiee", 445.0, 6.7), ("reseau, forme d'une corde (R139)", 455.0, 8.0))
INFO = ("thermodynamique des hadrons (R143)", 467.0, 4.0)
TABLE_I = {"rho/a": (1.19, 0.10), "eta/h": (1.22, 0.10), "omega/f": (1.09, 0.11)}     # source, table I, GeV^2
BETA_PUB = (1.16, 0.04)                                                                # source, section IV, GeV^2

def rs(ap): return 1e3 / sqrt(2 * pi * ap)

def family(name):
    """Etats d'une famille : (J, masse en GeV, largeur en GeV)."""
    return [(J, M * 1e-3, G * 1e-3) for f, J, _, M, _, G, _, _ in STATES if f == name]

def term_hw(E, M, G): return ((E * E - M * M) / (G * M)) ** 2          # equation (4) de la source
def term_mass(E, M, G): return ((E - M) / (G / 2)) ** 2                # variante de la note 2

def fam_min(st, ap, term, m=ML, n=60):
    """Ordonnee qui minimise la mesure d'ecart d'une famille a pente fixee, et ce minimum."""
    jmin = min(J for J, _, _ in st)
    f = lambda a: sum(term(b1.mass_of(J - a, ap, m, m), M, G) for J, M, G in st)
    a = b1.golden(f, jmin - 6.0, jmin - 1e-9, n)
    return a, f(a)

def profile(ap, term, m=ML):
    tot = 0.0; out = {}
    for name in FAMILIES:
        a, s = fam_min(family(name), ap, term, m)
        out[name] = (a, s); tot += s
    return tot, out

def bisect(f, lo, hi, n=34):
    flo = f(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi); fm = f(mid)
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return 0.5 * (lo + hi)

def fit(term, m=ML):
    """Pente commune, intervalle Delta chi2 = 1, chi2 minimal, ordonnees."""
    g = lambda ap: profile(ap, term, m)[0]
    ap = b1.golden(g, 0.6, 1.2, 40)
    tot, out = profile(ap, term, m)
    lo = bisect(lambda x: g(x) - tot - 1.0, 0.45, ap)
    hi = bisect(lambda x: g(x) - tot - 1.0, ap, 1.60)
    return {"ap": ap, "lo": lo, "hi": hi, "chi2": tot, "fam": out, "g": g}

def exact_massless(names):
    """Regression lineaire ponderee M^2 = beta (J - a_f), poids 1 / (Gamma M)^2 : solution exacte."""
    sxx = sxy = 0.0
    for name in names:
        st = family(name)
        w = [1 / (G * M) ** 2 for _, M, G in st]
        jb = sum(wi * J for wi, (J, _, _) in zip(w, st)) / sum(w)
        yb = sum(wi * M * M for wi, (_, M, _) in zip(w, st)) / sum(w)
        sxx += sum(wi * (J - jb) ** 2 for wi, (J, _, _) in zip(w, st))
        sxy += sum(wi * (J - jb) * (M * M - yb) for wi, (J, M, _) in zip(w, st))
    return sxy / sxx, 1 / sqrt(sxx)

def nsig(x, dx, y, dy): return (y - x) / sqrt(dx * dx + dy * dy)

def main():
    print("R151 -- l'ecart de 31 MeV devant la regle publiee de la demi-largeur appliquee a l'ajustement du dossier\n")

    # A
    print("A. Controle : l'ajustement de R137 refait par import")
    ref = up.fit_universal(up.TRAJ_2026)
    rs_ref, drs_ref = rs(ref[0]), rs(ref[0]) * ref[1] / (2 * ref[0])
    n_ref = sum(len(st) for st, _, _ in up.TRAJ_2026.values())
    print(f"    {n_ref} etats, neuf familles, tous les etats pesant autant : alpha' = {ref[0]:.4f} +- {ref[1]:.4f} GeV^-2,"
          f" sqrt(sigma) = {rs_ref:.1f} +- {drs_ref:.1f} MeV")
    print("    l'erreur est la dispersion de l'ajustement autour du modele ; les erreurs et les largeurs du PDG n'y entrent pas")
    for label, v, dv in LATTICE:
        print(f"    contre {label} {v:.0f} +- {dv} MeV : {nsig(rs_ref, drs_ref, v, dv):.2f} ecarts types")
    print()
    check("A. R137 refait par import : 38 etats, sqrt(sigma) = 423,7 +- 2,5 MeV",
          n_ref == 38 and abs(rs_ref - 423.7) < 0.05 and abs(drs_ref - 2.5) < 0.05, f"{rs_ref:.2f} +- {drs_ref:.2f} MeV")

    # B
    print("B. L'ajustement a la demi-largeur")
    print("  B1. Masses et largeurs du PDG 2026, lues a la source (MeV) ; poids de chaque etat dans l'equation (4)")
    print("      famille  J  etat            masse            largeur          Gamma M (GeV^2)  origine")
    same = True
    for f, J, nm, M, dM, G, dG, src in STATES:
        ref_m = dict(up.TRAJ_2026[f][0])[J]
        same = same and abs(ref_m - M * 1e-3) < 1e-9
        gs = f"{G:.5f} +- {dG:.5f}" if G < 1 else (f"{G:.2f} +- {dG:.2f}" if G < 20 else f"{G:.1f} +- {dG:.1f}")
        print(f"      {f:8s} {J}  {nm:13s} {M:9.3f} +- {dM:7.3f}  {gs:19s}  {G*M*1e-6:11.3e}   {src}")
    n21 = len(STATES)
    narrow = [(nm, G * M * 1e-6) for _, _, nm, M, _, G, _, _ in STATES if G * M * 1e-6 < 0.05]
    single = [s[2] for s in STATES if "une seule" in s[7] or "seule mesure" in s[7]]
    print(f"      {n21} etats ; masses identiques a celles de R137 : {'oui' if same else 'NON'} ; aucune largeur citee de memoire")
    print("      etats tres etroits, qui ancrent leur famille : " + ", ".join(f"{nm} (Gamma M = {v:.1e} GeV^2)" for nm, v in narrow))
    print(f"      etats dont le PDG n'a qu'une mesure, sans moyenne : {', '.join(single)}\n")
    check("B1. 21 etats, masses identiques a R137, 21 largeurs lues a la source, aucune de memoire",
          n21 == 21 and same and all(s[5] > 0 for s in STATES), f"{n21} etats ; {len(single)} sans moyenne du PDG")

    print("  B2. Controle du minimiseur : extremites sans masse, solution exacte de la regression ponderee")
    beta_x, dbeta_x = exact_massless(FAMILIES)
    f0 = fit(term_hw, m=0.0)
    beta_n = 1 / f0["ap"]
    up_n, dn_n = 1 / f0["lo"] - beta_n, beta_n - 1 / f0["hi"]
    print(f"      exacte   : beta = {beta_x:.6f} +- {dbeta_x:.6f} GeV^2")
    print(f"      numerique: beta = {beta_n:.6f} + {up_n:.6f} - {dn_n:.6f} GeV^2 (Delta chi2 = 1, ordonnees reajustees)")
    ok_min = abs(beta_n / beta_x - 1) < 1e-6 and abs(up_n / dbeta_x - 1) < 1e-4 and abs(dn_n / dbeta_x - 1) < 1e-4
    print(f"      -> le minimiseur et la regle Delta chi2 = 1 redonnent la solution exacte : {'oui' if ok_min else 'NON'}\n")
    check("B2. minimiseur controle : pente a mieux que 1e-6 et erreur a mieux que 1e-4 de la solution exacte (extremites sans masse)",
          ok_min, f"beta = {beta_n:.6f} contre {beta_x:.6f} ; erreur {up_n:.6f} contre {dbeta_x:.6f}")

    print("  B3. Controle contre la source : droite simple, famille par famille, poids de la demi-largeur")
    slopes = {name: exact_massless([name]) for name in FAMILIES}
    ok_src = True
    for name in FAMILIES:
        b, db = slopes[name]
        if name in TABLE_I:
            pb, pdb = TABLE_I[name]
            ok_src = ok_src and abs(b - pb) < pdb
            print(f"      {name:8s} : beta = {b:.3f} +- {db:.3f} GeV^2 ; source, table I : {pb:.2f}({int(round(pdb*100))}) ; difference {b-pb:+.3f}")
        else:
            print(f"      {name:8s} : beta = {b:.3f} +- {db:.3f} GeV^2 ; non comparable : la trajectoire de la source part du pion")
    print("      les masses et largeurs ont bouge depuis l'edition 2011 qu'emploie la source (a4 : 1996 puis 1967 MeV)")
    print(f"      -> les trois pentes comparables tombent dans l'erreur publiee par la source : {'oui' if ok_src else 'NON'}\n")
    check("B3. regle appliquee comme la source : pentes de rho/a, eta/h et omega/f a moins d'une erreur publiee de la table I",
          ok_src, " ; ".join(f"{k} {slopes[k][0]:.3f}" for k in TABLE_I))

    print("  B4. Le modele du dossier (extremites de 60 MeV), equation (4), 21 etats")
    fh = fit(term_hw)
    ap, lo, hi = fh["ap"], fh["lo"], fh["hi"]
    ndof = n21 - len(FAMILIES) - 1
    rs_hw = rs(ap); e_up = rs(lo) - rs_hw; e_dn = rs_hw - rs(hi); e_sym = 0.5 * (e_up + e_dn)
    scan = [(x, fh["g"](x)) for x in (0.70, 0.75, 0.80, 0.84, 0.88, 0.92, 0.96, 1.00, 1.05, 1.10)]
    imin = min(range(len(scan)), key=lambda i: scan[i][1])
    unimodal = all(scan[i][1] > scan[i + 1][1] for i in range(imin)) and all(scan[i][1] < scan[i + 1][1] for i in range(imin, len(scan) - 1))
    print(f"      alpha' = {ap:.4f} + {hi-ap:.4f} - {ap-lo:.4f} GeV^-2 ; chi2 = {fh['chi2']:.2f} pour {ndof} degres de liberte ({fh['chi2']/ndof:.2f} par degre)")
    print(f"      sqrt(sigma) = {rs_hw:.1f} + {e_up:.1f} - {e_dn:.1f} MeV ; demi-largeur de l'intervalle : {e_sym:.1f} MeV")
    print("      profil du chi2 en fonction de la pente : " + " ; ".join(f"{x:.2f} : {v:.1f}" for x, v in scan))
    print("      ordonnees et part de chaque famille dans le chi2 : " + " ; ".join(f"{k} {fh['fam'][k][0]:+.3f} ({fh['fam'][k][1]:.2f})" for k in FAMILIES))
    print("      etat par etat : masse mesuree, masse du modele, ecart en MeV, ecart en barres de demi-largeur")
    pulls = {}
    for f, J, nm, M, dM, G, dG, src in STATES:
        E = b1.mass_of(J - fh["fam"][f][0], ap, ML, ML)
        pulls[nm] = (E * E - (M * 1e-3) ** 2) / (G * 1e-3 * M * 1e-3)
        print(f"        {f:8s} {nm:13s} {M:8.2f}  {E*1e3:8.2f}  {E*1e3-M:+8.2f}  {pulls[nm]:+6.2f}")
    worst = max(pulls, key=lambda k: abs(pulls[k]))
    print(f"      plus grand ecart : {worst}, {pulls[worst]:+.2f} barre\n")
    check("B4. ajustement a la demi-largeur : minimum unique sur le profil, 16 degres de liberte, ancres reproduites",
          unimodal and ndof == 16 and abs(pulls["eta(548)"]) < 0.05 and lo < ap < hi
          and abs(rs_hw - 429.36) < 0.05 and abs(e_up - 7.55) < 0.05 and abs(e_dn - 7.68) < 0.05 and abs(fh["chi2"] - 4.283) < 0.005,
          f"alpha' = {ap:.4f} + {hi-ap:.4f} - {ap-lo:.4f} ; sqrt(sigma) = {rs_hw:.1f} + {e_up:.1f} - {e_dn:.1f} MeV ; chi2 = {fh['chi2']:.2f}")

    # C
    print("C. Ecart au reseau, erreurs ajoutees en quadrature")
    n_up = [nsig(rs_hw, e_up, v, dv) for _, v, dv in LATTICE]
    n_sym = [nsig(rs_hw, e_sym, v, dv) for _, v, dv in LATTICE]
    n_dn = [nsig(rs_hw, e_dn, v, dv) for _, v, dv in LATTICE]
    for (label, v, dv), a, s, d in zip(LATTICE, n_up, n_sym, n_dn):
        print(f"    {label:34s} {v:.0f} +- {dv} MeV : {v-rs_hw:+.1f} MeV, {a:.2f} ecarts types"
              f" (demi-largeur de l'intervalle : {s:.2f} ; autre cote : {d:.2f})")
    n_info = nsig(rs_hw, e_up, INFO[1], INFO[2])
    print(f"    pour information, {INFO[0]} {INFO[1]:.0f} +- {INFO[2]:.0f} MeV : {INFO[1]-rs_hw:+.1f} MeV, {n_info:.2f} ecarts types")
    full = []
    for label, v, dv in LATTICE:
        joint = lambda x: fh["g"](x) - fh["chi2"] + ((rs(x) - v) / dv) ** 2
        xm = b1.golden(joint, lo - 0.2, hi, 30)
        full.append(sqrt(max(joint(xm), 0.0)))
    print(f"    controle par le profil complet (minimum de Delta chi2 des spectres + ecart au reseau au carre) : {full[0]:.2f} et {full[1]:.2f}\n")
    check("C. ecarts calcules contre 445 +- 6,7 et 455 +- 8 MeV ; controle par le profil complet a moins de 0,3 du calcul en quadrature",
          all(abs(a - f) < 0.3 for a, f in zip(n_up, full)) and abs(n_up[0] - 1.55) < 0.01 and abs(n_up[1] - 2.33) < 0.01 and abs(n_info - 4.41) < 0.01,
          f"{n_up[0]:.2f} et {n_up[1]:.2f} ecarts types ; profil complet {full[0]:.2f} et {full[1]:.2f} ; pour information {n_info:.2f}")

    # D
    print("D. Verdict selon les seuils de R151_CRITERE.md")
    def verdict(ns):
        if all(abs(x) < 2 for x in ns): return "explique"
        if all(abs(x) > 3 for x in ns): return "tient"
        return "non tranche"
    v_up, v_sym, v_dn = verdict(n_up), verdict(n_sym), verdict(n_dn)
    text = {"explique": "sous 2 des deux cotes : l'ecart est explique par l'incertitude propre des masses des resonances ; fermeture",
            "tient": "au-dessus de 3 des deux cotes : l'ecart tient",
            "non tranche": "ni sous 2 des deux cotes ni au-dessus de 3 des deux cotes : non tranche"}
    print(f"    {n_up[0]:.2f} contre 445 et {n_up[1]:.2f} contre 455 -> {text[v_up]}")
    print(f"    meme lecture avec la demi-largeur de l'intervalle : {v_sym} ; avec l'autre cote : {v_dn}")
    stable = v_up == v_sym == v_dn
    print(f"    le verdict depend-il du cote d'erreur retenu ? {'non' if stable else 'OUI'}")
    print("    aucune largeur n'etant citee de memoire, le verdict n'est donne qu'une fois\n")
    check("D. verdict tire mecaniquement des seuils ecrits d'avance : non tranche, quel que soit le cote d'erreur retenu",
          v_up == "non tranche" and stable, f"{v_up} ({n_up[0]:.2f} et {n_up[1]:.2f}) ; stable selon le cote d'erreur : {'oui' if stable else 'non'}")

    # E
    print("E. Sensibilites annoncees dans R151_CRITERE.md, sans valeur de verdict")
    four = {k: up.TRAJ_2026[k] for k in FAMILIES}
    fa = up.fit_universal(four)
    rs_a, drs_a = rs(fa[0]), rs(fa[0]) * fa[1] / (2 * fa[0])
    print(f"    (a) memes 21 etats, ancienne mesure d'ecart (poids egaux, erreur de dispersion) : alpha' = {fa[0]:.4f} +- {fa[1]:.4f},"
          f" sqrt(sigma) = {rs_a:.1f} +- {drs_a:.1f} MeV ; {nsig(rs_a, drs_a, 445, 6.7):.2f} et {nsig(rs_a, drs_a, 455, 8.0):.2f} ecarts types")
    fm = fit(term_mass)
    rs_m = rs(fm["ap"]); em_up = rs(fm["lo"]) - rs_m; em_dn = rs_m - rs(fm["hi"])
    print(f"    (b) variante en masse de la note 2 : alpha' = {fm['ap']:.4f} + {fm['hi']-fm['ap']:.4f} - {fm['ap']-fm['lo']:.4f},"
          f" sqrt(sigma) = {rs_m:.1f} + {em_up:.1f} - {em_dn:.1f} MeV, chi2 = {fm['chi2']:.2f} ;"
          f" {nsig(rs_m, em_up, 445, 6.7):.2f} et {nsig(rs_m, em_up, 455, 8.0):.2f} ecarts types")
    rs_c = 1e3 * sqrt(BETA_PUB[0] / (2 * pi)); drs_c = 0.5 * BETA_PUB[1] / BETA_PUB[0] * rs_c
    print(f"    (c) pente publiee par la source, beta = 1,16(4) GeV^2, droite simple : sqrt(sigma) = {rs_c:.1f} +- {drs_c:.1f} MeV ;"
          f" {nsig(rs_c, drs_c, 445, 6.7):.2f} et {nsig(rs_c, drs_c, 455, 8.0):.2f} ecarts types")
    print(f"    effet du choix des etats seul, de 38 a 21 : {rs_ref:.1f} -> {rs_a:.1f} MeV ; effet des poids seuls, sur 21 etats : {rs_a:.1f} -> {rs_hw:.1f} MeV")
    print(f"    l'erreur passe de +- {drs_ref:.1f} (dispersion, 38 etats) a + {e_up:.1f} - {e_dn:.1f} MeV (demi-largeurs, 21 etats)\n")
    check("E. trois sensibilites calculees : ancienne mesure sur 21 etats, variante en masse, pente publiee",
          abs(rs_a - 424.00) < 0.05 and abs(drs_a - 3.68) < 0.05 and abs(rs_m - 429.90) < 0.05 and abs(em_up - 7.59) < 0.05 and abs(rs_c - 429.67) < 0.05,
          f"(a) {rs_a:.1f} +- {drs_a:.1f} ; (b) {rs_m:.1f} + {em_up:.1f} - {em_dn:.1f} ; (c) {rs_c:.1f} +- {drs_c:.1f} MeV")

    # F
    print("F. Pour memoire, ajoute a l'inscription au dossier le 22 decembre 2026 : sans controle ni valeur de verdict")
    n_old = [nsig(rs_ref, drs_ref, v, dv) for _, v, dv in LATTICE]
    n_val = [nsig(rs_hw, drs_ref, v, dv) for _, v, dv in LATTICE]
    print(f"    baisse de l'ecart, contre 445 puis contre 455 : {n_old[0]:.2f} et {n_old[1]:.2f} avec l'ancienne valeur et l'ancienne erreur ;"
          f" {n_val[0]:.2f} et {n_val[1]:.2f} avec la nouvelle valeur et l'ancienne erreur ; {n_up[0]:.2f} et {n_up[1]:.2f} avec la nouvelle erreur")
    print("    -> le deplacement de la valeur et l'elargissement de l'erreur comptent a parts voisines")
    rs_base = rs(b1.AP_BASE)
    print(f"    valeur de la base, retiree comme prediction (R134), {rs_base:.1f} MeV : {(rs_base - rs_hw) / e_up:+.2f} ecart type de cette tension des spectres ;"
          f" {nsig(rs_base, 0.0, 445.0, 6.7):.2f} sous 445 +- 6,7 et {nsig(rs_base, 0.0, 455.0, 8.0):.2f} sous 455 +- 8 MeV\n")

    print("Verdict : " + text[v_up] + ".")
    print(f"Avec la regle publiee de la demi-largeur, la tension des 21 etats legers vaut {rs_hw:.1f} + {e_up:.1f} - {e_dn:.1f} MeV :")
    print(f"l'ecart au reseau est de {n_up[0]:.2f} ecart type contre 445 +- 6,7 MeV et de {n_up[1]:.2f} contre 455 +- 8 MeV.")
    print("Aucun nombre de la CD n'entre dans ce calcul.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
