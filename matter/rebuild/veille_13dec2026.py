#!/usr/bin/env python3
"""R143 -- Veille du 13 decembre 2026 : les criteres du depot contre ce qui est sorti depuis R119 (21 novembre).

Seconde moitie de la mise a jour de la CD du 13 decembre : apres ce que le dossier a appris (R142), ce que les autres
ont publie. Les deux mises a jour precedentes, R118 et R119, etaient des revues de publications.

Methode. Recherche datee dans les resumes d'arXiv, archives de physique, textes soumis ou revises du 21 novembre au
13 decembre 2026 : 53 requetes, 172 resultats, doublons compris. Les titres sont tous lus ; les resumes des articles
qui touchent un critere sont lus a la source, et un article l'est en entier (arXiv:2603.28668v2). Limite : arXiv
seulement, par expressions exactes ; une annonce hors d'arXiv, ou un resume qui emploie d'autres mots, echappe a la
veille.

  A. La tension du fil des hadrons. Aucune nouvelle valeur du reseau au point physique, aucun nouvel ajustement des
     trajectoires. Un element nouveau pour la question B3 : la thermodynamique des hadrons. Dans le modele de corde a
     quatre dimensions la temperature de Hagedorn est liee a la tension, T_H = racine(3 sigma / (2 pi)). Marczenko et
     Redlich (arXiv:2601.22902, Phys. Rev. C 114, 025205 (2026)) tirent T_H = 323(3) MeV d'un ajustement des
     fluctuations du nombre baryonique calculees sur le reseau ; Marczenko, McLerran et Redlich (arXiv:2603.28668,
     version 2 du 10 decembre 2026) l'etendent aux hadrons charmes et beaux, et notent que la pente de Regge
     0,88 GeV^-2 des ajustements de trajectoires donne 295 MeV, qui decrit moins bien ces donnees.
  B. Les criteres qui ne bougent pas : non-linearite du vide, Lorentz, sursauts de trous noirs primordiaux, echos,
     tests de la relativite generale, alpha, masse du tau, ecart neutron-proton, masse du neutrino.
  C. Deux mesures nouvelles, sans effet sur un critere : les photons radiatifs de PRad (arXiv:2612.14072) et la masse
     du point rouge A2744-QSO1 (arXiv:2611.37914).
  D. Le chemin C : aucune mesure d'un horizon sur une ligne electrique.
  Verdict : aucun critere du dossier ne bouge. L'ecart entre les deux tensions a maintenant un troisieme temoin, la
  thermodynamique des hadrons, qui tombe du cote du reseau : 467 +- 4 MeV si la relation de la corde est prise au pied
  de la lettre. Ce temoin est lui aussi un calcul sur reseau, d'une autre grandeur que le potentiel statique.
"""
from math import pi, sqrt, log10

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

HBARC = 197.3269804
ME = 0.51099895
LAM = HBARC / ME
L1 = (2 * pi * LAM / 3) * 3 ** (-2 * pi)                 # l_1(9), fm
RS_BASE = sqrt(pi * HBARC / L1 ** 2 * HBARC)             # racine de la tension de la base, MeV

# requetes (expressions cherchees dans les resumes) et nombre de resultats, 21 novembre - 13 decembre 2026
QUERIES = [
    ("tension du fil", [("string tension", 11), ("static potential", 5), ("Regge trajectories", 9), ("string breaking", 5),
                        ("effective string", 1), ("flux tube", 13), ("Nambu-Goto", 4), ("static energy", 6), ("heavy-quark potential", 2),
                        ("quark-antiquark potential", 3), ("Hagedorn", 6), ("Regge slope", 1), ("Sommer + lattice", 0)]),
    ("non-linearite du vide", [("vacuum birefringence", 3), ("photon-photon scattering", 0), ("XFEL + vacuum", 0), ("Euler-Heisenberg", 4),
                               ("light-by-light + laser", 1)]),
    ("Lorentz", [("Lorentz invariance violation", 1), ("LHAASO + quantum gravity", 0), ("LHAASO + Lorentz", 0), ("quantum gravity + time delay", 0),
                 ("preferred-frame", 0), ("preferred frame", 0), ("pulsar + strong equivalence principle", 0)]),
    ("trous noirs et ondes gravitationnelles", [("primordial black hole + burst", 1), ("primordial black holes + evaporation", 6),
                                                ("primordial black hole + gamma-ray", 2), ("echoes + gravitational", 5),
                                                ("tests of general relativity", 5), ("GWTC", 19), ("little red dots", 32)]),
    ("le reste", [("proton charge radius", 0), ("proton radius", 1), ("mass difference + neutron + proton", 2), ("isospin-breaking + lattice", 4),
                  ("QCD+QED", 4), ("mass splitting + nucleon", 0), ("fine-structure constant + measurement", 3),
                  ("electron + anomalous magnetic moment + measurement", 1), ("tau lepton + mass + measurement", 0), ("KATRIN", 4), ("Koide", 1),
                  ("intersecting D6", 1)]),
    ("chemin C", [("Hawking radiation + analogue", 0), ("Hawking radiation + analog", 2), ("transmission line + Hawking", 0),
                  ("transmission line + horizon", 0), ("analogue gravity", 1), ("analog gravity", 1), ("Hawking + circuit", 0),
                  ("nonlinear transmission line", 0), ("varactor", 2)]),
]

def t_hagedorn(rs, d=4):
    """Temperature de Hagedorn d'une corde bosonique libre en dimension d, pour une tension de racine rs."""
    return rs * sqrt(3 / (pi * (d - 2)))

def main():
    print("R143 -- veille du 13 decembre 2026\n")
    nq = sum(len(q) for _, q in QUERIES); nr = sum(n for _, q in QUERIES for _, n in q)
    print(f"Recherche datee dans les resumes d'arXiv, 21 novembre - 13 decembre 2026 : {nq} requetes, {nr} resultats, doublons compris")
    for name, q in QUERIES:
        print(f"    {name} : " + " ; ".join(f"{t} ({n})" for t, n in q))
    print()
    check("Methode : 53 requetes, 172 resultats", nq == 53 and nr == 172, f"{nq} requetes ; {nr} resultats")

    # A
    print("A. La tension du fil des hadrons : un troisieme temoin, la thermodynamique")
    k4 = sqrt(3 / (2 * pi))
    ap26 = 1.0; sig26 = 1 / (2 * pi * ap26)                          # controle : a 26 dimensions T_H = 1/(4 pi racine(alpha'))
    ctrl = t_hagedorn(sqrt(sig26), 26) * 4 * pi * sqrt(ap26)
    print(f"    Corde bosonique libre : T_H = racine(3 sigma / (pi (D - 2))). Controle a 26 dimensions : 4 pi racine(alpha') T_H = {ctrl:.6f}.")
    print(f"    A quatre dimensions T_H = {k4:.4f} racine(sigma) : c'est la relation employee par l'article.")
    th, dth = 323.0, 3.0
    rs_th, drs_th = th / k4, dth / k4
    rs_088 = sqrt(1 / (2 * pi * 0.88)) * 1e3
    lo, hi = 300 / k4, 340 / k4
    print(f"    Thermodynamique des hadrons : T_H = {th:.0f} +- {dth:.0f} MeV, soit racine(sigma) = {rs_th:.1f} +- {drs_th:.1f} MeV.")
    print(f"    Pente de Regge 0,88 GeV^-2 : racine(sigma) = {rs_088:.1f} MeV, soit T_H = {t_hagedorn(rs_088):.1f} MeV ; l'article ecrit 295.")
    print(f"    « Les valeurs recentes du reseau donnent 300 a 340 MeV » : racine(sigma) entre {lo:.0f} et {hi:.0f} MeV.")
    rows = [("spectres, R137", 423.7, 2.5), ("base", RS_BASE, 0.0), ("reseau, modele de l'article de 2024", 445.0, 7.0), ("reseau, forme d'une corde, R139", 454.8, 8.1)]
    pulls = {}
    print("    Les tensions du dossier, traduites en temperature de Hagedorn, et leur ecart a 323 +- 3 MeV :")
    for name, rs, drs in rows:
        t, dt = t_hagedorn(rs), t_hagedorn(drs)
        pulls[name] = (th - t) / sqrt(dth ** 2 + dt ** 2)
        print(f"      {name:36s} {rs:6.1f} +- {drs:3.1f} MeV  ->  {t:6.1f} +- {dt:3.1f} MeV ; ecart {pulls[name]:4.1f} ecarts types")
    print("    -> le troisieme temoin tombe du cote du reseau : compatible avec la valeur de R139, a plus de huit ecarts types des")
    print("       spectres. Reserves : ce temoin vient lui aussi d'un calcul sur reseau, celui des fluctuations du nombre baryonique dans")
    print("       la matiere chaude, et non d'une mesure ; le +- 3 est l'erreur d'un ajustement, pas celle du modele ; la relation est")
    print("       celle d'une corde libre. Aucun nombre de la CD n'y entre.\n")
    check("A. relation de Hagedorn controlee a 26 dimensions ; 323(3) MeV donne 467,4 +- 4,3 MeV ; la pente 0,88 donne 294 a 296 MeV ; ecart a plus de 5 ecarts types des spectres et de la base, a moins de 2 de la valeur de R139, entre 2 et 3,5 de celle de 2024",
          abs(ctrl - 1) < 1e-12 and abs(rs_th - 467.4) < 0.1 and abs(drs_th - 4.3) < 0.05 and 293.5 < t_hagedorn(rs_088) < 296
          and pulls["spectres, R137"] > 5 and pulls["base"] > 5 and pulls["reseau, forme d'une corde, R139"] < 2 and 2 < pulls["reseau, modele de l'article de 2024"] < 3.5,
          f"{rs_th:.1f} +- {drs_th:.1f} MeV ; {t_hagedorn(rs_088):.1f} MeV ; " + " ; ".join(f"{v:.1f}" for v in pulls.values()))

    # B
    print("B. Les criteres qui ne bougent pas")
    print("    Non-linearite du vide : rien de neuf ; la borne de R119 tient (7e4 fois la QED a 116 eV).")
    print("    Lorentz : aucune nouvelle borne ; un article de theorie (arXiv:2611.36178).")
    print("    Sursauts de trous noirs primordiaux, echos, tests de la relativite generale : aucune recherche nouvelle ; GWTC-5.0 est")
    print("    exploite (19 articles), sans nouveau catalogue ; deux articles de theorie sur les echos (arXiv:2611.41157, arXiv:2612.13853).")
    np_pull = (2.52 - 2.47) / 0.29
    print(f"    Ecart neutron-proton : aucune nouvelle valeur du reseau ; la part forte de la base, 2,47 MeV, reste a {np_pull:.1f} ecart type de 2,52 +- 0,29.")
    print("    alpha, masse du tau : rien. Neutrino : une reanalyse des donnees de KATRIN (arXiv:2612.15661), compatible avec la limite publiee.\n")
    check("B. aucune nouvelle valeur sur les criteres de R119 ; l'ecart neutron-proton de la base reste a moins de 0,5 ecart type du reseau",
          np_pull < 0.5 and dict(QUERIES[2][1])["Lorentz invariance violation"] == 1 and dict(QUERIES[4][1])["tau lepton + mass + measurement"] == 0, f"{np_pull:.2f}")

    # C
    print("C. Deux mesures nouvelles, sans effet sur un critere")
    rp_base, rp_mes = L1, 0.8409
    print("    Rayon du proton : la collaboration PRad publie la premiere mesure directe des photons rayonnes dans la diffusion")
    print("    electron-electron, en accord avec le calcul (arXiv:2612.14072, 8 decembre). C'est la correction dont depend sa mesure du rayon ;")
    print(f"    aucune nouvelle valeur du rayon. La base reste a {100*(rp_base/rp_mes-1):+.1f} % de {rp_mes} fm.")
    lines_lo, lines_hi, dyn, ddyn = 6.7, 7.3, 7.7, 0.3
    cut_v210, cut_r125 = log10(1.29e6), log10(3.9e5)
    print(f"    Point rouge A2744-QSO1 : nouvelle spectroscopie profonde (arXiv:2611.37914, 27 novembre). Masse par les raies 10^{lines_lo} a 10^{lines_hi}")
    print(f"    masses solaires, en accord avec la masse dynamique 10^({dyn} +- {ddyn}). La coupure du manuscrit etait a 10^{cut_v210:.2f}, et a 10^{cut_r125:.2f}")
    print("    apres l'erratum : l'objet reste au-dessus. Ce test etait deja retire (E7) ; il ne se rouvre pas.\n")
    check("C. rayon du proton : pas de nouvelle valeur, base a -3,3 % ; A2744-QSO1 au-dessus des deux coupures, par les raies et par la dynamique",
          abs(100 * (rp_base / rp_mes - 1) + 3.3) < 0.1 and lines_lo > cut_v210 and dyn - ddyn > cut_v210 and cut_r125 < cut_v210,
          f"{100*(rp_base/rp_mes-1):+.1f} % ; coupures 10^{cut_v210:.2f} et 10^{cut_r125:.2f} ; masse 10^{lines_lo} a 10^{lines_hi}")

    # D
    print("D. Le chemin C, mis de cote le 27 novembre")
    qc = dict(QUERIES[5][1])
    n_line = qc["transmission line + Hawking"] + qc["transmission line + horizon"] + qc["Hawking + circuit"] + qc["nonlinear transmission line"]
    print(f"    Horizon sur une ligne electrique : {n_line} resultat sur quatre requetes. Les deux articles a varicaps sont des surfaces modulees dans")
    print("    le temps, sans horizon (arXiv:2612.05867, arXiv:2611.38686). Une proposition dans un guide d'ondes dielectrique accelere")
    print("    (arXiv:2612.04499). Le constat de R140 tient : aucune mesure de cette loi sur une ligne electrique n'a ete trouvee.\n")
    check("D. chemin C : aucun resultat pour un horizon sur une ligne electrique", n_line == 0, f"{n_line} resultat")

    print("Verdict : aucun critere du dossier ne bouge. Un element nouveau pour la question B3 : la thermodynamique des hadrons donne")
    print(f"racine(sigma) = {rs_th:.0f} +- {drs_th:.0f} MeV si la relation de la corde est prise au pied de la lettre, du cote du reseau (455 +- 8)")
    print("et loin des spectres (424 +- 2,5). L'ecart entre les deux tensions n'est donc pas propre au potentiel statique : deux calculs")
    print("sur reseau, de deux grandeurs differentes, sont du meme cote, et les masses mesurees de l'autre. A lire pour l'etude des")
    print("cordes : une borne generale sur les trajectoires de Regge, au plus lineaires en masse (arXiv:2612.07430).\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
