#!/usr/bin/env python3
"""R150 -- La boule de glu de BESIII : une corde refermee est-elle une corde dipolaire ?

Question examinee (19 decembre 2026) : l'experience BESIII presente le X(2370) comme une boule de glu, un hadron fait
du seul lien entre les quarks, sans quark. Dans l'image de la corde, c'est une corde refermee sur elle-meme. Est-ce
une corde dipolaire, et que vaut la boucle fermee deja calculee au dossier (R120 D) ?

  A. Les mesures de BESIII, lues a la source.
  B. Le calcul sur reseau sans quarks, en unites de tension : la masse predite depend de la tension choisie.
  C. La boucle du dossier (R120 D) est la corde fermee de Nambu-Goto, comparee ici etat pour etat.
  D. La pente de la trajectoire : une corde fermee donne la moitie de celle des mesons.
  E. Une chaine de dipoles refermee : les maillons sont des dipoles, l'objet entier n'a ni bout ni pole.
  F. L'etat de la preuve : ce qui a ete publie depuis juillet 2026.
  Verdict : PHYSIQUE CONNUE, AUCUN NOMBRE PROPRE AU DOSSIER. Une boule de glu est la corde des hadrons refermee
  (R133). Dans l'ecriture en chaine (R131) c'est une chaine de dipoles refermee : chaque maillon est un dipole, mais
  l'objet entier n'a ni bout libre, ni pole, ni moment. La boucle du dossier tombe a 4 % de la boule la plus legere du
  reseau : COINCIDENCE d'echelle, une chance sur neuf a une sur deux. Elle ne dit rien du X(2370), qui est un autre
  etat. La masse du X(2370) ne tranche pas entre les deux tensions du dossier. Aucun critere ne bouge.

Sources, lues sur arXiv le 19 decembre 2026 : 2607.20366, 2605.26495, 2312.05324 (BESIII) ; 2007.06422, table 17
(reseau sans quarks) ; hep-ph/0409183 et 1507.01604 (trajectoires) ; 2609.16790 (revue) ; les treize prepublications
de la section F. Les tensions du dossier sont celles de R137, R139 et R143.
De memoire, a verifier a la source : la pente mesuree de la diffusion a haute energie, 0,25 GeV^-2 ; le modele du tube
de flux referme, publie en 1985.
"""
from math import sqrt, pi, log, cos, sin, hypot

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

HBARC = 197.3269804          # MeV fm

# Tensions du dossier, racine de sigma en MeV
T_SPEC = (423.7, 2.5)        # masses mesurees des mesons, R137
T_LATT = (454.8, 8.1)        # potentiel statique du reseau, forme de corde, R139
T_HAGE = (467.4, 4.3)        # temperature de Hagedorn, R143
T_BASE = 430.3               # formule de la base, retiree comme prediction (R134)

# Reseau sans quarks, arXiv:2007.06422, table 17 : masse / racine de sigma
LAT = {"0++": (3.405, 0.021), "2++": (4.894, 0.022), "0-+": (5.276, 0.045), "0++*": (5.855, 0.041), "4++": (7.60, 0.12)}
T_AT = (485.0, 6.0)          # tension retenue par les auteurs, par r0 = 0,472(5) fm
T_TRAD = 440.0               # valeur traditionnelle

# BESIII
M_2011 = (2376.3, 8.7, 3.2, 4.3)                 # premiere observation : masse, stat, syst +, syst -
M_2024 = (2395.0, 11.0, 26.0, 94.0)              # arXiv:2312.05324, avec la mesure du spin et de la parite
M_2026 = (2359.0, 13.0, 14.0)                    # arXiv:2605.26495, combinaison : masse, +, -
W_2011 = (83.0, 17.0, 44.0, 6.0)
W_2026 = (170.0, 44.0, 29.0)

def loop_energy(kappa):
    """Minimum de E(R) = 2 pi sigma R + kappa hbar c / R, en unites de racine de sigma (R120 D)."""
    return 2 * sqrt(2 * pi * kappa)

def main():
    print("R150 -- la boule de glu de BESIII : une corde refermee est-elle une corde dipolaire ?\n")

    # A
    print("A. Les mesures de BESIII")
    m26, up26, dn26 = M_2026
    d1 = (M_2011[0] - m26) / sqrt(M_2011[1] ** 2 + M_2011[3] ** 2 + up26 ** 2)
    d2 = (M_2024[0] - m26) / sqrt(M_2024[1] ** 2 + M_2024[3] ** 2 + up26 ** 2)
    dw = (W_2026[0] - W_2011[0]) / sqrt(W_2011[1] ** 2 + W_2011[2] ** 2 + W_2026[2] ** 2)
    print(f"    Masse du X(2370) : {M_2011[0]:.1f} MeV a la premiere observation, {M_2024[0]:.0f} avec la mesure du spin (0, parite negative),")
    print(f"    {m26:.0f} +{up26:.0f} -{dn26:.0f} en combinant deux desintegrations (plus de 14 et plus de 20 ecarts types). Les trois valeurs")
    print(f"    s'accordent : {d1:.1f} et {d2:.1f} ecart type. La largeur va de {W_2011[0]:.0f} a {W_2026[0]:.0f} MeV selon l'analyse ({dw:.1f} ecart type).")
    print("    Juillet 2026 (arXiv:2607.20366) : la desintegration vers K* K est absente, sous 2,7e-6 a 90 %. C'est la marque d'un etat qui")
    print("    ne prefere aucune sorte de quark. Les auteurs ecrivent que cela « supports » la boule de glu comme constituant dominant.")
    print("    Ils citent pour elle une masse calculee entre 2,3 et 3,0 GeV.")
    lo, hi = 2300.0, 3000.0
    band = (hi - lo) / ((hi + lo) / 2)
    print(f"    -> l'etat existe et ses nombres quantiques sont mesures. La masse seule ne designe rien : la plage citee fait {100*band:.0f} % de large.\n")
    check("A. trois masses de BESIII compatibles a moins de 2 ecarts types ; la plage du calcul cite fait plus de 20 % de large",
          abs(d1) < 2 and abs(d2) < 2 and lo < m26 < hi and band > 0.2, f"{d1:.2f} ; {d2:.2f} ; {100*band:.0f} %")

    # B
    print("B. Le calcul sur reseau sans quarks, en unites de tension")
    r_ps, e_ps = LAT["0-+"]
    print("    Le reseau sans quarks donne les masses en multiples de la racine de la tension de la corde (arXiv:2007.06422) :")
    print("    " + " ; ".join(f"{k} {v[0]:.3f}" for k, v in LAT.items()) + ".")
    m_at = r_ps * T_AT[0]
    print(f"    Pour passer en MeV il faut une tension. Les auteurs prennent {T_AT[0]:.0f} : l'etat 0-+ est a {m_at:.0f} MeV (publie : 2561).")
    print(f"    Avec la valeur traditionnelle, {T_TRAD:.0f} : {r_ps*T_TRAD:.0f} MeV. La revue de septembre 2026 (arXiv:2609.16790) note cette ambiguite.")
    rows = []
    for name, (t, et) in (("masses mesurees des mesons (R137)", T_SPEC), ("potentiel du reseau (R139)", T_LATT),
                          ("temperature de Hagedorn (R143)", T_HAGE), ("choix des auteurs", T_AT)):
        m = r_ps * t
        em = m * sqrt((e_ps / r_ps) ** 2 + (et / t) ** 2)
        err_x = up26 if m > m26 else dn26
        z = (m - m26) / sqrt(em ** 2 + err_x ** 2)
        rows.append((name, t, m, em, z))
        print(f"      tension {t:5.1f} MeV, {name:34s} : {m:4.0f} +- {em:2.0f} MeV, soit {z:+.1f} ecart type du X(2370)")
    z_spec, z_latt = rows[0][4], rows[1][4]
    gap = T_LATT[0] - T_SPEC[0]
    shift = r_ps * gap
    print(f"    L'ecart de {gap:.0f} MeV entre les deux tensions du dossier deplace la masse predite de {shift:.0f} MeV, contre {up26:.0f} d'erreur de mesure.")
    print("    -> avec la tension du reseau la masse tombe juste ; avec celle des spectres elle est trop basse. Mais ce rapport est celui")
    print("       d'un monde sans quarks, et l'identification du X(2370) est contestee (F) : ce n'est pas un quatrieme temoin de l'ecart.\n")
    check("B. le choix de tension des auteurs redonne leur masse publiee a 5 MeV pres",
          abs(m_at - 2561.0) < 5.0, f"{m_at:.0f} MeV")
    check("B. X(2370) a moins de 1 ecart type avec la tension du reseau, a plus de 4 avec celle des spectres ; l'ecart de tension pese plus de 10 fois l'erreur de mesure",
          abs(z_latt) < 1 and abs(z_spec) > 4 and shift > 10 * up26, f"{z_latt:+.2f} ; {z_spec:+.2f} ; {shift:.0f} MeV")

    # C
    print("C. La boucle du dossier (R120 D), etat pour etat")
    e_half, e_one = loop_energy(0.5), loop_energy(1.0)
    print("    Le dossier a ecrit l'energie d'une boucle de rayon R : tension fois longueur, plus un quantum divise par R.")
    print(f"    Son minimum vaut 2 racine(2 pi kappa) fois la racine de la tension : {e_half:.3f} pour un demi-quantum, {e_one:.3f} pour un quantum.")
    print(f"    Avec la tension de la base, {T_BASE:.1f} MeV : {e_half*T_BASE:.0f} et {e_one*T_BASE:.0f} MeV, les nombres de R120.")
    check("C. la boucle de R120 D : 1525 et 2157 MeV avec la tension de la base", abs(e_half * T_BASE - 1525.4) < 0.5 and abs(e_one * T_BASE - 2157.2) < 0.5,
          f"{e_half*T_BASE:.1f} ; {e_one*T_BASE:.1f} MeV")
    # correspondance avec la corde fermee de Nambu-Goto : M^2 = 4 pi sigma (N - (D-2)/12), N = N_gauche + N_droite
    D = 4
    a0 = (D - 2) / 12.0
    def ng_mass(N): return sqrt(4 * pi * (N - a0))
    kappa_first = (2 - a0) / 2
    m_first = ng_mass(2)
    print("    Cette boucle est la corde fermee de Nambu-Goto dans une autre ecriture : le carre du minimum vaut 8 pi kappa, celui de la")
    print(f"    corde 4 pi (N - 1/6) a quatre dimensions, donc 2 kappa = N - 1/6. Le premier niveau, N = 2, correspond a kappa = {kappa_first:.4f}")
    print(f"    et vaut {m_first:.3f}. Le niveau N = 0 a un carre negatif : la corde fermee nue n'a pas d'etat stable le plus bas.")
    check("C. la boucle est la corde fermee de Nambu-Goto : 2 kappa = N - 1/6, premier niveau a 4,80",
          abs(loop_energy(kappa_first) - m_first) < 1e-12 and abs(m_first - 4.800) < 0.001 and 4 * pi * (0 - a0) < 0, f"kappa = {kappa_first:.4f} ; {m_first:.3f}")
    d_half = e_half / LAT["0++"][0] - 1
    d_first_2 = m_first / LAT["2++"][0] - 1
    d_first_ps = m_first / r_ps - 1
    d_first_0 = m_first / LAT["0++"][0] - 1
    print(f"    Compare etat pour etat au reseau. Le demi-quantum : {e_half:.3f} contre {LAT['0++'][0]:.3f} pour la boule la plus legere, {100*d_half:+.1f} %.")
    print(f"    Le premier niveau de la corde, qui porte a la fois un spin 2 et deux spins 0 : {m_first:.3f} contre {LAT['2++'][0]:.3f} ({100*d_first_2:+.1f} %) pour")
    print(f"    le spin 2, {r_ps:.3f} ({100*d_first_ps:+.1f} %) pour le 0-+, et {LAT['0++'][0]:.3f} ({100*d_first_0:+.0f} %) pour la plus legere, qu'il ne decrit pas.")
    print("    La boucle n'a ni spin ni parite : son etat le plus bas se compare a la boule la plus legere, pas au X(2370), qui est le")
    print("    troisieme etat du reseau. Mettre 2157 MeV en face de 2359 compare deux etats differents.")
    # compte des essais
    delta = abs(d_half)
    window = log((1 + delta) / (1 - delta))
    span = log(4.0)                                  # kappa de 1/4 a 4, soit un facteur 4 sur l'energie
    p_one_light = window / span
    p_two_light = 1 - (1 - p_one_light) ** 2
    p_one_any = len(LAT) * window / span
    p_two_any = 1 - (1 - p_one_any) ** 2
    print(f"    Compte des essais. Le quantum de la boucle n'est pas derive : pour kappa entre 1/4 et 4, tomber a {100*delta:.1f} % de la boule la")
    print(f"    plus legere arrive {100*p_one_light:.0f} fois sur cent pour un essai, {100*p_two_light:.0f} pour les deux valeurs du dossier ; a {100*delta:.1f} % de l'un des cinq")
    print(f"    etats listes, {100*p_one_any:.0f} et {100*p_two_any:.0f} fois sur cent.")
    r_star = sqrt(kappa_first * HBARC / (2 * pi * T_LATT[0] ** 2 / HBARC))
    print(f"    Taille : au premier niveau la boucle a un rayon de {r_star:.2f} fm, sous les 0,33 fm ou la corde effective commence a valoir (R133).")
    print("    -> l'accord a 4 % est celui d'une echelle : toute boucle de ce fil pese quelques fois la racine de la tension. Coincidence.\n")
    check("C. demi-quantum a moins de 5 % de la boule la plus legere ; premier niveau a 2 % du spin 2 et 9 % sous le 0-+",
          abs(d_half) < 0.05 and abs(d_first_2) < 0.025 and -0.10 < d_first_ps < -0.08, f"{100*d_half:+.1f} % ; {100*d_first_2:+.1f} % ; {100*d_first_ps:+.1f} %")
    check("C. compte des essais : entre une chance sur neuf et une sur deux pour les deux valeurs du dossier, donc sans portee",
          0.10 < p_two_light < 0.13 and 0.45 < p_two_any < 0.55, f"{100*p_two_light:.0f} % ; {100*p_two_any:.0f} %")
    check("C. la boucle du premier niveau est plus petite que la longueur de validite de la corde effective",
          r_star < 0.33, f"{r_star:.3f} fm")

    # D
    print("D. La pente de la trajectoire")
    print("    Une corde ouverte qui tourne : spin = masse au carre / (2 pi sigma). Fermee, elle compte deux brins : / (4 pi sigma).")
    m2, e2 = LAT["2++"]; m4, e4 = LAT["4++"]
    dm2 = m4 ** 2 - m2 ** 2
    ratio = (2.0 / dm2) * (2 * pi)
    e_ratio = ratio * sqrt((2 * m4 * e4) ** 2 + (2 * m2 * e2) ** 2) / dm2
    pomeron = 0.25 / 0.884
    print(f"    Reseau sans quarks, du spin 2 au spin 4 : la pente vaut {ratio:.2f} +- {e_ratio:.2f} fois celle d'une corde ouverte de meme tension.")
    print(f"    Corde fermee libre : 0,50. Ajustement publie sur le reseau (hep-ph/0409183) : 0,28. Diffusion mesuree a haute energie : {pomeron:.2f}.")
    print("    -> la pente est nettement plus faible que celle des mesons, comme pour une corde fermee ; la valeur exacte 1/2 n'est pas atteinte.\n")
    check("D. pente du reseau entre 0,28 et 0,50 fois la pente ouverte, a plus de 20 ecarts types de 1",
          0.28 < ratio < 0.50 and (1 - ratio) / e_ratio > 20, f"{ratio:.3f} +- {e_ratio:.3f}")

    # E
    print("E. Est-ce une corde dipolaire ?")
    print("    Dans le dictionnaire du dossier (R127), le dipole est la corde ouverte : une charge a chaque bout, opposees.")
    print("    Dans l'ecriture en chaine (R131), le fil est une file de petits dipoles mis tete contre queue : la charge de tete")
    print("    de l'un annule la charge de queue du suivant, et il ne reste que les deux charges des bouts.")
    M, q, R = 12, 1.0, 1.0
    pts = [(R * cos(2 * pi * k / M), R * sin(2 * pi * k / M)) for k in range(M)]
    def moment(links):
        return hypot(sum(q * (pts[(k + 1) % M][0] - pts[k][0]) for k in links), sum(q * (pts[(k + 1) % M][1] - pts[k][1]) for k in links))
    p_closed = moment(range(M))                      # douze maillons en anneau ferme
    p_open = moment(range(M - 1))                    # le meme anneau, un maillon retire : deux bouts libres
    gap = hypot(pts[M - 1][0] - pts[0][0], pts[M - 1][1] - pts[0][1])
    print(f"    Douze maillons en anneau. Ouvert, avec un maillon en moins : le moment d'ensemble vaut la charge fois l'ecart entre les deux")
    print(f"    bouts libres, {p_open:.3f} pour un ecart de {gap:.3f}. Referme : la somme des moments des maillons vaut {p_closed:.1e}, zero.")
    print("    Une boule de glu est donc une chaine de dipoles refermee : les dipoles y sont, tete contre queue, mais l'objet entier n'a")
    print("    ni bout libre, ni pole, ni moment. C'est ce qui reste du fil quand ses deux poles se sont rejoints et annules.")
    print("    Ce fil est celui qui tient les quarks, deja retenu au dossier (R133) ; la chaine de dipoles est l'ecriture de 1977 (R131),")
    print("    et la version fermee du fil est de la physique publiee depuis 1985. Rien de propre au dossier. Ce que les mesures ont")
    print("    exclu reste exclu : la maille, le repere, l'electron etendu.\n")
    check("E. chaine ouverte : moment egal a la charge fois l'ecart entre les bouts ; chaine fermee : moment nul",
          abs(p_open - q * gap) < 1e-12 and p_closed < 1e-12, f"{p_open:.3f} ; {p_closed:.1e}")

    # F
    print("F. L'etat de la preuve")
    soutiens = ["2608.03362", "2608.29775", "2608.23428", "2610.00484", "2611.36507", "2612.14556"]
    contestations = ["2609.01342", "2609.37653", "2609.05908", "2608.22394", "2610.11937", "2611.24372", "2611.40963"]
    print("    Recherche du 19 decembre 2026 dans les resumes d'arXiv, expression « X(2370) », depuis 2024 : 32 resultats.")
    print(f"    Depuis l'annonce de juillet : {len(soutiens)} prepublications soutiennent la lecture ou la trouvent compatible, {len(contestations)} la contestent ou")
    print("    proposent autre chose : une molecule de deux baryons, un effet de seuil, un hybride, une part importante de quarks legers,")
    print("    ou un signal qui n'a rien d'exceptionnel. Un calcul sur reseau avec quarks etranges (arXiv:2612.14556) trouve un etat")
    print("    domine par la glu vers 2,6 GeV, et se dit lui-meme une preuve de principe.")
    print("    La revue de septembre (arXiv:2609.16790) : le meilleur candidat a ce jour, mais l'accord de masse ne discrimine pas.")
    print("    -> preuve forte selon ses auteurs, debat ouvert, pas une decouverte etablie.\n")
    check("F. au moins cinq prepublications de chaque cote depuis juillet 2026 : le debat est ouvert",
          len(soutiens) >= 5 and len(contestations) >= 5 and not set(soutiens) & set(contestations), f"{len(soutiens)} ; {len(contestations)}")

    print("Verdict : une boule de glu est la corde des hadrons refermee, c'est-a-dire une chaine de dipoles sans bout libre : ni pole ni")
    print("moment d'ensemble. La boucle du dossier est cette corde fermee ; son accord a 4 % avec la boule la plus legere du reseau est une")
    print("coincidence d'echelle, et elle ne dit rien du X(2370). La masse du X(2370) ne tranche pas entre les deux tensions du dossier.")
    print("Aucun nombre propre au dossier, aucun critere ne bouge, pas de decouverte.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r_ for r_ in RESULTS if r_[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
