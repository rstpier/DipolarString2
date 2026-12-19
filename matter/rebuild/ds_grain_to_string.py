#!/usr/bin/env python3
"""R146 -- Un grain qui file devient-il une corde ?

Enonce examine (17 decembre 2026), sachant que la relativite interdit un grain de taille fixe dans le vide, pas une
corde : l'element de base serait un grain, et ce grain, quand il file, deviendrait une corde. Deux sens possibles sont
calcules : un grain seul qui va vite ; des grains mis en file.

  A. Un grain seul qui file. La relativite le raccourcit dans le sens du mouvement : il s'aplatit, il ne s'etire pas.
  B. Des grains en file. C'est la chaine de maillons de R131 : elle devient la corde quand les grains sont nombreux.
  C. Ce que la vitesse y fait : le nombre de grains d'une corde grandit avec sa vitesse.
  D. Ce qu'un grain seul n'a pas : les notes d'une corde.
  E. Ou l'enonce est vrai.
  Verdict : EXCLU pour un grain seul, qui devient une galette et non un fil. IDENTITE avec R131 et R132 pour des
  grains en file : une corde vue a tres grande vitesse est exactement une file de grains sans taille, d'autant plus
  nombreux qu'elle va vite. Deja au dossier ; aucun nombre nouveau, rien de neuf a mesurer.

De memoire, a verifier a la source : l'energie d'un proton du LHC, 6,8 TeV ; les references de la partie E.
"""
from math import sqrt, cos, sin, pi

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

MP = 0.93827208816           # GeV
RP = 0.8409                  # fm, rayon de charge du proton

def gamma(beta): return 1 / sqrt(1 - beta * beta)
def freq(n, M): return 2 * sin(n * pi / (2 * M))          # frequences d'une chaine de M grains, en unites T0 / m (R131)
def split(M): return 1 - cos(pi / (2 * M))                # ecart entre deux niveaux qui doivent coincider (R131)

def main():
    print("R146 -- un grain qui file devient-il une corde ?\n")

    # A
    print("A. Un grain seul qui file")
    rows = []
    for beta in (0.6, 0.9, 0.99, 0.999999):
        g = gamma(beta); rows.append((beta, g, 1 / g))
        print(f"    a {beta} c : sa longueur dans le sens du mouvement est multipliee par {1/g:.6f} ; sa largeur ne change pas")
    e_lhc = 6800.0
    g_lhc = e_lhc / MP
    thick = 2 * RP / g_lhc
    print(f"    Proton du LHC, {e_lhc:.0f} GeV : facteur {g_lhc:.0f}. Large de {2*RP:.2f} fm, epais de {thick:.1e} fm : une galette {g_lhc:.0f} fois plus")
    print("    large qu'epaisse. Le mouvement raccourcit toujours, il n'allonge jamais : un grain qui file devient une galette, pas un fil.")
    print("    Ce qui s'allonge, c'est son trajet, pas lui.\n")
    check("A. grain seul : la longueur dans le sens du mouvement est toujours raccourcie ; proton du LHC, facteur entre 7200 et 7300, epaisseur sous 3e-4 fm",
          all(r[2] < 1 for r in rows) and abs(rows[0][2] - 0.8) < 1e-12 and 7200 < g_lhc < 7300 and thick < 3e-4,
          f"0,6 c : {rows[0][2]:.3f} ; LHC : facteur {g_lhc:.0f}, epaisseur {thick:.1e} fm")

    # B
    print("B. Des grains en file")
    print("    Une file de M grains lies par des ressorts vibre a des frequences proportionnelles a sin(n pi / 2M). Pour la corde, deux")
    print("    niveaux doivent tomber exactement ensemble ; avec M grains ils s'ecartent de 1 - cos(pi / 2M) :")
    table = {}
    for M in (5, 50, 5000):
        table[M] = split(M)
        print(f"      {M:6d} grains : ecart {table[M]:.2e}, soit {table[M]*M*M:.4f} / M2")
    lim = pi * pi / 8
    print(f"    L'ecart tombe comme {lim:.4f} / M2 : la file de grains devient la corde quand les grains sont nombreux. C'est R131 et R132.\n")
    check("B. file de grains : ecart 4,9 % pour 5 grains ; M2 fois l'ecart tend vers pi2 / 8",
          abs(table[5] - 0.0489) < 5e-4 and abs(table[5000] * 5000 ** 2 / lim - 1) < 1e-6, f"{100*table[5]:.1f} % ; {table[5000]*5000**2:.5f} pour {lim:.5f}")

    # C
    print("C. Ce que la vitesse y fait")
    print("    Dans la description de la corde ou le temps est compte le long d'un rayon de lumiere, chaque grain porte la meme part")
    print("    d'elan. Le nombre de grains est donc proportionnel a l'elan de la corde : plus elle va vite, plus elle en compte.")
    boost = g_lhc * (1 + sqrt(1 - 1 / g_lhc ** 2))
    m0 = 5
    m_lhc = m0 * boost
    print(f"    Proton du LHC : {boost:.0f} fois plus de grains qu'au repos (les « 14 500 » de R131). Avec {m0} grains au repos, {m_lhc:.0f} au LHC :")
    print(f"    l'ecart passe de {split(m0):.1e} a {split(m_lhc):.1e}, divise par {split(m0)/split(m_lhc):.1e}.")
    print("    -> a la limite de la vitesse de la lumiere, la file de grains est exactement la corde. C'est le sens ou l'enonce est juste.")
    print("    Mais la physique ne doit pas dependre de la vitesse de celui qui regarde : l'ecart au repos, lui, reste. Les mesures")
    m_need = sqrt(lim / 1e-29)
    print(f"    d'isotropie le veulent sous 1e-29 : il faut plus de {m_need:.0e} grains au repos (R131). Le grain doit etre infiniment fin.\n")
    check("C. vitesse : 14 400 a 14 600 fois plus de grains au LHC ; ecart divise par le carre de ce facteur ; plus de 1e14 grains au repos pour l'isotropie",
          14400 < boost < 14600 and abs(split(m0) / split(m_lhc) / boost ** 2 - 1) < 0.05 and m_need > 1e14,
          f"{boost:.0f} ; divise par {split(m0)/split(m_lhc):.2e} pour {boost**2:.2e} ; {m_need:.1e} grains")

    # D
    print("D. Ce qu'un grain seul n'a pas")
    notes = {M: M - 1 for M in (1, 2, 5, 100)}
    print("    Une corde a des notes : les mesons d'une meme famille montent en spin de 1 a 6 (R136 a R138). Une file de M grains a M - 1")
    print("    notes par direction : " + " ; ".join(f"{M} grain{'s' if M > 1 else ''} : {n}" for M, n in notes.items()) + ".")
    print("    Un grain seul n'en a aucune, a quelque vitesse que ce soit. Il en faut deux pour une premiere note, et c'est cette note,")
    print("    jouee une fois, deux fois, trois fois, qui fait monter le spin.")
    transverse = 10 - 2
    print(f"    Et les grains ne vivent pas dans nos trois dimensions : chacun a {transverse} positions, deux visibles et six cachees ; la troisieme")
    print("    dimension visible est portee par leur nombre (R131).\n")
    check("D. notes : aucune pour un grain seul, une pour deux grains, M - 1 pour M grains ; huit positions par grain",
          notes[1] == 0 and notes[2] == 1 and notes[100] == 99 and transverse == 8, f"{notes[1]} ; {notes[2]} ; {notes[100]} ; {transverse}")

    # E
    print("E. Ou l'enonce est vrai")
    print("    1. Des grains en file font une corde : la chaine de maillons, adoptee le 22 novembre (R131 ; Giles et Thorn, 1977).")
    print("    2. Une corde vue a la limite de la vitesse de la lumiere est une file de grains sans taille, exactement (C).")
    print("    3. La theorie des cordes a une ecriture ou tout est fait de grains ponctuels vus a cette limite, d'ou sortent cordes et")
    print("       membranes (Banks, Fischler, Shenker et Susskind, 1997). C'est la meme theorie a dix ou onze dimensions, dans un autre langage.")
    print("    4. Le fait mesure le plus proche va dans l'autre sens : un proton lance a grande vitesse se montre fait de grains ponctuels")
    print("       (Feynman, 1969 ; mesures de Stanford, 1968).\n")

    print("Verdict : un grain seul qui file ne devient pas une corde : il s'aplatit et n'a aucune note. Des grains en file en deviennent une,")
    print("et exactement a la limite de la vitesse de la lumiere : c'est la chaine de maillons deja au dossier, qui demande des grains sans")
    print("taille. Aucun nombre nouveau, rien de neuf a mesurer.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
