#!/usr/bin/env python3
"""R147 -- La masse et le spin comme organisation de l'energie : energie et vide suffisent-ils ?

Hypothese examinee (19 decembre 2026) : la masse, le spin et le reste seraient l'organisation de l'energie,
c'est-a-dire la facon dont elle est placee dans l'espace ; il ne resterait alors que deux elements de base, l'energie
et le vide. Ce script confronte l'enonce a ce qui est mesure et a ce que le dossier a deja etabli.

  A. Ou c'est vrai et mesure : la masse du proton est presque toute de l'energie organisee.
  B. Ou c'est vrai et mesure : chez les mesons, la masse et le spin sont deux faces de la meme organisation.
  C. Ou cela casse : un paquet d'energie immobile ne tient pas seul.
  D. Ou cela casse : l'electron.
  E. Ce qui manque a l'energie et au vide : un porteur et une etiquette.
  Verdict : CONDITIONNEL. Vrai et mesure pour la masse et le spin des hadrons. Faux pour l'electron, qui n'est pas un
  arrangement d'energie dans l'espace ordinaire. Il manque deux choses a l'enonce : ce qui porte l'energie, et ce qui
  distingue deux grains de meme energie. C'est le programme de la theorie des cordes, ou le porteur est la corde.

De memoire, a verifier a la source : masses des quarks u et d (2,16 et 4,70 MeV), terme sigma du nucleon (40 a 60 MeV).
Les masses des mesons sont celles lues a la source en R137.
"""
from math import sqrt
import ds_pdg2026_update as up

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

HBARC = 197.3269804          # MeV fm
ME = 0.51099895              # MeV
MP = 938.27208816            # MeV

def family(name):
    """Cherche dans le script de R137 la famille demandee : liste de (spin, masse en GeV)."""
    for v in vars(up).values():
        if isinstance(v, dict) and name in v:
            item = v[name]
            if isinstance(item, tuple) and isinstance(item[0], list): return item[0]
    raise KeyError(name)

def linfit(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys)); syy = sum((y - my) ** 2 for y in ys)
    b = sxy / sxx
    return b, my - b * mx, sxy / sqrt(sxx * syy)

def main():
    print("R147 -- la masse et le spin comme organisation de l'energie : energie et vide suffisent-ils ?\n")

    # A
    print("A. La masse du proton")
    mu, md = 2.16, 4.70
    valence = 2 * mu + md
    sig_lo, sig_hi = 40.0, 60.0
    print(f"    Ses trois quarks pesent {valence:.1f} MeV en tout, sur {MP:.0f} : {100*valence/MP:.1f} %. En comptant aussi les paires de quarks qui")
    print(f"    apparaissent et disparaissent, 40 a 60 MeV : {100*sig_lo/MP:.0f} a {100*sig_hi/MP:.0f} %.")
    print(f"    -> plus de {100*(1-sig_hi/MP):.0f} % de la masse du proton n'est la masse d'aucun grain : c'est l'energie du mouvement des quarks et de ce")
    print("       qui les lie. Pour la matiere ordinaire, la masse est bien de l'energie organisee.\n")
    check("A. proton : masse des trois quarks sous 1,5 % ; avec les paires, sous 7 % ; plus de 93 % d'energie organisee",
          valence / MP < 0.015 and sig_hi / MP < 0.07 and 1 - sig_hi / MP > 0.93, f"{100*valence/MP:.2f} % ; {100*sig_hi/MP:.1f} % ; {100*(1-sig_hi/MP):.1f} %")

    # B
    print("B. La masse et le spin des mesons")
    fam = family("rho/a")
    js = [j for j, m in fam]; m2 = [m * m for j, m in fam]
    slope, icpt, r = linfit(js, m2)
    print("    Famille du rho, masses lues a la source (R137) : " + " ; ".join(f"spin {j} : {1e3*m:.0f} MeV" for j, m in fam))
    print(f"    Le carre de la masse monte en ligne droite avec le spin : {slope:.3f} GeV2 par unite de spin, correlation {r:.4f}.")
    print(f"    Pente inverse {1/slope:.3f} GeV^-2, pour 0,886 dans l'ajustement complet de R137.")
    print("    -> faire tourner la corde plus vite lui donne a la fois plus de spin et plus de masse : ce sont deux faces de la meme")
    print("       organisation de son energie. C'est la part de l'enonce qui est mesuree.\n")
    check("B. mesons : six etats, correlation au-dessus de 0,995, pente inverse entre 0,80 et 0,95 GeV^-2",
          len(fam) == 6 and r > 0.995 and 0.80 < 1 / slope < 0.95, f"{slope:.3f} GeV2 par spin ; r = {r:.4f} ; {1/slope:.3f} GeV^-2")

    # C
    print("C. Un paquet d'energie immobile ne tient pas seul")
    print("    Un champ simple range en paquet a deux energies : celle de ses pentes, I2, et celle de sa hauteur, I0. Si l'on change la")
    print("    taille du paquet d'un facteur L, l'energie devient I2 L^(d-2) + I0 L^d en dimension d.")
    def energy(L, d, i2=1.0, i0=1.0): return i2 * L ** (d - 2) + i0 * L ** d
    mono3 = all(energy(0.1 * k, 3) < energy(0.1 * (k + 1), 3) for k in range(1, 60))
    e1 = [energy(0.05 * k, 1) for k in range(1, 80)]; kmin = e1.index(min(e1)); l1 = 0.05 * (kmin + 1)
    print(f"    A trois dimensions elle baisse toujours quand le paquet retrecit : il s'effondre sur lui-meme (Derrick, 1964).")
    print(f"    A une dimension elle a un creux, vers L = {l1:.2f} : le paquet tient. Dans l'espace a trois dimensions un grumeau d'energie ne garde")
    print("    donc pas sa taille, sauf si une regle de plus le tient : une charge, un noeud, une tension. Le dossier l'avait rencontre en R122.\n")
    check("C. paquet : energie monotone a trois dimensions, donc aucun equilibre ; un minimum a une dimension, pour L = 1 a 0,05 pres",
          mono3 and abs(l1 - 1.0) <= 0.05 and 0 < kmin < len(e1) - 1, f"monotone : {mono3} ; minimum a L = {l1:.2f}")

    # D
    print("D. L'electron")
    lam = HBARC / ME
    size = 1e-3
    print(f"    Pour porter son aimantation par de l'energie qui tourne, il lui faudrait un rayon d'au moins {lam:.0f} fm (R102). Les mesures")
    print(f"    le voient plus petit que {size:.0e} fm : {lam/size:.1e} fois trop petit (R100 a R103).")
    print("    Et il lui faut deux tours pour revenir a lui-meme (R145). Tout arrangement d'energie dans l'espace ordinaire y revient en un seul.")
    print("    -> l'electron n'est pas une facon de placer de l'energie dans l'espace. Sa masse est un nombre mesure, pas une organisation connue.\n")
    check("D. electron : rayon requis 386 fm contre moins de 1e-3 fm mesure, soit plus de 3e5 fois", abs(lam - 386.16) < 0.01 and lam / size > 3e5, f"{lam:.1f} fm ; {lam/size:.1e}")

    # E
    print("E. Ce qui manque a l'energie et au vide")
    print("    1. Un porteur. L'energie n'a pas de forme par elle-meme : il faut dire de quoi elle est l'energie. Dans la theorie des cordes")
    print("       c'est la corde, et la masse, le spin et la charge sont ses facons de vibrer : l'enonce, avec un porteur.")
    print("    2. Une etiquette. L'electron et son antiparticule ont la meme masse, le meme spin, la meme energie rangee de la meme facon,")
    print("       et des charges opposees. La CD d'origine faisait de la charge un sens d'enroulement ; l'erratum l'a retire (E1).")
    print("    3. Des regles. Ce qui tient un paquet d'energie n'est ni l'energie ni le vide : c'est la loi qui les lie (C).\n")

    print("Verdict : pour les hadrons l'enonce est vrai et mesure, la masse et le spin y sont de l'energie organisee. Pour l'electron il est")
    print("faux. L'energie et le vide ne suffisent pas : il faut ce qui porte l'energie, ce qui distingue deux grains, et la regle qui les")
    print("tient. Avec la corde pour porteur, c'est le programme de la theorie des cordes, que le dossier a deja parcouru.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r_ for r_ in RESULTS if r_[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
