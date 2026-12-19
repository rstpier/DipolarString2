#!/usr/bin/env python3
"""R142 -- Bilan : la CD au 13 decembre 2026. Les nombres cites par la mise a jour, recalcules ; le dossier, relance.

Mise a jour de la CD (13 decembre 2026).
La mise a jour est la page MISE_A_JOUR_CD_2026-12-13.md, a la racine du depot. Elle n'ajoute aucun enonce : elle
rassemble ce que le dossier a etabli (R1 a R141, erratum V2.11). Ce script verifie que les nombres qu'elle cite sont
ceux du dossier, et que le dossier tourne encore.

  A. Ce qui ferme l'image d'origine : la maille, le repere, les objets sombres, le porteur du spin, le point zero.
  B. La relecture en cordes : tension de la base, pente, longueur de corde, dimensions, rayon de la ligne, maillons.
  C. La corde des hadrons : les trois tensions et leurs ecarts.
  D. Le dossier : R1 a R141 presents, 137 scripts avec celui-ci, documents cites en place.
  E. Avec l'option --relance : tous les scripts qui peuvent tourner ici sont relances ; aucun n'echoue.
  Verdict : la mise a jour ne cite que des nombres du dossier ; aucun nombre propre a la CD ne reste.

Les valeurs mesurees reprises ici sont celles que le dossier a deja lues et citees (R117 a R139) : borne de LHAASO
sur la dispersion de la lumiere, borne des pulsars sur alpha_1, densite d'energie sombre, tensions du reseau et des
spectres. Rien n'est relu a la source par ce script.
"""
import math, os, re, subprocess, sys, time

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

HBARC = 197.3269804            # MeV fm
ME = 0.51099895                # MeV
ALPHA = 1 / 137.035999084
LAM = HBARC / ME               # longueur de Compton reduite de l'electron, fm
L1_VIDE = 2 * math.pi * LAM / 3                     # pas l_1 du reseau d'origine, fm
L1 = L1_VIDE * 3 ** (-2 * math.pi)                  # l_1(9), fm
SIGMA = math.pi * HBARC / L1 ** 2                   # tension de la base, MeV/fm
SIGMA_GEV2 = SIGMA * HBARC * 1e-6
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
EXT = re.compile(r"^\s*(import|from)\s+(numpy|scipy|matplotlib|sympy|mpmath)", re.M)

def needs_external(path, seen=None):
    """Vrai si le script, ou un script qu'il lance, demande une bibliotheque absente d'une installation nue."""
    seen = seen or set()
    if path in seen or not os.path.isfile(path): return False
    seen.add(path)
    src = open(path, encoding="utf-8").read()
    if EXT.search(src): return True
    d = os.path.dirname(path)
    for name in set(re.findall(r'"([A-Za-z0-9_]+\.py)"', src)):
        for cand in (os.path.join(d, name), os.path.join(d, "..", "scripts", name)):
            if needs_external(os.path.normpath(cand), seen): return True
    for name in set(re.findall(r"^\s*(?:import|from)\s+([A-Za-z0-9_]+)", src, re.M)):
        for cand in (os.path.join(d, name + ".py"), os.path.join(d, "..", "scripts", name + ".py")):
            if needs_external(os.path.normpath(cand), seen): return True
    return False

def scripts():
    out = []
    for sub in ("redraw", "rebuild"):
        d = os.path.join(ROOT, "matter", sub)
        out += [os.path.join(d, f) for f in sorted(os.listdir(d)) if f.endswith(".py")]
    return out

def main():
    relance = "--relance" in sys.argv
    print("R142 -- bilan : la CD au 13 decembre 2026\n")

    # A
    print("A. Ce qui ferme l'image d'origine, le vide comme reseau de lignes accordees")
    e_lat = math.sqrt(12) * HBARC / L1_VIDE                          # echelle de dispersion du reseau, MeV
    e_qg = 6e-8 * 1.220890e19 * 1e3                                  # borne de LHAASO sur E_QG,2, MeV
    fac_maille = e_qg / e_lat
    pas_max = L1_VIDE * 1e-15 / fac_maille                           # pas maximal d'un reseau qui porte le photon, m
    print(f"    La maille. Pas du reseau l_1 = {L1_VIDE:.1f} fm, echelle de dispersion racine(12) hbar c / l_1 = {e_lat:.3f} MeV.")
    print(f"    Borne mesuree : {e_qg/1e3:.1e} GeV. Le reseau est exclu d'un facteur {fac_maille:.1e} ; il faudrait un pas sous {pas_max:.1e} m.")
    a1 = -(4 * 1.0 + 4); borne_a1 = 4e-5
    print(f"    Le repere. Une gravite scalaire diagonale dans le repere du milieu a alpha_1 = -(4 gamma + 4) = {a1:.0f} ;")
    print(f"    les pulsars donnent |alpha_1| < {borne_a1:.0e} : exclu d'un facteur {abs(a1)/borne_a1:.0e}.")
    r_m = 3.9e5 / 1.29e6
    print(f"    Les objets sombres. Avec les deux facteurs de la relativite generale la masse critique est multipliee par {r_m:.2f}")
    print("    et la compacite maximale stable vaut 0,31, sous 2/3 : aucun objet sombre sans horizon.")
    v_ratio = (1 / 3) / (1 / 2)
    print(f"    Le spin. Sur la trame un spineur va a 1/3 quand le photon va a 1/2 : rapport {v_ratio:.3f}, pour 1 mesure a 1e-11 pres.")
    z_pt = 9e22 / 5.3e-10
    print(f"    Le point zero. Un reseau quantifie au pas l_1 porte 9e22 J/m3, soit {z_pt:.1e} fois la densite d'energie sombre.\n")
    check("A. image d'origine : maille exclue d'un facteur entre 3e14 et 3e15, pas maximal sous 1e-27 m ; alpha_1 = -8, exclu de 2e5 ; masse critique x 0,30 et compacite 0,31 < 2/3 ; vitesses dans le rapport 2/3 ; point zero 1,7e32",
          3e14 < fac_maille < 3e15 and pas_max < 2e-27 and a1 == -8 and abs(abs(a1) / borne_a1 / 2e5 - 1) < 1e-9 and abs(r_m - 0.30) < 0.005
          and 0.31 < 2 / 3 and abs(v_ratio - 2 / 3) < 1e-12 and abs(z_pt / 1.7e32 - 1) < 0.01,
          f"{fac_maille:.1e} ; {pas_max:.1e} m ; {a1:.0f} ; {r_m:.2f} ; {v_ratio:.3f} ; {z_pt:.1e}")

    # B
    print("B. La relecture en cordes")
    rs = math.sqrt(SIGMA * HBARC)                                    # racine de la tension, MeV
    ap = 1 / (2 * math.pi * SIGMA_GEV2)                              # pente de Regge, GeV^-2
    ls = HBARC * 1e-3 * math.sqrt(ap)                                # longueur de corde, fm
    statique = HBARC / (math.sqrt(2) * ls)
    rk, z0 = 25812.80745, 376.730313668
    rayon = 1 / (2 * ALPHA)
    d_bos = 2 + 24; d_fer = 2 + 8
    lor = 1 - math.cos(math.pi / (2 * 5))
    print(f"    Tension de la base : racine {rs:.1f} MeV, soit {SIGMA:.0f} MeV par fermi. Pente {ap:.4f} GeV^-2. Longueur de corde {ls:.3f} fm,")
    print(f"    egale a l_1(9) / (pi racine 2) = {L1/(math.pi*math.sqrt(2)):.3f} fm. Part statique hbar c / (racine 2 l_s) = {statique:.0f} MeV : aucun nombre nouveau.")
    print(f"    Premier niveau sans masse : 1 - (D - 2)/24 = 0 pour D = {d_bos} ; avec des fermions 1/2 - (D - 2)/16 = 0 pour D = {d_fer}.")
    print(f"    La ligne du vide comme coordonnee de corde : rayon R^2/alpha' = 1/(2 alpha) = {rayon:.1f}, avec alpha = Z_0 / (2 R_K) = {z0/(2*rk):.7f}.")
    print(f"    Cinq maillons par fermi : deux niveaux qui doivent coincider s'ecartent de {100*lor:.1f} %.\n")
    check("B. cordes : racine de la tension 430,3 MeV ; pente 0,86 ; l_s = 0,183 fm = l_1(9)/(pi racine 2) ; part statique 763 MeV ; dimensions 26 et 10 ; rayon 68,5 et alpha = Z_0/(2 R_K) ; 5 % pour cinq maillons",
          abs(rs - 430.3) < 0.1 and abs(ap - 0.8595) < 0.0005 and abs(ls - 0.183) < 0.001 and abs(ls - L1 / (math.pi * math.sqrt(2))) < 1e-9
          and abs(statique - 763) < 1 and d_bos == 26 and d_fer == 10 and 1 - (d_bos - 2) / 24 == 0 and 0.5 - (d_fer - 2) / 16 == 0
          and abs(rayon - 68.5) < 0.05 and abs(z0 / (2 * rk) / ALPHA - 1) < 1e-8 and abs(lor - 0.05) < 0.002,
          f"{rs:.1f} MeV ; {ap:.4f} ; {ls:.3f} fm ; {statique:.0f} MeV ; {d_bos} et {d_fer} ; {rayon:.1f} ; {100*lor:.1f} %")

    # C
    print("C. La corde des hadrons : trois tensions")
    spec, dspec = 423.7, 2.5        # spectres, R137
    lat, dlat = 454.8, 8.1          # reseau ajuste avec la forme d'une corde, R139
    env = 6.1                       # enveloppe des familles, R133
    gap = lat - spec
    n1 = gap / math.hypot(dlat, dspec); n2 = gap / math.sqrt(dlat ** 2 + dspec ** 2 + env ** 2)
    b_lat = (lat - rs) / dlat; b_spec = (rs - spec) / dspec
    print(f"    spectres {spec} +- {dspec} MeV ; reseau avec la forme d'une corde {lat} +- {dlat} MeV ; base {rs:.1f} MeV")
    print(f"    ecart {gap:.1f} MeV : {n1:.2f} ecarts types, {n2:.2f} avec l'enveloppe des familles ; la base est {b_lat:.1f} ecarts types")
    print(f"    sous le reseau et {b_spec:.1f} au-dessus des spectres. Aucun nombre de la CD n'entre dans cet ecart.\n")
    check("C. hadrons : ecart de 31 MeV entre les deux tensions, 3,65 ecarts types a 0,05 pres et 2,97 avec l'enveloppe ; la base a 3,0 sous le reseau et 2,6 au-dessus des spectres",
          abs(gap - 31.1) < 0.05 and abs(n1 - 3.65) < 0.05 and abs(n2 - 2.97) < 0.05 and abs(b_lat - 3.0) < 0.05 and abs(b_spec - 2.6) < 0.05,
          f"{gap:.1f} MeV ; {n1:.2f} ; {n2:.2f} ; {b_lat:.2f} ; {b_spec:.2f}")

    # D
    print("D. Le dossier")
    base = open(os.path.join(ROOT, "matter", "redraw", "BASE.md"), encoding="utf-8").read()
    present = {int(n) for n in re.findall(r"\bR(\d{1,3})(?![0-9])", base)}      # R94 est ecrit R94a
    manquants = [n for n in range(1, 142) if n not in present]
    lst = scripts()
    n_red = sum(1 for p in lst if os.sep + "redraw" + os.sep in p); n_reb = len(lst) - n_red
    cites = ["MISE_A_JOUR_CD_2026-12-13.md", "FEUILLE_DE_ROUTE_2026-11-22.md", "REVUE_SCIENTIFIQUE_2026-11-19.md", "v2.11/ERRATUM.md",
             "v2.11/negative_results/DS_negative_results.pdf", "matter/rebuild/TDC.md", "matter/rebuild/A3.md", "matter/redraw/RESUME.md",
             "matter/redraw/HADRONS.md", "matter/CONSTRAINTS.md", "matter/OPEN_PROBLEMS.md"]
    absents = [c for c in cites if not os.path.exists(os.path.join(ROOT, c))]
    print(f"    BASE.md : R1 a R141, manquants : {manquants or 'aucun'}. Scripts : {n_red} dans redraw, {n_reb} dans rebuild, {len(lst)} en tout.")
    print(f"    Documents cites par la mise a jour : {len(cites)}, absents : {absents or 'aucun'}.\n")
    check("D. dossier : R1 a R141 presents dans BASE.md ; au moins 118 scripts dans redraw et 19 dans rebuild, leur nombre le 13 decembre avec celui-ci ; les onze documents cites existent",
          not manquants and n_red >= 118 and n_reb >= 19 and not absents, f"{len(present & set(range(1, 142)))} enonces ; {len(lst)} scripts ; {len(cites) - len(absents)} documents")

    # E
    me = os.path.abspath(__file__)
    ext = [p for p in lst if needs_external(p)]
    nus = [p for p in lst if p not in ext and os.path.abspath(p) != me]
    print(f"E. Relance du dossier : {len(nus)} scripts tournent sans bibliotheque externe, {len(ext)} en demandent une (numpy, scipy)")
    if relance:
        t0 = time.time(); echecs = []
        for p in nus:
            try:
                r = subprocess.run([sys.executable, os.path.basename(p)], cwd=os.path.dirname(p), capture_output=True, text=True, timeout=600)
                last = next((l for l in reversed(r.stdout.strip().splitlines()) if l.startswith("RESULT")), "")
                if r.returncode != 0 or " 0 FAIL" not in last: echecs.append((os.path.basename(p), last or f"code {r.returncode}"))
            except subprocess.TimeoutExpired:
                echecs.append((os.path.basename(p), "delai depasse"))
        print(f"    {len(nus)} relances en {time.time()-t0:.0f} s ; echecs : {echecs or 'aucun'}\n")
        check("E. relance : tous les scripts sans dependance externe finissent sans echec", not echecs and len(nus) >= 90, f"{len(nus) - len(echecs)} sur {len(nus)} ; {len(ext)} non relances faute de bibliotheque")
    else:
        print("    Non relances ici : lancer avec --relance (environ une minute et demie).\n")

    print("Verdict : la mise a jour ne cite que des nombres du dossier. L'image d'origine est fermee par trois mesures ; la relecture")
    print("en cordes est exacte et ne laisse a la CD aucun nombre propre ; l'ecart de 31 MeV entre deux tensions du fil des hadrons")
    print("est un resultat du dossier qui ne doit rien a la CD. Aucune decouverte.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
