#!/usr/bin/env python3
"""Equipe S1 -- etape 1 du complement VERSION 2 (section 5, section 14, precisions) : epreuves du code,
controles 1, 2, 5 (5a, 5b), temoin positif aux trois niveaux avec ses controles 3 et 4, relectures decalees,
quatre fronts aux vitesses de la grille, tirs de comparaison communs.

Version 2 : seconde fenetre du controle 5b [t_c + 10 ; t_c + 40], deux phases exigees ; colonne de translation
omise sur le seuil 1e-9 de la derivee de h_s ; relectures decalees a fenetres nominales, lecture toleree comprise ;
drapeau de stabilite garde pour chaque tir.

Aucun tir avec sonde sur la ligne non lineaire a echelon. Ecrit etape1_resultats.json et etape1_sortie.txt.
Usage : python3 etape1.py            (tout, un seul processus)
"""
import cmath
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(os.path.dirname(ICI))
sys.path.insert(0, ICI)
import sim
import lecture as le
import mesures as me

SORTIE = []
COUT = []          # (nom, pas, nombre de pas, secondes)
STAB = []          # (nom, stable, hors_domaine, c_max) pour CHAQUE tir


def dit(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    SORTIE.append(s)


def tir(cfg, nom=""):
    t = time.time()
    o = sim.tir(cfg)
    COUT.append((nom, cfg["dt"], int(round(cfg["t_fin"] / cfg["dt"])), time.time() - t))
    STAB.append((nom, bool(o["stable"]), bool(o["hors_domaine"]), float(o["c_max"]), float(cfg["dt"])))
    return o


def stabilite_depuis(i0):
    """Drapeau de stabilite de TOUS les tirs faits depuis l'indice i0 de STAB (et non du dernier seulement)."""
    lot = STAB[i0:]
    return dict(tirs=len(lot), tous_stables=bool(all(x[1] for x in lot)), hors_domaine=int(sum(x[2] for x in lot)),
                plus_grand_c_max_dt=float(max((x[3] * x[4] for x in lot), default=0.0)))


def propre(x):
    if isinstance(x, dict):
        return {str(k): propre(v) for k, v in x.items() if k not in ("raies", "p", "M", "g", "residu")}
    if isinstance(x, (list, tuple)):
        return [propre(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, complex):
        return [x.real, x.imag]
    return x


# =================================================================== epreuves du code
def epreuve_pertes():
    d = json.load(open(os.path.join(RACINE, "theorie", "T5_modele_de_pertes", "pertes.json")))["exemple_de_controle"]
    c = sim.constantes(1, 4 / 9)
    pc = sim.pertes_coef("racine", 100, c["Omega_s"])
    co = sim.coef_pas(1 / 6, pc["R0"], pc["Rj"])
    e = d["entree"]
    Ip, mp = sim.pas_bobines(np.array(e["I"]), np.array(e["memoire_par_section"]), np.array(e["dV"]), co)
    ec = dict(I=float(np.abs(Ip - np.array(d["sortie"]["I"])).max()),
              memoire=float(np.abs(mp - np.array(d["sortie"]["memoire_par_section"])).max()),
              cI=abs(co["cI"] - d["coefficients"]["cI"]), cV=abs(co["cV"] - d["coefficients"]["cV"]),
              beta=abs(co["beta"] - d["coefficients"]["beta"]),
              cJ=float(np.abs(co["cJ"] - np.array(d["coefficients"]["cJ"])).max()),
              e=float(np.abs(co["e"] - np.array(d["coefficients"]["e"])).max()),
              f=float(np.abs(co["f"] - np.array(d["coefficients"]["f"])).max()))
    md = d["mode_du_schema"]
    w, _ = sim.Milieu(md["C"], 1 / 6, pc["R0"], pc["Rj"]).omega_de_k(md["k"])
    ec["mode_w_reel"] = abs(w.real - md["w_reel"])
    ec["mode_w_imaginaire"] = abs(w.imag - md["w_imaginaire"])
    ec["mode_Q"] = abs(w.real / (2 * w.imag) - md["Q"])
    A200 = sim.pertes_coef("racine", 200, c["Omega_s"])["A"]
    pire = max(v for k, v in ec.items() if k != "mode_Q")
    res = dict(ecarts=ec, plus_grand_ecart=pire, seuil=1e-9, tenu=bool(pire <= 1e-9), A_m1_r49_Qb200=A200,
               note="les nombres de pertes.json sont donnes a 10 chiffres : l'ecart est borne par leur arrondi")
    dit(f"Epreuve pertes.json : plus grand ecart {pire:.2e} (sortie I {ec['I']:.2e}, memoires {ec['memoire']:.2e}) ; "
        f"seuil 1e-9 ; {'tenu' if res['tenu'] else 'NON TENU'} ; A(m=1, 4/9, Qb=200) = {A200:.6f} (complement : 0,007969)")
    return res


def epreuve_valeurs_propres():
    """Valeurs propres d'un pas (anneau de 16 cellules, pas_bobines de sim.py) contre la relation 3.5."""
    c = sim.constantes(1, 4 / 9)
    Nr = 16
    res = []
    for nom, pertes, Qb in (("aucune", "aucune", None), ("racine Qb=100", "racine", 100), ("racine Qb=200", "racine", 200),
                            ("constante Qb=100", "constante", 100)):
        for dt in (1 / 6, 1 / 12, 1 / 24):
            for C in (1.0, 4 / 9):
                pc = sim.pertes_coef(pertes, Qb, c["Omega_s"])
                co = sim.coef_pas(dt, pc["R0"], pc["Rj"])
                sec = pc["sections"]
                dim = Nr * (7 if sec else 2)

                def pas(x):
                    Q, I = x[:Nr], x[Nr:2 * Nr]
                    mem = x[2 * Nr:].reshape(5, Nr) if sec else np.zeros((5, Nr))
                    V = Q / C
                    Ip, mp = sim.pas_bobines(I, mem, V - np.roll(V, -1), co, sections=sec)
                    Qp = Q + dt * (np.roll(Ip, 1) - Ip)
                    return np.concatenate([Qp, Ip] + ([mp.ravel()] if sec else []))

                Mx = np.column_stack([pas(col) for col in np.eye(dim)])
                M = sim.Milieu(C, dt, pc["R0"], pc["Rj"])
                nc = dim // Nr
                pire_rel, pire_mode, n_vp, n_un = 0.0, 0.0, 0, 0
                for j in range(Nr):
                    k = 2 * math.pi * j / Nr
                    onde = np.exp(-1j * k * np.arange(Nr))
                    # bloc de Fourier (nc x nc) du pas pour ce nombre d'onde : ses valeurs propres sont celles du schema
                    B = np.zeros((nc, nc), complex)
                    for cc in range(nc):
                        x = np.zeros(dim, complex)
                        x[cc * Nr:(cc + 1) * Nr] = onde
                        yv = Mx @ x
                        B[:, cc] = yv[0::Nr][:nc]
                    z = np.linalg.eigvals(B)
                    cible = 4 * math.sin(k / 2) ** 2
                    for zz in z:
                        n_vp += 1
                        if j == 0 and abs(zz - 1) < 1e-7:
                            n_un += 1                     # k = 0 : racine double s_d = 0 (charge et courant uniformes)
                            continue
                        # (a) distance de la valeur propre a la racine la plus proche de la relation 3.5 (iteration de Newton)
                        th0 = -1j * cmath.log(complex(zz))
                        th = th0
                        for _ in range(30):
                            d = (M.G(th) - cible) / M.dG(th)
                            th -= d
                            if abs(d) < 1e-16:
                                break
                        pire_rel = max(pire_rel, abs(cmath.exp(1j * th) - zz))
                    # (b) le mode oscillant calcule par Milieu.omega_de_k est une valeur propre
                    if j > 0:
                        w, _ = M.omega_de_k(k)
                        pire_mode = max(pire_mode, float(np.abs(z - np.exp(1j * w * dt)).min()))
                res.append(dict(pertes=nom, dt=dt, C=C, dimension=dim, valeurs_propres=n_vp, egales_a_1_pour_k_nul=n_un,
                                residu_relation=pire_rel, ecart_mode=pire_mode))
    pr, pm = max(r["residu_relation"] for r in res), max(r["ecart_mode"] for r in res)
    tenu = bool(pr < 1e-9 and pm < 1e-9)
    dit(f"Epreuve valeurs propres d'un pas contre la relation 3.5 ({len(res)} matrices, {sum(r['valeurs_propres'] for r in res)} valeurs propres, anneau de {Nr} cellules) : "
        f"plus grande distance d'une valeur propre a une racine de la relation {pr:.2e} ; plus grand ecart du mode oscillant a une valeur propre {pm:.2e} ; "
        f"seuil 1e-9 ; {'tenu' if tenu else 'NON TENU'}")
    return dict(cas=res, residu_relation_max=pr, ecart_mode_max=pm, seuil=1e-9, tenu=tenu)


def epreuve_onde_libre():
    """tir() sur une ligne lineaire uniforme a pertes : nombre d'onde complexe mesure contre k(omega) de 3.5."""
    res = []
    Om_s = sim.porteuse_continue(1.2, 1.5)["Omega_s"]
    for pertes, Qb in (("aucune", None), ("racine", 100), ("constante", 100)):
        for dt in (1 / 12,):
            om = 0.6
            o = tir(dict(m=None, r=None, pertes=pertes, Qb=Qb, Omega_s=Om_s, dt=dt, N=400, t_fin=640.0, t0=2000.0,
                         sonde=dict(omega=om, s=1, phase="sin", t0=2000.0, eps=1e-3), enregistre=[100, 200], bilans=None),
                    "epreuve onde libre")
            t = o["t"]
            ok = (t >= 420) & (t <= 640)
            A = np.column_stack([np.cos(om * t[ok]), np.sin(om * t[ok])])
            z = []
            for j in range(2):
                x = np.linalg.lstsq(A, o["V"][ok, j], rcond=None)[0]
                z.append(x[0] - 1j * x[1])               # V = Re(z exp(i om t))
            k_mes = 1j * np.log(z[1] / z[0]) / 100.0
            pc = sim.pertes_coef(pertes, Qb, Om_s)
            k_att = sim.Milieu(1.0, dt, pc["R0"], pc["Rj"]).k_de_omega(om)
            dk = k_att.real - k_mes.real
            dk -= round(dk * 100 / (2 * math.pi)) * 2 * math.pi / 100
            res.append(dict(pertes=pertes, Qb=Qb, dt=dt, omega=om, k_attendu=[k_att.real, k_att.imag],
                            ecart_Re_k=dk, ecart_Im_k=k_att.imag - k_mes.imag))
    pire = max(max(abs(r["ecart_Re_k"]), abs(r["ecart_Im_k"])) for r in res)
    dit("Epreuve onde libre (tir() sur ligne lineaire uniforme, k complexe mesure entre les cellules 100 et 200) : "
        + " ; ".join(f"{r['pertes']} : dRe k = {r['ecart_Re_k']:.1e}, dIm k = {r['ecart_Im_k']:.1e} (Im k = {r['k_attendu'][1]:.3e})"
                     for r in res) + f" ; plus grand ecart {pire:.1e} (informatif : regime etabli a 1e-5 pres)")
    return dict(cas=res, plus_grand_ecart=pire)


def epreuve_tables():
    """Nombres du complement redonnes par le code, sans simulation (tableaux 3.6 et section 4, temoin 10.2)."""
    attendu36 = {(0.5, 4 / 9): (4.0625, 2.5, 3.186887, 1.274755, 1.640625, 7.249387, 2.477887, 0.165852),
                 (0.75, 4 / 9): (1.948334, 1.241483, 1.555257, 1.252741, 0.823743, 3.503591, 2.557551, 0.190897),
                 (1, 4 / 9): (1.25, 0.810930, 1.006808, 1.241547, 0.541440, 2.256808, 2.594681, 0.204086),
                 (1.5, 4 / 9): (0.717071, 0.473714, 0.582827, 1.230334, 0.318350, 1.299898, 2.629743, 0.217596),
                 (0.5, 0.64): (1.441406, 1.125, 1.273414, 1.131923, 0.641602, 2.714820, 1.729379, 0.068758),
                 (0.75, 0.64): (0.813121, 0.641589, 0.722281, 1.125769, 0.371506, 1.535401, 1.765619, 0.074222),
                 (1, 0.64): (0.5625, 0.446287, 0.501035, 1.122675, 0.260399, 1.063535, 1.783260, 0.077021),
                 (1.5, 0.64): (0.346522, 0.276452, 0.309510, 1.119580, 0.162537, 0.656032, 1.800543, 0.079857)}
    pire = 0.0
    for (m, r), v in attendu36.items():
        c = sim.constantes(m, r)
        mien = (c["V2"], c["Q2"], c["I2"], c["U_saut"], c["V_h"], c["E2"], c["Omega_s"], c["bande"])
        pire = max(pire, max(abs(a - b) for a, b in zip(mien, v)))
    wl, oms = le.sondes_grille_B(1.2, 1.5, 1 / 12)
    c = sim.constantes(1, 4 / 9)
    wlB, omB = le.sondes_grille_B(c["U_saut"], c["c2"], 1 / 12)
    Tfs = [le.fenetre(le.attendues(c["U_saut"], c["c2"], o, 1 / 12))["T_f"] for o in omB]
    res = dict(ecart_tableau_3_6=pire, temoin_w_lim=wl, temoin_sondes=oms, grilleB_m1_r49_w_lim=wlB, grilleB_m1_r49_sondes=omB,
               grilleB_m1_r49_Tf=Tfs, kappa_temoin=sim.kappa_front_impose(1.2, 1.5, 0.5),
               Omega_s_temoin=sim.porteuse_continue(1.2, 1.5)["Omega_s"])
    dit(f"Epreuve tableaux : tableau 3.6 redonne a {pire:.1e} pres (6 decimales) ; temoin sans pertes w_lim = {wl:.5f} "
        f"(complement 0,25730), sondes {oms[0]:.4f} ; {oms[1]:.4f} ; {oms[2]:.4f} (0,3729 ; 0,5901 ; 0,7759) ; grille B m = 1, 4/9 : "
        f"w_lim {wlB:.5f} (0,20548), sondes {omB[0]:.4f} ; {omB[1]:.4f} ; {omB[2]:.4f} (0,2518 ; 0,4104 ; 0,5573), "
        f"T_f {Tfs[0]:.0f} ; {Tfs[1]:.0f} ; {Tfs[2]:.0f} (87 ; 67 ; 46) ; kappa {res['kappa_temoin']:.6f} ; Omega_s {res['Omega_s_temoin']:.6f} (2,714646)")
    return res


# =================================================================== controle 1
def controle_1():
    U, cb, W, dt, N, prise = 1.2, 1.5, 0.5, 1 / 6, 195, 150
    kappa = sim.kappa_front_impose(U, cb, W)
    T = kappa / (2 * math.pi)
    cibles = {1.5: 0.2116, 2.0: 0.1318, 2.5: 0.0694}
    # code de reference R141, lu seul, sans rien y ecrire : comparaison des enregistrements
    sys.path.insert(0, os.path.join(RACINE, "ref"))
    try:
        import ds_analogue_bench as r141
        T_ref = r141.al.Line(W, False, 10, 10).kappa / (2 * math.pi)
    except Exception as exc:                                    # pragma: no cover
        r141, T_ref = None, None
        dit("   code de reference R141 non charge :", exc)
    cas = []
    i_stab = len(STAB)
    for x, cible in cibles.items():
        om = le.pulsation_de_w(U, x * T, dt)
        att = le.attendues(U, cb, om, dt)
        fen = le.fenetre(att, prise)
        t0 = N / att["sonde"]["v_p"] + 60.0
        t_f = t0 + prise / U
        t_fin = t_f + 2.0 + fen["T_f"] + 4.0
        V = {}
        for s in (1, -1):
            o = tir(dict(m=None, r=None, pertes="aucune", dt=dt, N=N, prise=prise, t_fin=t_fin,
                         front_impose=dict(U=U, cb=cb, W=W), sonde=dict(omega=om, s=s, phase="r141", t0=t0),
                         enregistre=[prise], bilans=None), "controle 1")
            V[s] = o["V"][:, 0]
        hd, hs = 0.5 * (V[1] - V[-1]), 0.5 * (V[1] + V[-1])
        # lecture de R141 : premier echantillon tel que t >= t_f + 2, int(T_f/dt) echantillons, temps comptes depuis lui
        p0 = next(p for p in range(len(hd)) if p * dt >= t_f + 2.0)
        n = int(fen["T_f"] / dt)
        y = hd[p0:p0 + n]
        f = le.ajuste(y, np.arange(n) * dt, att, None)
        R_r141 = f["R_brut"] * att["lo"]["F"] / att["hi"]["F"]
        # lecture de la section 7.2 (fenetre 2 - 1e-9 <= tau < 2 + T_f), six colonnes
        l72 = le.lire(hd, None, t_f, att, fen["T_f"], dt, translation=False)
        c = dict(x=x, omega_p=om, w=att["w"], t0=t0, T_f=fen["T_f"], battements=fen["battements"], n_echantillons=n,
                 R=R_r141, cible=cible, ecart=R_r141 / cible - 1.0, R_fenetre_7_2=l72["R"], ecart_fenetre_7_2=l72["R"] / cible - 1.0,
                 part=f["part"], A_hi_sur_eps=f["amp"]["hi"] / 1e-3, A_lo_sur_eps=f["amp"]["lo"] / 1e-3,
                 A_porteuse_sur_eps=f["amp"]["s"] / 1e-3, h_s_max=float(np.abs(hs).max()), stable=o["stable"])
        if r141 is not None:
            md, rec, gp, gl = r141.shot(x, T_ref)
            rd = r141.read(md, rec, gp, gl)
            mien = V[1][p0:p0 + len(rec)]
            c["enregistrement_R141"] = dict(n=len(rec), n_commun=int(min(len(rec), len(mien))),
                                            ecart_max=float(np.abs(mien - np.array(rec[:len(mien)])).max()),
                                            amplitude_max=float(np.abs(np.array(rec)).max()),
                                            R_R141=rd["ratio"], ecart_omega_p=abs(md["om"] - om), ecart_T=abs(T_ref - T))
        cas.append(c)
    pire = max(abs(c["ecart"]) for c in cas)
    tenu = bool(pire <= 0.05)
    dit("Controle 1 (raccord a R141 ; front impose, 195 cellules, lecture a la cellule 150, pas 1/6, six colonnes, sans pertes)")
    for c in cas:
        s = (f"   x = {c['x']} : omega_p = {c['omega_p']:.6f} ; R = {c['R']:.4f} ; R141 lit {c['cible']:.4f} ; ecart {100*c['ecart']:+.2f} % "
             f"(fenetre de 7.2 : R = {c['R_fenetre_7_2']:.4f}, {100*c['ecart_fenetre_7_2']:+.2f} %) ; part {c['part']:.4f}")
        if "enregistrement_R141" in c:
            e = c["enregistrement_R141"]
            s += (f" ; enregistrement contre le code R141 relance : ecart max {e['ecart_max']:.2e} sur {e['n_commun']} echantillons "
                  f"(amplitude {e['amplitude_max']:.2e}) ; R du code R141 : {e['R_R141']:.4f}")
        dit(s)
    dit(f"   plus grand ecart {100*pire:.2f} % ; seuil 5 % ; {'TENU' if tenu else 'NON TENU'}")
    out = dict(cas=cas, plus_grand_ecart=pire, seuil=0.05, tenu=tenu, kappa=kappa, stabilite=stabilite_depuis(i_stab))
    if r141 is not None:
        em = max(c["enregistrement_R141"]["ecart_max"] / c["enregistrement_R141"]["amplitude_max"] for c in cas)
        out["epreuve_enregistrements"] = dict(ecart_relatif_max=em, seuil=1e-6, tenu=bool(em < 1e-6))
        dit(f"   Epreuve des enregistrements du controle 1 : ecart relatif max {em:.2e} au code de reference (seuil 1e-6) ; "
            f"{'tenu' if em < 1e-6 else 'NON TENU'}")
    return out


# =================================================================== controle 2
def controle_2():
    PAS = (6, 12, 24, 48, 96)
    out = {}
    tous = True
    dit("Controle 2 (conservation ; impulsion seule, echelon 4/9, t0 = 30, lecture a t0 + 300 = 330 et a la fin, 430)")
    for nom, m, pertes, Qb in (("m=1 sans pertes", 1, "aucune", None), ("m=0.5 sans pertes", 0.5, "aucune", None),
                               ("m=1 racine Qb=100", 1, "racine", 100)):
        lignes = {}
        for d in PAS:
            o = tir(dict(m=m, r=4 / 9, pertes=pertes, Qb=Qb, dt=1.0 / d, t_fin=430.0, enregistre=[267], bilans=[330.0, 430.0]),
                    "controle 2")
            lignes[d] = dict(bilans=o["bilans"], stable=o["stable"], hors_domaine=o["hors_domaine"], c_max=o["c_max"])
        b12 = lignes[12]["bilans"]
        charge = [dict(t=b["t"], ecart=b["ecart_charge"], seuil=b["seuil_charge"], relatif=b["ecart_charge_relatif"],
                       tenu=bool(b["ecart_charge"] <= b["seuil_charge"])) for b in b12]
        dfaut = {d: lignes[d]["bilans"][0]["defaut_relatif"] for d in PAS}
        dfin = {d: lignes[d]["bilans"][1]["defaut_relatif"] for d in PAS}
        d1, d2, d3 = dfaut[24], dfaut[48], dfaut[96]
        rap = (d1 - d2) / (d2 - d3) if d2 != d3 else float("nan")
        ordre = math.log2(rap) if rap > 0 else float("nan")
        extr = d3 + (d3 - d2) / (2.0 ** ordre - 1.0) if (ordre == ordre and ordre != 0) else float("nan")
        ordres_locaux = [math.log2(abs(dfaut[a] / dfaut[b])) if dfaut[b] != 0 else float("nan")
                         for a, b in ((6, 12), (12, 24), (24, 48), (48, 96))]
        t_ch = all(c["tenu"] for c in charge)
        t_en = bool(extr == extr and abs(extr) < 1e-6)
        tous = tous and t_ch and t_en
        out[nom] = dict(charge_au_pas_1_12=charge, defaut_relatif_a_330=dfaut, defaut_relatif_a_430=dfin, ordre_mesure=ordre,
                        rapports_successifs_log2=ordres_locaux, defaut_extrapole_a_pas_nul=extr, seuil=1e-6,
                        charge_tenue=t_ch, energie_tenue=t_en, defaut_au_pas_de_la_grille=dfaut[12],
                        stable=all(l["stable"] for l in lignes.values()),
                        hors_domaine=any(l["hors_domaine"] for l in lignes.values()), detail_1_12=b12)
        dit(f"   {nom} : charge au pas 1/12 : " + " ; ".join(
            f"t = {c['t']:.0f} : ecart {c['ecart']:.2e} pour un seuil {c['seuil']:.2e} (relatif {c['relatif']:.1e})" for c in charge)
            + f" ; {'tenue' if t_ch else 'NON TENUE'}")
        dit("      defaut relatif d'energie a t = 330, pas 1/6 ... 1/96 : " + " ; ".join(f"{dfaut[d]:+.3e}" for d in PAS)
            + f" ; ordre mesure sur les trois pas les plus fins {ordre:.3f} (log2 des rapports successifs : "
            + " ; ".join(f"{x:.2f}" for x in ordres_locaux) + f") ; extrapole a pas nul {extr:+.2e} ; seuil 1e-6 ; "
            + f"{'tenue' if t_en else 'NON TENUE'} ; au pas de la grille {dfaut[12]:+.2e}")
    out["tenu"] = bool(tous)
    dit(f"   controle 2 : {'TENU' if tous else 'NON TENU'}")
    return out


# =================================================================== controle 5
Q_SOL = 1.163843


def _cretes(t, V):
    """Pour chaque colonne : instant et valeur de la plus grande valeur, par la parabole des trois echantillons voisins."""
    i = np.argmax(V, axis=0)
    i = np.clip(i, 1, len(t) - 2)
    c = np.arange(V.shape[1])
    y0, y1, y2 = V[i - 1, c], V[i, c], V[i + 1, c]
    den = y0 - 2 * y1 + y2
    x = 0.5 * (y0 - y2) / den
    return t[i] + x * (t[1] - t[0]), y1 - 0.25 * (y0 - y2) * x


def controle_5a():
    sh = math.sinh(Q_SOL)
    v_ex, cr_ex = sh / Q_SOL, sh * sh
    cells = list(range(100, 301))
    res = {}
    for d in (96, 12):
        o = tir(dict(m=1, r=None, pertes="aucune", dt=1.0 / d, N=400, t_fin=215.0, soliton=dict(q=Q_SOL, n0=60, t=0.0),
                     enregistre=cells, bilans=[215.0]), "controle 5a")
        tc, vc = _cretes(o["t"], o["V"])
        n = np.array(cells, float)
        pente = float(((n - n.mean()) * (tc - tc.mean())).sum() / ((n - n.mean()) ** 2).sum())
        v = 1.0 / pente
        res[d] = dict(vitesse=v, ecart_vitesse=v / v_ex - 1.0, crete_moyenne=float(vc.mean()),
                      crete_min=float(vc.min()), crete_max=float(vc.max()),
                      dispersion_cretes=float(np.abs(vc / vc.mean() - 1.0).max()),
                      etendue_cretes=float((vc.max() - vc.min()) / vc.mean()),
                      ecart_crete_a_l_exacte=float(np.abs(vc / cr_ex - 1.0).max()), stable=o["stable"],
                      defaut_energie_relatif=o["bilans"][0]["defaut"] / o["bilans"][0]["E_ligne"])
    r = res[96]
    tenu = bool(abs(r["ecart_vitesse"]) <= 1e-4 and r["etendue_cretes"] <= 1e-4)
    dit(f"Controle 5a (soliton de Toda seul, q = {Q_SOL}, n0 = 60, cellules 100 a 300 ; vitesse exacte {v_ex:.6f}, crete exacte {cr_ex:.6f})")
    for d in (96, 12):
        r = res[d]
        dit(f"   pas 1/{d} : vitesse {r['vitesse']:.7f}, ecart relatif {r['ecart_vitesse']:+.2e} ; cretes de {r['crete_min']:.6f} a "
            f"{r['crete_max']:.6f}, etendue relative {r['etendue_cretes']:.2e} (plus grand ecart a la moyenne {r['dispersion_cretes']:.2e} ; "
            f"a la crete exacte {r['ecart_crete_a_l_exacte']:.2e})")
    dit(f"   exige au pas 1/96 : vitesse a 1e-4, cretes egales a 1e-4 ; {'TENU' if tenu else 'NON TENU'}")
    return dict(pas=res, vitesse_exacte=v_ex, crete_exacte=cr_ex, seuil=1e-4, tenu=tenu,
                stabilite=dict(tous_stables=bool(all(r["stable"] for r in res.values()))))


FENETRES_5B = ((-60.0, -10.0), (10.0, 40.0))       # version 2 : la seconde fenetre s'arretait a t_c + 60
FENETRE_5B_V1 = (10.0, 60.0)                       # version 1, rapportee a cote, non jugee


def controle_5b():
    om = 0.40
    crete = math.sinh(Q_SOL) ** 2
    sp = sim.Milieu(1.0, 1 / 12).sonde(om)
    t0 = sim.horaire_t0(400, sp["v_p"])
    res = {}
    i_stab = len(STAB)
    for d in (24, 12):
        res[d] = {}
        for phase in ("sin", "cos"):
            V, stables = {}, []
            for s in (1, -1):
                o = tir(dict(m=1, r=None, pertes="aucune", dt=1.0 / d, N=400, t_fin=t0 + 270.0, t0=t0,
                             soliton=dict(q=Q_SOL, n0=30, t=t0), sonde=dict(omega=om, s=s, phase=phase, t0=t0, eps=1e-3 * crete),
                             enregistre=[267], bilans=None), "controle 5b")
                V[s] = o["V"][:, 0]
                stables.append(bool(o["stable"]))
            t = o["t"]
            hd, hs = 0.5 * (V[1] - V[-1]), 0.5 * (V[1] + V[-1])
            tc, vc = _cretes(t, hs[:, None])           # crete lue sur la demi-somme
            tc = float(tc[0])
            fit = []
            for a, b in (FENETRES_5B[0], FENETRES_5B[1], FENETRE_5B_V1):
                ok = (t >= tc + a - 1e-9) & (t <= tc + b + 1e-9)
                A = np.column_stack([np.cos(om * t[ok]), np.sin(om * t[ok])])      # deux colonnes, sans constante
                x = np.linalg.lstsq(A, hd[ok], rcond=None)[0]
                r = hd[ok] - A @ x
                fit.append(dict(amplitude=float(math.hypot(*x)), phase=float(math.atan2(-x[1], x[0])),
                                residu_efficace=float(np.sqrt(np.mean(r ** 2))), n=int(ok.sum())))
            A1, A2 = fit[0]["amplitude"], fit[1]["amplitude"]
            eff = A1 / math.sqrt(2.0)                  # amplitude efficace de la sonde : premiere fenetre / racine de 2
            dph = lambda f: (f["phase"] - fit[0]["phase"] + math.pi) % (2 * math.pi) - math.pi
            res[d][phase] = dict(t_crete=tc, crete_lue=float(vc[0]), amplitude_avant=A1, amplitude_apres=A2,
                                 amplitude_avant_sur_eps=A1 / (1e-3 * crete),
                                 ecart_amplitudes=A2 / A1 - 1.0, residu_avant_sur_sonde_efficace=fit[0]["residu_efficace"] / eff,
                                 residu_apres_sur_sonde_efficace=fit[1]["residu_efficace"] / eff, dephasage=dph(fit[1]),
                                 n_echantillons=[fit[0]["n"], fit[1]["n"]],
                                 a_cote_fenetre_de_la_version_1=dict(
                                     ecart_amplitudes=fit[2]["amplitude"] / A1 - 1.0,
                                     residu_sur_sonde_efficace=fit[2]["residu_efficace"] / eff, dephasage=dph(fit[2])),
                                 stable=bool(all(stables)))
    tenu = all(abs(r["ecart_amplitudes"]) <= 0.01 and r["residu_apres_sur_sonde_efficace"] <= 0.01 for r in res[24].values())
    dit(f"Controle 5b, version 2 (sonde 0,40 a travers le soliton, n0 = 30, t0 = {t0:.4f}, cellule 267, demi-difference de s = +-1 ; "
        f"fenetres [t_c - 60 ; t_c - 10] et [t_c + 10 ; t_c + 40] ; deux phases exigees)")
    for d in (24, 12):
        for phase, r in res[d].items():
            v1 = r["a_cote_fenetre_de_la_version_1"]
            dit(f"   pas 1/{d}, phase {phase} : crete a t = {r['t_crete']:.3f} ; amplitude avant {r['amplitude_avant_sur_eps']:.5f} eps, "
                f"apres / avant - 1 = {100*r['ecart_amplitudes']:+.3f} % ; residu efficace de la seconde fenetre "
                f"{100*r['residu_apres_sur_sonde_efficace']:.3f} % de la sonde efficace (premiere : {100*r['residu_avant_sur_sonde_efficace']:.3f} %) ; "
                f"dephasage {r['dephasage']:+.4f} rad | a cote, fenetre de la version 1 [t_c + 10 ; t_c + 60] : "
                f"{100*v1['ecart_amplitudes']:+.2f} %, residu {100*v1['residu_sur_sonde_efficace']:.1f} %")
    marge = max(max(abs(r["ecart_amplitudes"]), r["residu_apres_sur_sonde_efficace"]) for r in res[24].values())
    dit(f"   exige au pas 1/24, aux deux phases : amplitudes egales a 1 %, residu de la seconde fenetre sous 1 % ; "
        f"plus grand des quatre nombres : {100*marge:.3f} % ; {'TENU' if tenu else 'NON TENU'}")
    v_p24 = sim.Milieu(1.0, 1 / 24).sonde(om)["v_p"]
    delta = (267 - 30) * (1.0 / v_p24 - Q_SOL / math.sinh(Q_SOL))
    dit(f"   a cote : la sonde entree derriere le point d'ajout du soliton arrive a la cellule 267 a t_c + {delta:.1f} ; "
        f"dephasage attendu par la theorie du reseau de Toda d'apres le complement : 0,762 rad en valeur absolue")
    return dict(pas=res, t0=t0, seuil=0.01, tenu=bool(tenu), plus_grand_nombre_juge=marge, fenetres=FENETRES_5B,
                arrivee_de_la_sonde_non_traversee=delta, stabilite=stabilite_depuis(i_stab))


# =================================================================== temoin positif
def _tirs_temoin(U, cb, W, pertes, Qb, Om_s, om, t0, dt, phase, amplitudes, nom):
    V, stable = {}, True
    for s in amplitudes:
        o = tir(dict(m=None, r=None, pertes=pertes, Qb=Qb, Omega_s=Om_s, dt=dt, N=400, prise=267, t_fin=t0 + 400.0,
                     front_impose=dict(U=U, cb=cb, W=W), sonde=dict(omega=om, s=s, phase=phase, t0=t0),
                     enregistre=[267], bilans=None), nom)
        V[s] = o["V"][:, 0]
        stable = stable and bool(o["stable"])          # drapeau de CHAQUE tir du groupe
    return V, stable


def _conditions(ws, cas, lisibles, kappa):
    """cas : liste (une par frequence) de lectures a deux phases (ou None)."""
    parts = [c["part"] if c else None for c in cas]
    Rs = [c.get("R") if c else None for c in cas]
    sa, pa = le.condition_a(parts, lisibles)
    sb, dr = le.condition_b(ws, Rs, lisibles)
    sc, x = le.condition_c(dr, kappa)
    out = dict(a=sa, part_min=pa, parts=parts, b=sb, R=Rs, c=sc, T_sur_TH=x)
    if dr:
        out.update(ecart_b_max=dr["ecart_max"], ecarts_b=dr["ecarts"], prefacteur=dr["prefacteur"], T=dr["T"],
                   T0_sur_TH=dr["T0"] / (kappa / (2 * math.pi)), ecart_b_max_origine=dr["ecart_max_origine"])
    return out


def _cle(nom, i, phase, quoi):
    return f"{nom}_f{i}_{phase}_{quoi}".replace(" ", "_").replace("=", "")


def temoin(nom, pertes, Qb, U=1.2, cb=1.5, W=0.5, dt=1 / 12, complet=True, garde=None):
    Om_s = sim.porteuse_continue(U, cb)["Omega_s"]       # precision 1 : Omega_s = U k_s calcule par le code
    pc = sim.pertes_coef(pertes, Qb, Om_s)
    R0, Rj = pc["R0"], pc["Rj"]
    kappa = sim.kappa_front_impose(U, cb, W)
    i_stab = len(STAB)
    wlim, oms = le.sondes_grille_B(U, cb, dt, R0, Rj)
    res = dict(nom=nom, U=U, cb=cb, W=W, dt=dt, pertes=pertes, Qb=Qb, Omega_s=Om_s, A=pc["A"], kappa=kappa,
               T_H=kappa / (2 * math.pi), w_lim=wlim, frequences=[])
    arr = le.arriere(U, cb, dt, R0, Rj)
    tirs_tol, lect_strictes, lisibles, ws = [], [], [], []
    donnees = []
    for i, om in enumerate(oms):
        att = le.attendues(U, cb, om, dt, R0, Rj, arr=arr)
        fen = le.fenetre(att, 267)
        t0 = sim.horaire_t0(400, att["sonde"]["v_p"])
        tau0 = t0 + 267.0 / U
        n_rec = int(math.ceil((t0 + 400.0) / dt - 1e-9)) + 1
        ef = le.etat_fenetre(fen, tau0, dt, n_rec)
        fr = dict(omega_p=om, w=att["w"], w_sur_w_lim=att["w"] / wlim, t0=t0, v_p=att["sonde"]["v_p"], n_g=fen["n_g"],
                  T_f=fen["T_f"], battements=fen["battements"], etat=ef["etat"], n_echantillons=ef["n_echantillons"],
                  fin_de_fenetre_moins_t0=tau0 + 2.0 + fen["T_f"] - t0,
                  Omega_hi=att["hi"]["Omega"], Omega_lo=att["lo"]["Omega"], Omega_s=att["s"]["Omega"],
                  beta_hi=att["hi"]["beta"], beta_lo=att["lo"]["beta"], part_a_blanc=le.part_a_blanc(att, fen["T_f"], dt, tau0),
                  phases={})
        lis = ef["etat"] == "lisible"
        lisibles.append(lis)
        ws.append(att["w"])
        lect = {}
        d_om = dict(omega_p=om, t0=t0, tau0=tau0, T_f=fen["T_f"], att=att, hd={}, hd2={}, hs={}, lisible=lis)
        for phase in ("sin", "cos"):
            V, stable = _tirs_temoin(U, cb, W, pertes, Qb, Om_s, om, t0, dt, phase, (1, -1, 2, -2) if complet else (1, -1),
                                     "temoin positif, pas 1/12")
            hd, hs = 0.5 * (V[1] - V[-1]), 0.5 * (V[1] + V[-1])
            # la colonne de translation est omise par le seuil 1e-9 de la section 14 (h_s nul pour un front impose)
            l = le.lire(hd, hs, tau0, att, fen["T_f"], dt)
            lect[phase] = l
            ph = dict(stricte=l, h_s_max=float(np.abs(hs).max()), stable=stable, colonne_de_translation=l["translation"])
            if complet:
                hd2 = 0.5 * (V[2] - V[-2])
                ph["lambda2"] = le.lambda_rms(hd2, 2.0, hd, l["p"])
                d_om["hd2"][phase] = hd2
            fr["phases"][phase] = ph
            d_om["hd"][phase] = hd
            d_om["hs"][phase] = hs
            if lis:
                tirs_tol.append(dict(hd=hd, hs=hs, tau0=tau0, Tf=fen["T_f"], omega_p=om, sonde=att["sonde"], i=i, phase=phase))
            if garde is not None:
                garde[_cle(nom, i, phase, "hd1")] = hd
        fr["stricte"] = le.lire_cas_deux_phases(lect["sin"], lect["cos"])
        if complet:
            fr["lambda2"] = max(fr["phases"][p]["lambda2"] for p in ("sin", "cos"))
            fr["controle3_tenu"] = bool(fr["lambda2"] <= 0.01)
        lect_strictes.append(fr["stricte"])
        res["frequences"].append(fr)
        donnees.append(d_om)
    res["n_lisibles"] = int(sum(lisibles))
    res["stricte"] = _conditions(ws, lect_strictes, lisibles, kappa)
    # lecture toleree : une seule vitesse c_b' pour les frequences lisibles et les deux phases
    tol = le.lecture_toleree(tirs_tol, U, cb, dt, R0, Rj) if tirs_tol else None
    if tol and tol["lectures"]:
        cas_tol = []
        for i in range(len(oms)):
            ll = {tr["phase"]: l for tr, l in zip(tirs_tol, tol["lectures"]) if tr["i"] == i}
            cas_tol.append(le.lire_cas_deux_phases(ll.get("sin"), ll.get("cos")) if ll else None)
            res["frequences"][i]["toleree"] = cas_tol[-1]
        res["toleree"] = _conditions(ws, cas_tol, lisibles, kappa)
        res["toleree"].update(cb_prime=tol["cb_prime"], cb_prime_sur_cb0=tol["rapport"], au_bord=tol["au_bord"],
                              objectif=tol["objectif"], objectif_a_cb0=tol["objectif_a_cb0"])
    else:
        res["toleree"] = dict(a="non tenue", b="non evaluable", c="non evaluable", au_bord=True)
    res["abc_tenues_stricte"] = all(res["stricte"][c] == "tenue" for c in "abc")
    res["abc_tenues_toleree"] = bool(all(res["toleree"].get(c) == "tenue" for c in "abc") and not res["toleree"].get("au_bord", False))
    res["stabilite"] = stabilite_depuis(i_stab)
    if not complet:
        return res
    res["controle3_tenu"] = all(fr["controle3_tenu"] for fr in res["frequences"])
    # controle 4 : pas 1/24, memes omega_p et memes t0 ; w, raies, beta, F et fenetre recalcules a ce pas
    dtf = dt / 2
    arr_f = le.arriere(U, cb, dtf, R0, Rj)
    c4 = []
    lect_f, lis_f, ws_f = [], [], []
    for i, d_om in enumerate(donnees):
        att_f = le.attendues(U, cb, d_om["omega_p"], dtf, R0, Rj, arr=arr_f)
        fen_f = le.fenetre(att_f, 267)
        lf = {}
        for phase in ("sin", "cos"):
            V, _ = _tirs_temoin(U, cb, W, pertes, Qb, Om_s, d_om["omega_p"], d_om["t0"], dtf, phase, (1, -1), "temoin positif, pas 1/24")
            hd, hs = 0.5 * (V[1] - V[-1]), 0.5 * (V[1] + V[-1])
            lf[phase] = le.lire(hd, hs, d_om["tau0"], att_f, fen_f["T_f"], dtf)
            if garde is not None:
                garde[_cle(nom, i, phase, "hd1_pas_1_24")] = hd
        cf = le.lire_cas_deux_phases(lf["sin"], lf["cos"])
        lect_f.append(cf)
        lis_f.append(le.etat_fenetre(fen_f, d_om["tau0"], dtf, len(hd))["etat"] == "lisible")
        ws_f.append(att_f["w"])
        R12 = res["frequences"][i]["stricte"]["R"]
        c4.append(dict(omega_p=d_om["omega_p"], R_pas_1_12=R12, R_pas_1_24=cf["R"], mouvement=cf["R"] / R12 - 1.0,
                       mouvement_phase_sin=lf["sin"]["R"] / res["frequences"][i]["phases"]["sin"]["stricte"]["R"] - 1.0,
                       mouvement_phase_cos=lf["cos"]["R"] / res["frequences"][i]["phases"]["cos"]["stricte"]["R"] - 1.0,
                       part_pas_1_24=cf["part"], T_f_pas_1_24=fen_f["T_f"], w_pas_1_24=att_f["w"], etat_pas_1_24=fen_f["etat"]))
    res["controle4"] = dict(frequences=c4, mouvement_max=max(abs(c["mouvement"]) for c in c4), seuil=0.02,
                            tenu=bool(max(abs(c["mouvement"]) for c in c4) < 0.02),
                            stricte_pas_1_24=_conditions(ws_f, lect_f, lis_f, kappa))
    res["stabilite"] = stabilite_depuis(i_stab)
    # relectures (rapportees, non exigees ; section 14, 10.2) : U puis c_b decales ; l'origine ET la longueur des
    # fenetres restent celles des valeurs nominales ; frequences, beta_j et F recalcules avec la valeur decalee ;
    # la lecture toleree cherche autour du c_b decale (du c_b nominal quand c'est U qui est decale).
    rel = []
    for quoi in ("U", "cb"):
        for dec in (-0.003, -0.001, 0.001, 0.003):
            U2, cb2 = (U * (1 + dec), cb) if quoi == "U" else (U, cb * (1 + dec))
            arr2 = le.arriere(U2, cb2, dt, R0, Rj)
            cas2, lis2, ws2, tirs2 = [], [], [], []
            for i, d_om in enumerate(donnees):
                att2 = le.attendues(U2, cb2, d_om["omega_p"], dt, R0, Rj, arr=arr2)
                ok = d_om["lisible"] and att2["lo"] is not None and att2["hi"] is not None
                l2 = {ph: (le.lire(d_om["hd"][ph], d_om["hs"][ph], d_om["tau0"], att2, d_om["T_f"], dt) if ok else None)
                      for ph in ("sin", "cos")}
                cas2.append(le.lire_cas_deux_phases(l2["sin"], l2["cos"]))
                lis2.append(ok)
                ws2.append(att2["w"])
                if ok:
                    for ph in ("sin", "cos"):
                        tirs2.append(dict(hd=d_om["hd"][ph], hs=d_om["hs"][ph], tau0=d_om["tau0"], Tf=d_om["T_f"],
                                          omega_p=d_om["omega_p"], sonde=att2["sonde"], i=i, phase=ph))
            c2 = _conditions(ws2, cas2, lis2, kappa)
            x = dict(decale=quoi, de=dec, a=c2["a"], part_min=c2["part_min"], b=c2["b"], ecart_b_max=c2.get("ecart_b_max"),
                     c=c2["c"], T_sur_TH=c2.get("T_sur_TH"), R=c2["R"],
                     R_sur_nominal=[(r / f["stricte"]["R"] if r else None) for r, f in zip(c2["R"], res["frequences"])])
            tol2 = le.lecture_toleree(tirs2, U2, cb2, dt, R0, Rj) if tirs2 else None
            if tol2 and tol2["lectures"]:
                ct = []
                for i in range(len(donnees)):
                    ll = {tr["phase"]: l for tr, l in zip(tirs2, tol2["lectures"]) if tr["i"] == i}
                    ct.append(le.lire_cas_deux_phases(ll.get("sin"), ll.get("cos")) if ll else None)
                c3 = _conditions(ws2, ct, lis2, kappa)
                x["toleree"] = dict(a=c3["a"], part_min=c3["part_min"], b=c3["b"], ecart_b_max=c3.get("ecart_b_max"), c=c3["c"],
                                    T_sur_TH=c3.get("T_sur_TH"), R=c3["R"], cb_prime_sur_cb_decale=tol2["rapport"],
                                    cb_prime_sur_cb_nominal=tol2["cb_prime"] / cb, au_bord=tol2["au_bord"])
            else:
                x["toleree"] = dict(au_bord=True, a=None, b=None, c=None)
            rel.append(x)
    res["relectures_decalees"] = rel
    return res


def dit_temoin(r):
    dit(f"Temoin positif, niveau « {r['nom']} » : U = {r['U']:.6f}, c_b = {r['cb']}, W = {r['W']}, kappa = {r['kappa']:.6f}, "
        f"w_lim = {r['w_lim']:.5f}" + (f", A = {r['A']:.6f}" if r["A"] else ""))
    for fr in r["frequences"]:
        b = fr["battements"]
        s = (f"   omega_p = {fr['omega_p']:.4f} (w = {fr['w']:.5f}) ; t0 = {fr['t0']:.4f} ; T_f = {fr['T_f']:.2f} ; battements "
             f"{b['hi_lo']:.2f} / {b['hi_s']:.2f} / {b['s_lo']:.2f} ; {fr['etat']} ; part a blanc {fr['part_a_blanc']:.3f}")
        dit(s)
        st = fr["stricte"]
        s = (f"      stricte : R = {st['R']:.5f} (sin {st['Rs'][0]:.5f}, cos {st['Rs'][1]:.5f}) ; part a {st['part']:.5f} "
             f"(sin {st['parts'][0]:.5f}, cos {st['parts'][1]:.5f}) ; R ramene au passage {st['R_au_passage_du_bord']:.5f} ; "
             f"non corrige des pertes {st['R_non_corrige_des_pertes']:.5f}")
        if fr.get("toleree"):
            to = fr["toleree"]
            s += f" | toleree : R = {to['R']:.5f} ; part a {to['part']:.5f}"
        if "lambda2" in fr:
            s += f" | lambda2 = {fr['lambda2']:.1e}"
        dit(s)
    for nom in ("stricte", "toleree"):
        c = r[nom]
        s = f"   lecture {nom} : a {c['a']} (part min {c['part_min']:.4f})" if c.get("part_min") is not None else f"   lecture {nom} : a {c['a']}"
        if c.get("ecart_b_max") is not None:
            s += (f" ; b {c['b']} (plus grand ecart {100*c['ecart_b_max']:.2f} %, prefacteur {c['prefacteur']:.3f}) ; "
                  f"c {c['c']} (T/(kappa/2pi) = {c['T_sur_TH']:.4f}) ; droite par l'origine : T0/(kappa/2pi) = {c['T0_sur_TH']:.4f}, "
                  f"ecart {100*c['ecart_b_max_origine']:.1f} %")
        if nom == "toleree" and c.get("cb_prime") is not None:
            s += f" ; c_b'/c_b0 = {c['cb_prime_sur_cb0']:.6f}" + (" (AU BORD)" if c["au_bord"] else "")
        dit(s)
    if "controle4" in r:
        c4 = r["controle4"]
        dit(f"   controle 3 : lambda2 = " + " ; ".join(f"{fr['lambda2']:.1e}" for fr in r["frequences"]) + f" ; seuil 0,01 ; "
            f"{'tenu' if r['controle3_tenu'] else 'NON TENU'}")
        dit("   controle 4 : R au pas 1/24 contre 1/12 : " + " ; ".join(
            f"{c['R_pas_1_24']:.5f} contre {c['R_pas_1_12']:.5f} ({100*c['mouvement']:+.2f} % ; phases {100*c['mouvement_phase_sin']:+.2f} et "
            f"{100*c['mouvement_phase_cos']:+.2f} %)" for c in c4["frequences"]) + f" ; seuil 2 % ; {'tenu' if c4['tenu'] else 'NON TENU'}")
        s4 = c4["stricte_pas_1_24"]
        dit(f"      au pas 1/24, lecture stricte : part min {s4['part_min']:.4f} ; ecart b {100*s4['ecart_b_max']:.2f} % ; "
            f"T/(kappa/2pi) = {s4['T_sur_TH']:.4f}")
        dit("   relectures decalees (non exigees ; fenetres nominales) :")
        for x in r["relectures_decalees"]:
            l = f"      {x['decale']} {100*x['de']:+.1f} % : stricte : "
            l += (f"part {x['part_min']:.3f}, b {100*x['ecart_b_max']:.1f} %, T/TH {x['T_sur_TH']:.3f} ({x['a']} / {x['b']} / {x['c']})"
                  if x.get("ecart_b_max") is not None and x.get("T_sur_TH") is not None else f"a {x['a']}, b {x['b']}, c {x['c']}")
            to = x["toleree"]
            if to.get("ecart_b_max") is not None and to.get("T_sur_TH") is not None:
                l += (f" | toleree : part {to['part_min']:.3f}, b {100*to['ecart_b_max']:.1f} %, T/TH {to['T_sur_TH']:.3f} "
                      f"({to['a']} / {to['b']} / {to['c']}), c_b'/c_b nominal {to['cb_prime_sur_cb_nominal']:.5f}"
                      + (" AU BORD" if to["au_bord"] else ""))
            else:
                l += f" | toleree : a {to.get('a')}, b {to.get('b')}, c {to.get('c')}" + (" AU BORD" if to.get("au_bord") else "")
            dit(l)
        st = r["stabilite"]
        dit(f"   stabilite : {st['tirs']} tirs, tous stables : {st['tous_stables']} (plus grand c_max dt = {st['plus_grand_c_max_dt']:.4f})")


# =================================================================== tirs communs
def tirs_communs():
    out = {}
    for nom, pertes, Qb, fichier in (("racine Qb=200", "racine", 200, "commun_impulsion.npz"),
                                     ("sans pertes", "aucune", None, "commun_impulsion_sans_pertes.npz")):
        cells = list(range(64, 390))
        o = tir(dict(m=1, r=4 / 9, pertes=pertes, Qb=Qb, dt=1 / 12, N=400, t0=30.0, t_fin=430.0, enregistre=cells,
                     bilans=[330.0, 430.0]), "impulsion seule (commun)")
        t, V = o["t"], o["V"]
        np.savez(os.path.join(ICI, fichier), t=t, V267=V[:, cells.index(267)], V100=V[:, cells.index(100)], Qfin=o["Qfin"])
        c = sim.constantes(1, 4 / 9)
        ms = me.mesure_impulsion(t, V, cells, 1, c["U_saut"], hors_domaine=o["hors_domaine"], stable=o["stable"],
                                 t0=30.0, V_max=o["V_max"], V_min=o["V_min"])
        v267 = V[:, cells.index(267)]
        out[nom] = dict(fichier=fichier, n_pas=len(t), V267_max=float(v267.max()), V267_a_t_300=float(v267[3600]),
                        V267_final=float(v267[-1]), V100_max=float(V[:, cells.index(100)].max()), somme_Qfin=float(o["Qfin"].sum()),
                        Qfin_267=float(o["Qfin"][267]), stable=o["stable"], c_max=o["c_max"], hors_domaine=o["hors_domaine"],
                        bilans=o["bilans"], mesures_section_6=ms)
        dit(f"Tir commun, impulsion seule m = 1, echelon 4/9, {nom}, pas 1/12 -> {fichier} : max V267 = {v267.max():.9f} ; "
            f"V267(t=300) = {v267[3600]:.9f} ; V267(430) = {v267[-1]:.9f} ; somme des charges finales {o['Qfin'].sum():.9f} ; "
            f"stable : {o['stable']} (c_max = {o['c_max']:.4f})")
        if ms.get("U"):
            dit(f"   mesures de la section 6 (indicatives, pour la comparaison croisee) : etat {ms['etat']} ; U = {ms['U']:.6f} "
                f"(U_saut {c['U_saut']:.6f}) ; V_h = {ms['V_h']:.6f} ; U 64-165 {ms['U_64_165']:.6f}, 166-267 {ms['U_166_267']:.6f}, "
                f"267-389 {ms['U_267_389']:.6f}, trois prises {ms['U_trois_prises']:.6f} ; kappa = {ms['kappa']:.6f} "
                f"(de {ms['kappa_min']:.4f} a {ms['kappa_max']:.4f} ; cellule 267 : {ms['kappa_267']:.4f}) ; c_b0 = {ms['cb0']:.6f} ; "
                f"palier {ms['palier']['palier']:.5f}, derive {ms['palier']['derive']:+.5f}, demi-excursion {ms['palier']['demi_excursion']:.4f} ; "
                f"passage a la cellule 267 a t = {ms['t_passage_prise']:.6f} ; passages par le niveau jusqu'a la fin du tir, "
                f"le premier compris : {ms['passages_jusqu_a_la_fin_du_tir']}")
        else:
            dit(f"   mesures de la section 6 : etat {ms['etat']} ({ms.get('motif')})")
    return out


# =================================================================== ensemble
def main():
    t_debut = time.time()
    R = {}
    dit("Equipe S1 -- etape 1 du complement, VERSION 2 (section 5 ; section 14 ; precisions). "
        "Aucun tir avec sonde sur la ligne non lineaire a echelon.")
    dit(f"numpy {np.__version__} ; python {sys.version.split()[0]}")
    import hashlib
    R["empreintes"] = {}
    for f in ("sim.py", "mesures.py", "lecture.py", "regle.py", "etape1.py"):
        R["empreintes"][f] = hashlib.sha256(open(os.path.join(ICI, f), "rb").read()).hexdigest()
    for f in ("ADDENDUM.md", "PRECISIONS_v2.md", "CRITERE.md"):
        R["empreintes"][f] = hashlib.sha256(open(os.path.join(RACINE, f), "rb").read()).hexdigest()
    dit("empreintes SHA-256 : " + " ; ".join(f"{k} {v[:16]}" for k, v in R["empreintes"].items()))
    dit("")
    dit("== Epreuves du code ==")
    R["epreuve_pertes_json"] = epreuve_pertes()
    R["epreuve_valeurs_propres"] = epreuve_valeurs_propres()
    R["epreuve_tableaux"] = epreuve_tables()
    R["epreuve_onde_libre"] = epreuve_onde_libre()
    dit("")
    dit("== Controles ==")
    R["controle_1"] = controle_1()
    R["controle_2"] = controle_2()
    R["controle_5a"] = controle_5a()
    R["controle_5b"] = controle_5b()
    dit("")
    dit("== Temoin positif (front impose U = 1,2, c_b = 1,5, W = 0,5 ; 400 cellules, lecture a la cellule 267, pas 1/12, deux phases) ==")
    garde = {}
    R["temoin_positif"] = {}
    for nom, pertes, Qb in (("sans pertes", "aucune", None), ("racine Qb=200", "racine", 200), ("racine Qb=100", "racine", 100)):
        r = temoin(nom, pertes, Qb, garde=garde)
        R["temoin_positif"][nom] = r
        dit_temoin(r)
    tp = R["temoin_positif"]
    R["temoin_positif_tenu"] = dict(
        abc_deux_lectures_trois_niveaux=bool(all(r["abc_tenues_stricte"] and r["abc_tenues_toleree"] for r in tp.values())),
        controle3=bool(all(r["controle3_tenu"] for r in tp.values())),
        controle4=bool(all(r["controle4"]["tenu"] for r in tp.values())))
    dit(f"Temoin positif : a, b, c dans les deux lectures aux trois niveaux : "
        f"{'TENU' if R['temoin_positif_tenu']['abc_deux_lectures_trois_niveaux'] else 'NON TENU'} ; controle 3 : "
        f"{'TENU' if R['temoin_positif_tenu']['controle3'] else 'NON TENU'} ; controle 4 : "
        f"{'TENU' if R['temoin_positif_tenu']['controle4'] else 'NON TENU'}")
    np.savez_compressed(os.path.join(ICI, "temoin_enregistrements.npz"), **garde)
    dit("")
    dit("== Fronts imposes aux vitesses nominales de la grille (W = 0,5, c_b = 1,5, sans pertes, pas 1/12 ; rapportes, non exiges) ==")
    R["fronts_vitesses_nominales"] = {}
    for m in (0.5, 0.75, 1, 1.5):
        U = sim.constantes(m, 4 / 9)["U_saut"]
        r = temoin(f"front a U_saut de m = {m}", "aucune", None, U=U, complet=False)
        R["fronts_vitesses_nominales"][str(m)] = r
        dit_temoin(r)
    dit("")
    dit("== Tirs de comparaison communs (impulsion seule) ==")
    R["tirs_communs"] = tirs_communs()
    dit("")
    # cout
    cout = {}
    for nom, dt, n, s in COUT:
        c = cout.setdefault(nom, dict(tirs=0, pas=0, secondes=0.0))
        c["tirs"] += 1
        c["pas"] += n
        c["secondes"] += s
    for c in cout.values():
        c["secondes_par_tir"] = c["secondes"] / c["tirs"]
        c["microsecondes_par_pas"] = 1e6 * c["secondes"] / c["pas"]
    R["cout"] = dict(par_famille=cout, tirs=len(COUT), secondes_de_tir=sum(s for *_, s in COUT), secondes_en_tout=time.time() - t_debut)
    dit("== Cout mesure (un processus) ==")
    for nom, c in cout.items():
        dit(f"   {nom} : {c['tirs']} tirs, {c['secondes']:.1f} s, {c['secondes_par_tir']:.2f} s par tir, {c['microsecondes_par_pas']:.1f} microsecondes par pas")
    dit(f"   en tout : {len(COUT)} tirs, {R['cout']['secondes_de_tir']:.1f} s de tir, {R['cout']['secondes_en_tout']:.1f} s avec les lectures")
    dit("")
    R["bilan"] = dict(
        controle_1=R["controle_1"]["tenu"], controle_2=R["controle_2"]["tenu"], controle_5a=R["controle_5a"]["tenu"],
        controle_5b=R["controle_5b"]["tenu"], temoin_positif_abc=R["temoin_positif_tenu"]["abc_deux_lectures_trois_niveaux"],
        temoin_controle_3=R["temoin_positif_tenu"]["controle3"], temoin_controle_4=R["temoin_positif_tenu"]["controle4"])
    R["stabilite_de_tous_les_tirs"] = dict(tirs=len(STAB), tous_stables=bool(all(x[1] for x in STAB)),
                                           hors_domaine=int(sum(x[2] for x in STAB)),
                                           instables=[x[0] for x in STAB if not x[1]][:20])
    R["garde_fous"] = dict(R["bilan"])
    R["tous_les_garde_fous_tenus"] = bool(all(R["bilan"].values()))
    dit("== Bilan ==")
    for k, v in R["bilan"].items():
        dit(f"   {k} : {'tenu' if v else 'NON TENU'}")
    st = R["stabilite_de_tous_les_tirs"]
    dit(f"   stabilite (dt < 1/c_max verifiee apres coup sur chaque tir) : {st['tirs']} tirs, tous stables : {st['tous_stables']} ; "
        f"hors domaine : {st['hors_domaine']}")
    dit(f"   tous les garde-fous de l'etape 1 tenus : {R['tous_les_garde_fous_tenus']}")
    json.dump(propre(R), open(os.path.join(ICI, "etape1_resultats.json"), "w"), indent=1, ensure_ascii=False)
    open(os.path.join(ICI, "etape1_sortie.txt"), "w").write("\n".join(SORTIE) + "\n")


if __name__ == "__main__":
    main()
