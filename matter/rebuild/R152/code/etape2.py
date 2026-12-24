#!/usr/bin/env python3
"""Equipe S1 -- etape 2 du complement version 2 (section 5, point 2) : tirs impulsion seule des 40 configurations
(4 lois x 2 echelons x 5 niveaux de pertes) aux pas 1/12 et 1/24 ; mesures de la section 6 ; etats ; frequences de
la grille B (regle 0,3 ; 0,5 ; 0,7 de w_lim mesure, section 4) ; t0 de chaque cas des deux grilles.

AUCUNE SONDE : s = 0 dans tous les tirs. Sorties : etape2_table.json, etape2_sortie.txt, etape2_impulsions.npz
(tension de la cellule 267 de chaque tir, pour c_b du cas et l'ecart entre h_s et l'impulsion seule a l'etape 4).

Usage : python3 etape2.py [--processus 1|2]
"""
import argparse
import hashlib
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
import chaine as ch

PAS = (12, 24)
T0_IMPULSION = 30.0
T_FIN = T0_IMPULSION + ch.DUREE


def tir_impulsion(cfg, d):
    """Tir impulsion seule (s = 0) : t0 = 30, fin a t0 + 400, les 400 cellules enregistrees a chaque pas entier."""
    return sim.tir(dict(m=cfg["m"], r=cfg["r"], pertes=cfg["pertes"], Qb=cfg["Qb"], dt=1.0 / d, N=ch.N_CELLULES,
                        t0=T0_IMPULSION, t_fin=T_FIN, sonde=None, enregistre="toutes", bilans=None))


def cas_d_une_frequence(om, t0, ms, dt, R0, Rj):
    """Etat et fenetre d'un cas (configuration, frequence) a un pas, avec U et c_b0 mesures a ce pas."""
    sp = sim.Milieu(1.0, dt, R0, Rj).sonde(om)
    out = dict(v_p=sp["v_p"], k_p=sp["k_p"], gamma_p=sp["gamma_p"])
    if ms["etat"] is not None:
        out["etat"] = ms["etat"]
        return out
    U, cb0 = ms["U"], ms["cb0"]
    att = le.attendues(U, cb0, om, dt, R0, Rj, sp=sp)
    fen = le.fenetre(att, ch.PRISE)
    tau0 = ms["t_passage_prise"] + (t0 - T0_IMPULSION)
    ef = le.etat_fenetre(fen, tau0, dt, ch.n_enregistres(t0 + ch.DUREE, dt))
    out.update(etat=ef["etat"], motif=ef["motif"], raie_basse_absente=ef["raie_basse_absente"], w=att["w"],
               w_lim=att["w_lim"], w_sur_w_lim=att["w"] / att["w_lim"], n_g=fen["n_g"], T_f=fen["T_f"],
               battements=fen["battements"], n_echantillons=ef["n_echantillons"], tau0=tau0,
               fin_de_fenetre_moins_t0=(tau0 + 2.0 + fen["T_f"] - t0 if fen["T_f"] is not None else None),
               attendues=ch.resume_attendues(att))
    # pulsations attendues recalculees avec U des cellules 166 a 267 (rapportees pour chaque unite, section 6)
    U2 = ms.get("U_166_267")
    if U2:
        try:
            a2 = le.attendues(U2, cb0, om, dt, R0, Rj, sp=sp)
            out["avec_U_166_267"] = dict(U=U2, w=a2["w"], w_lim=a2["w_lim"],
                                         Omega_hi=a2["hi"]["Omega"] if a2["hi"] else None,
                                         Omega_lo=a2["lo"]["Omega"] if a2["lo"] else None,
                                         Omega_s=a2["s"]["Omega"] if a2["s"] else None)
        except Exception as exc:                                   # rapporte, sans effet sur l'etat
            out["avec_U_166_267"] = dict(U=U2, erreur=str(exc))
    return out


def configuration(cfg):
    """Les deux tirs d'une configuration, ses mesures, ses frequences et ses t0. Renvoie (table, V267 par pas, lignes)."""
    t_debut = time.time()
    m, r = cfg["m"], cfg["r"]
    cst, pc = ch.pertes_de(cfg)
    R0, Rj = pc["R0"], pc["Rj"]
    T = dict(id=cfg["id"], m=m, r=r, niveau=cfg["niveau"], pertes=cfg["pertes"], Qb=cfg["Qb"], realiste=cfg["realiste"],
             constantes={k: cst[k] for k in ("V2", "Q2", "I2", "U_saut", "c2", "V_h", "E2", "Omega_s", "bande")},
             R0=R0, Rj=list(map(float, Rj)), A=pc["A"], pas={}, grilles={})
    v267, mes, enr = {}, {}, {}
    for d in PAS:
        o = tir_impulsion(cfg, d)
        ms = me.mesure_impulsion(o["t"], o["V"], o["cellules"], m, cst["U_saut"], prise=ch.PRISE, hors_domaine=o["hors_domaine"],
                                 stable=o["stable"], t0=T0_IMPULSION, V_max=o["V_max"], V_min=o["V_min"])
        ms.update(stable=bool(o["stable"]), hors_domaine=bool(o["hors_domaine"]), c_max=float(o["c_max"]),
                  c_max_dt=float(o["c_max"]) / d, t_arret=o["t_arret"])
        v = o["V"][:, ch.PRISE]
        ms["V267_max"], ms["V267_final"] = float(np.nanmax(v)), float(v[-1])
        if ms.get("palier"):
            ms["palier_sur_V2"] = ms["palier"]["palier"] / cst["V2"]
        if ms.get("U"):
            ms["U_sur_U_saut"] = ms["U"] / cst["U_saut"]
        v267[d], mes[d], enr[d] = v.copy(), ms, o["t"]
        T["pas"][str(d)] = ms
    ms12 = mes[12]
    # ---- frequences : grille A (critere gele) ; grille B (regle sur l'impulsion seule au pas 1/12, ou nominales)
    gB = dict(fractions=list(ch.FRACTIONS_B))
    if ms12["etat"] is None:
        wlim, omB = le.sondes_grille_B(ms12["U"], ms12["cb0"], 1 / 12, R0, Rj, ch.FRACTIONS_B)
        gB.update(regle="mesuree : w = 0,3 ; 0,5 ; 0,7 fois w_lim0 (U et c_b0 de l'impulsion seule, pas 1/12, pertes comprises)",
                  w_lim0=wlim, omegas=list(omB))
    else:
        gB.update(regle=f"nominale (configuration « {ms12['etat']} ») : valeurs imprimees de la section 4, employees telles quelles",
                  w_lim0=None, omegas=list(ch.NOMINALES_B[(m, r)]))
    gB["nominales_imprimees"] = list(ch.NOMINALES_B[(m, r)])
    wn, on = le.sondes_grille_B(cst["U_saut"], cst["c2"], 1 / 12)
    gB["nominales_recalculees_sans_pertes"] = dict(w_lim=wn, omegas=list(on))
    gA = dict(regle="critere gele : 0,40 ; 0,66 ; 0,90", omegas=list(ch.GRILLE_A))
    Tf_max = {}
    for nom, g in (("A", gA), ("B", gB)):
        g["frequences"] = []
        for om in g["omegas"]:
            # t0 = (1/6) x entier le plus proche de 6 (N/v_p + 60), v_p au pas de la grille, pertes comprises ;
            # calcule une fois au pas 1/12 et repris tel quel au pas 1/24
            sp12 = sim.Milieu(1.0, 1 / 12, R0, Rj).sonde(om)
            t0 = sim.horaire_t0(ch.N_CELLULES, sp12["v_p"])
            f = dict(omega_p=om, t0=t0, pas={})
            for d in PAS:
                f["pas"][str(d)] = cas_d_une_frequence(om, t0, mes[d], 1.0 / d, R0, Rj)
            g["frequences"].append(f)
        for d in PAS:
            tf = [f["pas"][str(d)].get("T_f") for f in g["frequences"]]
            tf = [x for x in tf if x is not None and x > 0]
            Tf_max[(nom, d)] = max(tf) if tf else None
            g[f"n_lisibles_pas_{d}"] = sum(1 for f in g["frequences"] if f["pas"][str(d)].get("etat") == "lisible")
        T["grilles"][nom] = g
    # ---- passages par le niveau : du premier a la fin de la plus longue fenetre de lecture de la configuration
    for d in PAS:
        ms = mes[d]
        if ms.get("V_h") is None or ms.get("t_passage_prise") is None:
            continue
        tfs = [x for x in (Tf_max[("A", d)], Tf_max[("B", d)]) if x is not None]
        det = {}
        for nom in ("A", "B"):
            x = Tf_max[(nom, d)]
            det[nom] = None if x is None else me.passages_par_le_niveau(enr[d], v267[d], ms["V_h"], ms["t_passage_prise"] + 2.0 + x)
        ms["plus_longue_fenetre"] = max(tfs) if tfs else None
        ms["passages_jusqu_a_la_fin_de_la_plus_longue_fenetre"] = (
            me.passages_par_le_niveau(enr[d], v267[d], ms["V_h"], ms["t_passage_prise"] + 2.0 + max(tfs)) if tfs else None)
        ms["passages_par_grille"] = det
    T["secondes"] = time.time() - t_debut
    return T, v267


def _f(x, fmt="{:.6f}"):
    return "-" if x is None else fmt.format(x)


def lignes_de(T):
    L = []
    for d in PAS:
        ms = T["pas"][str(d)]
        s = f"{T['id']:<28} pas 1/{d} : "
        if ms.get("U") is None:
            s += f"etat « {ms['etat']} » ({ms.get('motif')}) ; V_max = {ms['V_max']:.4f} ; stable {ms['stable']}"
            if ms.get("dernier_U_franchi_partout"):
                s += f" ; dernier U au niveau franchi partout {ms['dernier_U_franchi_partout']:.4f}, droite : {_f(ms.get('U_rendu'), '{:.4f}')}"
            L.append(s)
            continue
        pal = ms.get("palier") or {}
        s += (f"etat {('« ' + ms['etat'] + ' »') if ms['etat'] else 'bord et horizon'} ; U = {ms['U']:.6f} (U/U_saut = {ms['U_sur_U_saut']:.4f} ; "
              f"64-165 {_f(ms.get('U_64_165'))}, 166-267 {_f(ms.get('U_166_267'))}, 267-389 {_f(ms.get('U_267_389'))}, trois prises "
              f"{_f(ms.get('U_trois_prises'))} ; ecart des moities {_f(ms.get('ecart_U_moities'), '{:+.4%}')}) ; V_h = {ms['V_h']:.6f} ; "
              f"kappa = {ms['kappa']:.6f} (min {ms['kappa_min']:.4f}, max {ms['kappa_max']:.4f}, cellule 267 {ms['kappa_267']:.4f} ; T_H = {ms['T_H']:.5f}) ; "
              f"c_b0 = {_f(ms.get('cb0'))} ; palier {_f(pal.get('palier'), '{:.5f}')} ({_f(ms.get('palier_sur_V2'), '{:.4f}')} V2), derive "
              f"{_f(pal.get('derive'), '{:+.5f}')}, demi-excursion {_f(pal.get('demi_excursion'), '{:.4f}')} ; V de {ms['V_min']:.4f} a {ms['V_max']:.4f} "
              f"({ms['V_max'] / T['constantes']['V2']:.3f} V2) ; passage a 267 : t = {ms['t_passage_prise']:.4f} ; passages par V_h : "
              f"{ms.get('passages_jusqu_a_la_fin_de_la_plus_longue_fenetre')} jusqu'a la fin de la plus longue fenetre "
              f"({_f(ms.get('plus_longue_fenetre'), '{:.1f}')}), {ms['passages_jusqu_a_la_fin_du_tir']} jusqu'a la fin du tir ; "
              f"c_max dt = {ms['c_max_dt']:.4f}, stable {ms['stable']} ; {ms['tours']} tours, {ms['abaissements']} abaissements")
        L.append(s)
    for nom in ("A", "B"):
        g = T["grilles"][nom]
        s = f"{'':<28} grille {nom}" + (f" ({g['regle'].split(' :')[0]}" + (f", w_lim0 = {g['w_lim0']:.5f})" if g.get("w_lim0") else ")") if nom == "B" else "") + " : "
        morceaux = []
        for f in g["frequences"]:
            c = f["pas"]["12"]
            x = f"omega_p = {f['omega_p']:.4f}, t0 = {f['t0']:.4f}, {c['etat']}"
            if c.get("T_f") is not None:
                b = c["battements"]
                x += (f" (w/w_lim = {c['w_sur_w_lim']:.3f}, T_f = {c['T_f']:.1f}, battements "
                      + " / ".join(f"{b[k]:.2f}" for k in ("hi_lo", "hi_s", "s_lo") if k in b) + ")")
                if c.get("motif"):
                    x += f" [{c['motif']}]"
            c24 = f["pas"]["24"]
            if c24.get("etat") != c.get("etat"):
                x += f" ; AU PAS 1/24 : {c24.get('etat')}"
            morceaux.append(x)
        L.append(s + " | ".join(morceaux))
    return L


def _travail(cfg):
    T, v = configuration(cfg)
    return T, v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--processus", type=int, default=1, choices=(1, 2))
    args = ap.parse_args()
    t_debut = time.time()
    cfgs = ch.configurations()
    if args.processus == 2:
        import multiprocessing as mp
        with mp.Pool(2) as pool:
            res = pool.map(_travail, cfgs, chunksize=1)
    else:
        res = [_travail(c) for c in cfgs]
    S = []

    def dit(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        S.append(s)

    emp = {f: hashlib.sha256(open(os.path.join(ICI, f), "rb").read()).hexdigest()
           for f in ("sim.py", "mesures.py", "lecture.py", "chaine.py", "etape2.py")}
    dit("Equipe S1 -- etape 2 du complement version 2 : impulsion seule (AUCUNE SONDE), 40 configurations, pas 1/12 et 1/24.")
    dit("t0 = 30, fin du tir a 430 ; mesures de la section 6 ; etats ; frequences de la grille B ; t0 de chaque cas.")
    dit("Les nombres comptes « jusqu'a la fin du tir » peuvent contenir le retour du bout de ligne (section 3.3).")
    dit("empreintes SHA-256 : " + " ; ".join(f"{k} {v[:16]}" for k, v in emp.items()))
    dit("")
    table = dict(empreintes=emp, configurations={}, ordre=[c["id"] for c in cfgs])
    garde = {}
    for cfg, (T, v) in zip(cfgs, res):
        table["configurations"][cfg["id"]] = T
        for d in PAS:
            garde[f"{cfg['id']}__pas{d}"] = v[d]
        for l in lignes_de(T):
            dit(l)
    # ---- resume
    dit("")
    dit("== Resume ==")
    for d in PAS:
        etats = {}
        for T in table["configurations"].values():
            e = T["pas"][str(d)]["etat"] or "bord et horizon"
            etats[e] = etats.get(e, 0) + 1
        dit(f"   pas 1/{d} : etats des 40 configurations : " + " ; ".join(f"{k} : {v}" for k, v in sorted(etats.items())))
    for nom in ("A", "B"):
        for r in ch.ECHELONS:
            L = []
            for T in table["configurations"].values():
                if T["realiste"] and T["r"] == r:
                    L.append(f"m = {T['m']}, Qb = {T['Qb']} : {T['grilles'][nom]['n_lisibles_pas_12']}")
            dit(f"   grille {nom}, echelon {ch.nom_echelon(r)}, unites realistes, frequences lisibles sur 3 (pas 1/12) : " + " ; ".join(L))
        n3 = sum(1 for T in table["configurations"].values() if T["realiste"] and T["grilles"][nom]["n_lisibles_pas_12"] == 3)
        dit(f"   grille {nom} : unites realistes a trois frequences lisibles : {n3} sur 16")
    instables = [f"{T['id']} pas 1/{d}" for T in table["configurations"].values() for d in PAS
                 if not T["pas"][str(d)]["stable"] or T["pas"][str(d)]["hors_domaine"]]
    dit(f"   tirs instables ou hors domaine : {len(instables)}" + (" : " + " ; ".join(instables) if instables else ""))
    # ecart des sondes nominales recalculees aux valeurs imprimees
    pire = max(abs(a - b) for T in table["configurations"].values()
               for a, b in zip(T["grilles"]["B"]["nominales_recalculees_sans_pertes"]["omegas"], T["grilles"]["B"]["nominales_imprimees"]))
    dit(f"   sondes nominales de la grille B recalculees (pas 1/12, sans pertes) contre les valeurs imprimees : plus grand ecart {pire:.1e}")
    # mouvement de U, kappa, c_b0 entre les deux pas
    mv = []
    for T in table["configurations"].values():
        a, b = T["pas"]["12"], T["pas"]["24"]
        if a.get("U") and b.get("U") and a.get("cb0") and b.get("cb0"):
            mv.append((abs(b["U"] / a["U"] - 1), abs(b["kappa"] / a["kappa"] - 1), abs(b["cb0"] / a["cb0"] - 1), T["id"]))
    if mv:
        dit(f"   entre les pas 1/12 et 1/24 ({len(mv)} configurations mesurees aux deux pas) : U bouge de {max(x[0] for x in mv):.2e} au plus, "
            f"kappa de {max(x[1] for x in mv):.2e} (pire : {max(mv, key=lambda x: x[1])[3]}), c_b0 de {max(x[2] for x in mv):.2e}")
    table["secondes"] = time.time() - t_debut
    dit(f"   cout : {table['secondes']:.0f} s pour 80 tirs et leurs mesures ({args.processus} processus)")
    json.dump(ch.propre(table), open(os.path.join(ICI, "etape2_table.json"), "w"), indent=1, ensure_ascii=False)
    np.savez_compressed(os.path.join(ICI, "etape2_impulsions.npz"), **garde)
    open(os.path.join(ICI, "etape2_sortie.txt"), "w").write("\n".join(S) + "\n")


if __name__ == "__main__":
    main()
