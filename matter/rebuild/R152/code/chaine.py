#!/usr/bin/env python3
"""Equipe S1 -- chaine commune de l'etape 4 (complement version 2, sections 4 a 9) : grilles, tirs d'un cas,
lecture stricte et toleree, conditions a, b, c, d, controle 3, unite de jugement.

La meme fonction lire_configuration sert la ligne a diodes (etape4.py), le temoin positif a front impose et les
signaux de synthese (essais) : seule la « source » des tirs change.

    LOIS, ECHELONS, NIVEAUX, configurations(), ident()      les 40 configurations
    GRILLE_A, NOMINALES_B                                    frequences fixees (section 4)
    lire_configuration(desc, source)                         tirs + lectures d'une configuration a un pas
    unite_de(res, ...)                                       unite de jugement pour regle.py
"""
import math
import numpy as np

import sim
import lecture as le
import mesures as me

LOIS = (0.5, 0.75, 1, 1.5)
ECHELONS = (4 / 9, 0.64)
NIVEAUX = (("sans_pertes", "aucune", None), ("racine_Qb200", "racine", 200), ("racine_Qb100", "racine", 100),
           ("constante_Qb200", "constante", 200), ("constante_Qb100", "constante", 100))
GRILLE_A = (0.40, 0.66, 0.90)
FRACTIONS_B = (0.3, 0.5, 0.7)
# section 4, grille B : sondes nominales (calculees sans pertes, employees telles quelles si la configuration est
# sans bord, sans horizon ou non mesuree)
NOMINALES_B = {(0.5, 4 / 9): (0.1812, 0.2988, 0.4118), (0.75, 4 / 9): (0.2258, 0.3697, 0.5051),
               (1, 4 / 9): (0.2518, 0.4104, 0.5573), (1.5, 4 / 9): (0.2804, 0.4543, 0.6127),
               (0.5, 0.64): (0.1558, 0.2559, 0.3511), (0.75, 0.64): (0.1759, 0.2877, 0.3924),
               (1, 0.64): (0.1868, 0.3047, 0.4143), (1.5, 0.64): (0.1983, 0.3224, 0.4368)}
N_CELLULES, PRISE, DUREE = 400, 267, 400.0
PHASES = ("sin", "cos")
ETATS_SANS_LECTURE = ("pas de bord", "pas d'horizon", "bord non mesure")


def nom_echelon(r):
    return "4sur9" if abs(r - 4 / 9) < 1e-12 else "0.64"


def ident(m, r, niveau):
    return f"m{m}_r{nom_echelon(r)}_{niveau}"


def configurations():
    """Les 40 configurations : 4 lois x 2 echelons x 5 niveaux de pertes."""
    out = []
    for r in ECHELONS:
        for m in LOIS:
            for niveau, pertes, Qb in NIVEAUX:
                out.append(dict(id=ident(m, r, niveau), m=m, r=r, niveau=niveau, pertes=pertes, Qb=Qb,
                                realiste=(pertes == "racine")))
    return out


def pertes_de(cfg):
    """R0, Rj de la configuration (Omega_s nominal du tableau 3.6, fixe avant le tir)."""
    cst = sim.constantes(cfg["m"], cfg["r"])
    pc = sim.pertes_coef(cfg["pertes"], cfg["Qb"], cst["Omega_s"])
    return cst, pc


def n_enregistres(t_fin, dt):
    return int(math.ceil(t_fin / dt - 1e-9)) + 1


def propre(x):
    """Pour json : retire les tableaux de travail, convertit les types numpy."""
    if isinstance(x, dict):
        return {str(k): propre(v) for k, v in x.items() if k not in ("raies", "p", "M", "g", "residu", "sonde_obj")}
    if isinstance(x, (list, tuple)):
        return [propre(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, complex):
        return [x.real, x.imag]
    if isinstance(x, float) and not math.isfinite(x):
        return None if x != x else ("inf" if x > 0 else "-inf")
    return x


def _onde(o):
    return None if o is None else {k: o[k] for k in ("k", "Omega", "gamma", "v", "beta", "F")}


def resume_attendues(att):
    return dict(cb=att["cb"], w=att["w"], w_lim=att["w_lim"], k_c=att["k_c"], hi=_onde(att["hi"]), lo=_onde(att["lo"]),
                s=_onde(att["s"]))


def conditions(ws, cas, lisibles, kappa, ds=None, avec_d=True):
    """Conditions a, b, c, d d'une lecture (stricte ou toleree) sur les trois frequences.
    cas[i] : lecture a deux phases de la frequence i (ou None) ; ds[i] : condition d du cas (ou None)."""
    parts = [c["part"] if c else None for c in cas]
    Rs = [c.get("R") if c else None for c in cas]
    sa, pa = le.condition_a(parts, lisibles)
    sb, dr = le.condition_b(ws, Rs, lisibles)
    sc, x = le.condition_c(dr, kappa)
    out = dict(a=sa, part_min=pa, parts=parts, b=sb, R=Rs, c=sc, T_sur_TH=x)
    TH = kappa / (2 * math.pi) if kappa else None
    if dr:
        T0r = dr["T0"] / TH if TH else None
        out.update(ecart_b_max=dr["ecart_max"], ecarts_b=dr["ecarts"], prefacteur=dr["prefacteur"], T=dr["T"], pente=dr["pente"],
                   T0_sur_TH=T0r, ecart_b_max_origine=dr["ecart_max_origine"], ecarts_b_origine=dr["ecarts_origine"],
                   niveau_de_la_loi_tenu=bool(dr["pente_origine"] < 0 and dr["ecart_max_origine"] <= 0.15
                                              and T0r is not None and 0.85 <= T0r <= 1.15))
    if not avec_d:
        out["d"] = "sans objet"
    elif not (len(lisibles) == 3 and all(lisibles)):
        out["d"] = "non evaluable"
    else:
        ds = ds or [None] * 3
        out["d"] = "tenue" if all(d is not None and d["tenue"] for d in ds) else "non tenue"
        out["lambda_max"] = max((d["lam"] for d in ds if d), default=None)
        out["K_max"] = max((d["K"] for d in ds if d), default=None)
    # donnees des mentions d'un OUI (section 9)
    bs = [c["basse_sur_residu"] for c, l in zip(cas, lisibles) if l and c and "basse_sur_residu" in c]
    pt = [c["part_translation_au_denominateur"] for c, l in zip(cas, lisibles) if l and c]
    out["basse_sur_residu_min"] = min(bs) if bs else None
    out["part_translation_au_denominateur_min"] = min(pt) if pt else None
    return out


def _d_du_cas(dph):
    """Condition d du cas : la moins favorable des deux phases (lambda et K les plus grands)."""
    if any(d is None for d in dph.values()):
        return None
    lam = max(d["lam"] for d in dph.values())
    K = max(d["K"] for d in dph.values())
    out = dict(lam=lam, K=K, lams=[d["lam"] for d in dph.values()], Ks=[d["K"] for d in dph.values()],
               tenue=bool(lam <= 0.05 and K <= 300.0),
               K_sans_bande=max(d["K_sans_bande"] for d in dph.values()))
    for cle in ("K_a_1e-3", "V_max_sur_A_lo"):
        v = [d[cle] for d in dph.values() if d.get(cle) is not None]
        if v:
            out[cle] = max(v)
    return out


def lire_configuration(desc, source):
    """Tirs et lectures d'une configuration a un pas de temps.

    desc : dict
      nom, m (None : ligne lineaire), dt, R0, Rj
      etat          etat de la configuration etabli sur l'impulsion seule (None : bord et horizon mesures)
      U, cb0, kappa mesures sur l'impulsion seule (ou nominaux pour un front impose)
      tau0_de_t0    fonction t0 -> origine tau = 0 du cas (passage du bord a la prise)
      frequences    liste de dict(omega_p, t0)
      imp           None, ou dict(t, v, t_passage) : impulsion seule a la prise (meme pas), pour c_b du cas
                    et pour l'ecart entre h_s et l'impulsion seule
      condition_d   bool (faux : sans objet)
    source : objet avec tir(i, omega_p, t0, phase, s) -> dict(V, stable, hors_domaine, V_max) et, facultatif,
             clos(i) appele quand les tirs de la frequence i sont faits (ecriture du npz du cas).
    """
    dt, R0, Rj = desc["dt"], desc.get("R0", 0.0), desc.get("Rj")
    m = desc.get("m")
    U, cb0, kappa = desc.get("U"), desc.get("cb0"), desc.get("kappa")
    avec_d = desc.get("condition_d", True)
    res = dict(nom=desc.get("nom"), dt=dt, etat=desc.get("etat"), U=U, cb0=cb0, kappa=kappa,
               T_H=(kappa / (2 * math.pi) if kappa else None), frequences=[])
    clos = getattr(source, "clos", None)

    def tirs_du_cas(i, om, t0, amplitudes):
        V = {ph: {} for ph in PHASES}
        info = dict(n=0, tous_stables=True, hors_domaine=False, V_max=0.0)
        for ph in PHASES:
            for a in amplitudes:
                for s in (a, -a):
                    o = source.tir(i, om, t0, ph, s)
                    V[ph][s] = np.asarray(o["V"], float)
                    info["n"] += 1
                    info["tous_stables"] = info["tous_stables"] and bool(o["stable"])
                    info["hors_domaine"] = info["hors_domaine"] or bool(o["hors_domaine"])
                    info["V_max"] = max(info["V_max"], float(o.get("V_max", 0.0)))
        if clos:
            clos(i)
        return V, info

    # ---- configuration sans bord, sans horizon ou non mesuree : les douze tirs sont faits et gardes, rien n'est lu
    if res["etat"] in ETATS_SANS_LECTURE:
        for i, f in enumerate(desc["frequences"]):
            _, info = tirs_du_cas(i, f["omega_p"], f["t0"], (1, 2, 10))
            res["frequences"].append(dict(omega_p=f["omega_p"], t0=f["t0"], etat=res["etat"], tirs=info, lisible=False))
        res.update(n_lisibles=0, stricte=None, toleree=None, controle3=[None] * len(desc["frequences"]), R=[None] * 3)
        return res

    M_repos = sim.Milieu(1.0, dt, R0, Rj)
    arr0 = le.arriere(U, cb0, dt, R0, Rj)
    res["w_lim"] = arr0["w_lim"]
    imp = desc.get("imp")
    donnees, lisibles, ws = [], [], []
    for i, f in enumerate(desc["frequences"]):
        om, t0 = f["omega_p"], f["t0"]
        sp = M_repos.sonde(om)
        att0 = le.attendues(U, cb0, om, dt, R0, Rj, arr=arr0, sp=sp)
        fen = le.fenetre(att0, PRISE)
        tau0 = desc["tau0_de_t0"](t0)
        n_rec = n_enregistres(t0 + DUREE, dt)
        ef = le.etat_fenetre(fen, tau0, dt, n_rec)
        Tf = fen["T_f"]
        absente = ef["raie_basse_absente"]
        fr = dict(omega_p=om, t0=t0, tau0=tau0, w=att0["w"], w_sur_w_lim=att0["w"] / arr0["w_lim"], v_p=sp["v_p"], k_p=sp["k_p"],
                  gamma_p=sp["gamma_p"], n_g=fen["n_g"], T_f=Tf, battements=fen["battements"], etat=ef["etat"],
                  motif=ef["motif"], n_echantillons=ef["n_echantillons"], raie_basse_absente=absente,
                  fin_de_fenetre_moins_t0=(tau0 + 2.0 + Tf - t0 if Tf is not None else None),
                  attendues_cb0=resume_attendues(att0), phases={})
        # ---- tirs : douze, ou s = +-1 seulement si la raie basse est absente (section 4)
        V, info = tirs_du_cas(i, om, t0, (1,) if absente else (1, 2, 10))
        fr["tirs"] = info
        if info["hors_domaine"] or not info["tous_stables"]:
            fr["etat_de_fenetre"] = fr["etat"]
            fr["etat"] = "hors domaine" if info["hors_domaine"] else "tir instable"
            fr["motif"] = "un tir avec sonde du cas est hors domaine ou instable : aucune lecture"
            fr["lisible"] = False
            res["frequences"].append(fr)
            donnees.append(None)
            lisibles.append(False)
            ws.append(att0["w"])
            continue
        hd = {ph: {a: 0.5 * (V[ph][a] - V[ph][-a]) for a in V[ph] if a > 0} for ph in PHASES}
        hs = {ph: {a: 0.5 * (V[ph][a] + V[ph][-a]) for a in V[ph] if a > 0} for ph in PHASES}
        # ---- c_b du cas : meme moyenne que c_b0, sur la fenetre du cas, impulsion seule ; la fenetre n'est pas recalculee
        cb_cas = cb0
        if imp is not None and Tf is not None and Tf > 0:
            c = me.cb_du_cas(imp["t"], imp["v"], m, imp["t_passage"], Tf)
            cb_cas = c if c is not None else None
        fr["cb_cas"] = cb_cas
        att_c = None
        if cb_cas is not None and ef["ajustable"]:
            att_c = le.attendues(U, cb_cas, om, dt, R0, Rj, sp=sp)
            if absente:
                att_c = dict(att_c, lo=None)          # quatre colonnes : la fenetre et l'etat sont ceux de c_b0
            elif att_c["lo"] is None or att_c["hi"] is None or att_c["s"] is None:
                fr["note_stricte"] = "avec c_b du cas la raie basse (ou une autre onde) n'existe plus : pas de lecture stricte"
                att_c = None
            if att_c is not None and (att_c["hi"] is None or att_c["s"] is None):
                att_c = None
        fr["cb_cas_sur_cb0"] = cb_cas / cb0 if cb_cas else None
        fr["attendues_cb_cas"] = resume_attendues(att_c) if att_c else None
        fr["part_a_blanc"] = le.part_a_blanc(att_c, Tf, dt, tau0) if (att_c and not absente) else None
        p_fen = le.indices(tau0, Tf, dt, n_rec)[0] if ef["a_une_fenetre"] else None
        lect, dph = {}, {}
        for ph in PHASES:
            d = dict(h_s_max=float(np.abs(hs[ph][1]).max()))
            l = le.lire(hd[ph][1], hs[ph][1], tau0, att_c, Tf, dt) if att_c else None
            lect[ph] = l
            d["stricte"] = l
            if p_fen is not None and not absente:
                d["lambda2"] = le.lambda_rms(hd[ph][2], 2.0, hd[ph][1], p_fen)          # controle 3
            dph[ph] = None
            if l is not None and not absente and avec_d:
                dph[ph] = le.condition_d(hd[ph][10], hs[ph][10], hd[ph][1], tau0, att_c, Tf, dt, hs1=hs[ph][1],
                                         V_max=info["V_max"])
                d["d_stricte"] = dph[ph]
            if imp is not None and p_fen is not None:
                k = int(round((t0 - 30.0) / dt))
                q = p_fen - k
                if q[0] >= 0 and q[-1] < len(imp["v"]):
                    e = hs[ph][1][p_fen] - np.asarray(imp["v"])[q]
                    d["ecart_hs_impulsion_seule_efficace"] = float(np.sqrt(np.mean(e ** 2)))
                    d["ecart_hs_impulsion_seule_sur_hd_efficace"] = float(np.sqrt(np.mean(e ** 2) / np.mean(hd[ph][1][p_fen] ** 2)))
            fr["phases"][ph] = d
        fr["stricte"] = le.lire_cas_deux_phases(lect["sin"], lect["cos"])
        l2 = [fr["phases"][ph].get("lambda2") for ph in PHASES]
        fr["lambda2"] = max(l2) if all(x is not None for x in l2) else None
        fr["controle3"] = None if fr["lambda2"] is None else bool(fr["lambda2"] <= 0.01)
        fr["d_stricte"] = _d_du_cas(dph) if (avec_d and not absente) else None
        fr["lisible"] = ef["etat"] == "lisible"
        res["frequences"].append(fr)
        donnees.append(dict(hd=hd, hs=hs, tau0=tau0, Tf=Tf, om=om, sp=sp, V_max=info["V_max"]))
        lisibles.append(fr["lisible"])
        ws.append(att0["w"])

    n3 = len(lisibles) == 3
    res["n_lisibles"] = int(sum(lisibles))
    res["w"] = ws
    cas_s = [fr.get("stricte") if fr.get("lisible") else None for fr in res["frequences"]]
    res["stricte"] = conditions(ws, cas_s, lisibles, kappa, [fr.get("d_stricte") for fr in res["frequences"]], avec_d)
    res["controle3"] = [fr.get("controle3") for fr in res["frequences"]]
    res["lambda2"] = [fr.get("lambda2") for fr in res["frequences"]]
    res["R"] = [(fr.get("stricte") or {}).get("R") for fr in res["frequences"]]

    # ---- lecture toleree : une seule vitesse c_b' pour les frequences lisibles et les deux phases (h_d(1))
    tirs_tol = []
    for i, (d, lis) in enumerate(zip(donnees, lisibles)):
        if lis and d is not None:
            for ph in PHASES:
                tirs_tol.append(dict(hd=d["hd"][ph][1], hs=d["hs"][ph][1], tau0=d["tau0"], Tf=d["Tf"], omega_p=d["om"],
                                     sonde=d["sp"], i=i, phase=ph))
    if not tirs_tol:
        res["toleree"] = None
        return res
    tol = le.lecture_toleree(tirs_tol, U, cb0, dt, R0, Rj)
    if not tol["lectures"]:
        res["toleree"] = dict(a="non tenue", b="non evaluable", c="non evaluable", d="non evaluable", au_bord=True,
                              cb_prime=None, motif=tol.get("motif"))
        return res
    cas_t, d_t = [None] * len(lisibles), [None] * len(lisibles)
    for i, (d, lis) in enumerate(zip(donnees, lisibles)):
        if not lis or d is None:
            continue
        ll = {tr["phase"]: (l, a) for tr, l, a in zip(tirs_tol, tol["lectures"], tol["attendues"]) if tr["i"] == i}
        cas_t[i] = le.lire_cas_deux_phases(ll["sin"][0], ll["cos"][0])
        fr = res["frequences"][i]
        fr["toleree"] = cas_t[i]
        fr["attendues_cb_prime"] = resume_attendues(ll["sin"][1])
        if avec_d and all(ll[ph][0] is not None for ph in PHASES):
            dd = {ph: le.condition_d(d["hd"][ph][10], d["hs"][ph][10], d["hd"][ph][1], d["tau0"], ll[ph][1], d["Tf"], dt,
                                     hs1=d["hs"][ph][1], V_max=d["V_max"]) for ph in PHASES}
            d_t[i] = _d_du_cas(dd)
            fr["d_toleree"] = d_t[i]
    res["toleree"] = conditions(ws, cas_t, lisibles, kappa, d_t, avec_d)
    res["toleree"].update(cb_prime=tol["cb_prime"], cb_prime_sur_cb0=tol["rapport"], au_bord=tol["au_bord"],
                          objectif=tol["objectif"], objectif_a_cb0=tol["objectif_a_cb0"],
                          valeurs_ecartees=tol["valeurs_ecartees"])
    return res


def unite_de(res, nom=None, m=None, r=None, Qb=None, ecart_U_moities=None):
    """Unite de jugement (pour regle.py) tiree du resultat de lire_configuration a un pas."""
    def statuts(c):
        if c is None:
            return None
        d = {k: c.get(k) for k in "abcd"}
        if c.get("au_bord"):
            d["au_bord"] = True
        return d
    t = res.get("toleree") or {}
    return dict(nom=nom or res.get("nom"), m=m, r=r, Qb=Qb, etat=res.get("etat"), n_lisibles=res.get("n_lisibles", 0),
                stricte=statuts(res.get("stricte")), toleree=statuts(res.get("toleree")),
                controle3=list(res.get("controle3") or []), R=list(res.get("R") or []),
                mentions=dict(niveau_de_la_loi_tenu=bool(t.get("niveau_de_la_loi_tenu", False)),
                              basse_sur_residu_min=t.get("basse_sur_residu_min"),
                              part_translation_au_denominateur_min=t.get("part_translation_au_denominateur_min"),
                              ecart_U_moities=ecart_U_moities))
