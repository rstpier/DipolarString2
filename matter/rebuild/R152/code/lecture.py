#!/usr/bin/env python3
"""Equipe S1 -- lecture des raies (complement version 2, sections 7 et 8 ; precisions 4), ecrite depuis le complement seul.

Version 2 : colonne de translation omise si la valeur efficace de la derivee de h_s est sous 1e-9 fois celle de
h_d sur la fenetre (difference centree calculee sur tout l'enregistrement puis restreinte) ; etat « fenetre trop
courte » pour T_f <= 0, moins de 14 echantillons ou fenetre qui depasse l'enregistrement (jamais tronquee), y
compris pour un cas « raie basse absente » ; condition d completee des nombres rapportes a cote.

    arriere, attendues      7.1  frequences attendues (relation 3.5, pertes et pas compris)
    sondes_grille_B         regle de la grille B (w = fraction de w_lim)
    fenetre, indices        7.2  fenetre, battements, etat
    part_a_blanc            7.2  part a blanc
    lire                    7.3  lecture stricte d'un tir (une phase)
    lecture_toleree         7.4  une seule vitesse c_b' commune
    condition_a ... _d      8    les quatre conditions ; lambda_rms (controle 3 et condition d)
    lire_cas_deux_phases    section 5 : R moyenne des deux phases, part la moins favorable
"""
import math
import numpy as np
from sim import Milieu, _racine

PHI = 0.5 * (math.sqrt(5.0) - 1.0)
SEUIL_BATTEMENTS = dict(hi_lo=2.0, hi_s=0.65, s_lo=1.2)


# ------------------------------------------------------------------ 7.1 frequences attendues
def _minimum(g, a, b, n=240, tol=1e-10):
    ks = np.linspace(a, b, n)
    v = [g(k) for k in ks]
    i = int(np.argmin(v))
    lo, hi = ks[max(i - 1, 0)], ks[min(i + 1, n - 1)]
    x1, x2 = hi - PHI * (hi - lo), lo + PHI * (hi - lo)
    f1, f2 = g(x1), g(x2)
    while hi - lo > tol:
        if f1 < f2:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - PHI * (hi - lo)
            f1 = g(x1)
        else:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + PHI * (hi - lo)
            f2 = g(x2)
    return 0.5 * (lo + hi)


def arriere(U, cb, dt, R0=0.0, Rj=None):
    """Milieu derriere le bord (C = 1/cb^2) : k_c, w_lim, porteuse k_s. g(k) = U k - Omega(k)."""
    M = Milieu(1.0 / cb ** 2, dt, R0, Rj)
    kmax = math.pi - 1e-9
    if dt * cb >= 1.0:
        kmax = min(kmax, 2.0 * math.asin(1.0 / (dt * cb)) - 1e-9)
    g = lambda k: U * k - M.Omega(k)
    # le petit maximum positif et la racine pres de k = 0,001 (reseau en racine) ne sont pas retenus
    kc = _minimum(g, 0.02, kmax)
    wlim = -g(kc)
    ks = _racine(g, kc, kmax) if (wlim > 0 and g(kmax) > 0) else None
    return dict(M=M, g=g, k_c=kc, w_lim=wlim, k_s=ks, kmax=kmax, U=U, cb=cb, dt=dt)


def _onde(arr, k, sp):
    M, U, cb, dt = arr["M"], arr["U"], arr["cb"], arr["dt"]
    Om, gam, v = M.mode(k)
    beta = (gam / v - sp["gamma_p"] / sp["v_p"]) / (1.0 / v - 1.0 / U)
    F = abs(U - v) * math.cos(Om * dt / 2.0) / (2.0 * cb * math.sin(k / 2.0))
    return dict(k=k, Omega=Om, gamma=gam, v=v, beta=beta, F=F)


def attendues(U, cb, omega_p, dt, R0=0.0, Rj=None, arr=None, sp=None):
    """Sonde au repos (C = 1) et les trois ondes derriere le bord. 'lo' vaut None si w >= w_lim."""
    if sp is None:
        sp = Milieu(1.0, dt, R0, Rj).sonde(omega_p)
    if arr is None:
        arr = arriere(U, cb, dt, R0, Rj)
    w = U * sp["k_p"] - omega_p
    g, kc, ks, kmax = arr["g"], arr["k_c"], arr["k_s"], arr["kmax"]
    out = dict(U=U, cb=cb, dt=dt, omega_p=omega_p, sonde=sp, w=w, k_c=kc, w_lim=arr["w_lim"], hi=None, lo=None, s=None)
    if ks is None:
        return out
    out["s"] = _onde(arr, ks, sp)
    if g(kmax) > w:
        out["hi"] = _onde(arr, _racine(lambda k: g(k) - w, ks, kmax), sp)
    if w < arr["w_lim"]:
        out["lo"] = _onde(arr, _racine(lambda k: g(k) + w, kc, ks), sp)
    return out


def pulsation_de_w(U, w_cible, dt, R0=0.0, Rj=None):
    """Pulsation de sonde dont la pulsation vue du bord, w = U k_p - omega_p, vaut w_cible."""
    M = Milieu(1.0, dt, R0, Rj)
    f = lambda om: U * M.k_de_omega(om).real - om - w_cible
    return _racine(f, 1e-6, 1.9)


def sondes_grille_B(U, cb, dt, R0=0.0, Rj=None, fractions=(0.3, 0.5, 0.7)):
    arr = arriere(U, cb, dt, R0, Rj)
    return arr["w_lim"], [pulsation_de_w(U, f * arr["w_lim"], dt, R0, Rj) for f in fractions]


# ------------------------------------------------------------------ 7.2 fenetre et validite
def fenetre(att, prise=267):
    """n_g, T_f, battements et etat ('lisible', 'fenetre trop courte', 'raie basse absente')."""
    U, vp = att["U"], att["sonde"]["v_p"]
    ng = 6.0 * vp * U / (U - vp) + 5.0
    out = dict(n_g=ng, T_f=None, battements=None, etat=None)
    if att["s"] is None or att["hi"] is None:
        # pas de porteuse ou pas de raie haute : aucune fenetre ne peut etre calculee
        out["etat"] = "raie basse absente" if att["lo"] is None else "fenetre trop courte"
        return out
    absente = att["lo"] is None
    v_ref = att["s"]["v"] if absente else att["lo"]["v"]
    Tf = (prise - ng) * (1.0 / v_ref - 1.0 / U) - 3.0
    out["T_f"] = Tf
    b = dict(hi_s=abs(att["hi"]["Omega"] - att["s"]["Omega"]) * Tf / (2 * math.pi))
    if not absente:
        b["hi_lo"] = abs(att["hi"]["Omega"] - att["lo"]["Omega"]) * Tf / (2 * math.pi)
        b["s_lo"] = abs(att["s"]["Omega"] - att["lo"]["Omega"]) * Tf / (2 * math.pi)
    out["battements"] = b
    if absente:
        out["etat"] = "raie basse absente"
    elif Tf > 0 and all(b[c] >= SEUIL_BATTEMENTS[c] for c in SEUIL_BATTEMENTS):
        out["etat"] = "lisible"
    else:
        out["etat"] = "fenetre trop courte"
    return out


MIN_ECHANTILLONS = 14
SEUIL_TRANSLATION = 1e-9


def indices(tau0, Tf, dt, n_rec=None):
    """Echantillons t = p dt tels que 2 - 1e-9 <= tau < 2 + T_f ; renvoie (p, tau' = tau - 2).
    La liste n'est JAMAIS tronquee a l'enregistrement : n_rec (nombre d'echantillons enregistres) ne sert qu'a
    lever une erreur si la fenetre en sort ; ce cas doit avoir ete range « fenetre trop courte » par etat_fenetre."""
    if Tf is None or Tf <= 0:
        return np.array([], dtype=int), np.array([])
    p = np.arange(max(int((tau0 + 2.0 + Tf) / dt) + 3, 0))
    tau = p * dt - tau0
    ok = (tau >= 2.0 - 1e-9) & (tau < 2.0 + Tf)
    p, taup = p[ok], tau[ok] - 2.0
    if n_rec is not None and len(p) and (p[-1] + 1 > n_rec - 1 or p[0] < 1):
        raise ValueError("fenetre hors de l'enregistrement : le cas devait etre dit « fenetre trop courte »")
    return p, taup


def fenetre_depasse(tau0, Tf, dt, n_rec):
    """Vrai si la fenetre (et le point suivant, que la difference centree de la colonne de translation emploie)
    sort de l'enregistrement de n_rec echantillons (pas entiers 0 a n_rec - 1)."""
    p, _ = indices(tau0, Tf, dt)
    return bool(len(p) and (p[-1] + 1 > n_rec - 1 or p[0] < 1))


def etat_fenetre(fen, tau0, dt, n_rec):
    """Etat final d'un cas (sections 6 et 7.2, precision 4), a partir de fenetre(att) calcule avec c_b0.
    Renvoie dict(etat, motif, n_echantillons, raie_basse_absente, ajustable, a_une_fenetre).
      « fenetre trop courte » si T_f <= 0, si la fenetre a moins de 14 echantillons, si elle depasse la fin de
      l'enregistrement, ou si les battements de 7.2 ne sont pas tenus ; cela vaut aussi pour un cas dont la raie
      basse est absente (precision 4), qui garde son drapeau raie_basse_absente pour le nombre de tirs."""
    Tf = fen["T_f"]
    absente = fen["etat"] == "raie basse absente"
    out = dict(raie_basse_absente=absente, n_echantillons=0, ajustable=False, a_une_fenetre=False, motif=None)
    if Tf is None:
        out["etat"] = "fenetre trop courte"
        out["motif"] = "pas de porteuse ou pas de raie haute derriere le bord"
        return out
    if Tf <= 0:
        out["etat"], out["motif"] = "fenetre trop courte", "T_f <= 0"
        return out
    p, _ = indices(tau0, Tf, dt)
    out["n_echantillons"] = int(len(p))
    if fenetre_depasse(tau0, Tf, dt, n_rec):
        out["etat"], out["motif"] = "fenetre trop courte", "la fenetre depasse la fin de l'enregistrement"
        return out
    out["a_une_fenetre"] = len(p) >= 1
    if len(p) < MIN_ECHANTILLONS:
        out["etat"], out["motif"] = "fenetre trop courte", "moins de 14 echantillons"
        return out
    out["ajustable"] = True
    out["etat"] = fen["etat"]
    if fen["etat"] == "fenetre trop courte":
        b = fen["battements"]
        out["motif"] = "battements sous le minimum : " + ", ".join(
            f"{c} {b[c]:.2f} < {SEUIL_BATTEMENTS[c]}" for c in SEUIL_BATTEMENTS if b[c] < SEUIL_BATTEMENTS[c])
    return out


# ------------------------------------------------------------------ 7.3 ajustement
def _colonnes(taup, att, noms, sans_pertes=False):
    cols = []
    for nom in noms:
        o = att[nom]
        d = np.ones_like(taup) if sans_pertes else np.exp(-0.5 * o["beta"] * taup)
        cols += [d * np.cos(o["Omega"] * taup), d * np.sin(o["Omega"] * taup)]
    return cols


def _moindres_carres(cols, y):
    """Decomposition en valeurs singulieres, colonnes ramenees a la norme 1, seuil 1e-8 ; renvoie (coefs, rang)."""
    A = np.column_stack(cols)
    nrm = np.sqrt((A * A).sum(axis=0))
    nrm[nrm == 0] = 1.0
    u, s, vt = np.linalg.svd(A / nrm, full_matrices=False)
    garde = s > 1e-8 * s[0]
    x = vt[garde].T @ ((u[:, garde].T @ y) / s[garde])
    return x / nrm, int(garde.sum())


def _mc(x):
    return float(np.mean(np.asarray(x) ** 2))


def ajuste(y, taup, att, deriv=None, sans_pertes=False):
    """Ajustement de y sur la fenetre. Raies : haute, basse (si elle existe), porteuse ; puis translation (deriv)."""
    noms = ["hi"] + (["lo"] if att["lo"] is not None else []) + ["s"]
    cols = _colonnes(taup, att, noms, sans_pertes)
    if deriv is not None:
        cols.append(np.asarray(deriv, float))
    x, rang = _moindres_carres(cols, y)
    comp = {nom: x[2 * i] * cols[2 * i] + x[2 * i + 1] * cols[2 * i + 1] for i, nom in enumerate(noms)}
    amp = {nom: math.hypot(x[2 * i], x[2 * i + 1]) for i, nom in enumerate(noms)}
    trans = x[-1] * cols[-1] if deriv is not None else np.zeros_like(y)
    res = y - sum(comp.values()) - trans
    raies = comp["hi"] + (comp["lo"] if "lo" in comp else 0.0)
    P_r, P_res = _mc(raies), _mc(res)
    out = dict(amp=amp, rang=rang, n_colonnes=len(cols), P_raies=P_r, P_residu=P_res,
               part=P_r / (P_r + P_res) if (P_r + P_res) > 0 else float("nan"),
               part_translation_au_denominateur=P_r / (P_r + _mc(res + trans)) if (P_r + _mc(res + trans)) > 0 else float("nan"),
               coef_translation=float(x[-1]) if deriv is not None else None,
               residu_relatif=P_res / _mc(y) if _mc(y) > 0 else float("nan"),
               raies=raies, residu=res)
    if "lo" in comp:
        out["basse_sur_residu"] = _mc(comp["lo"]) / P_res if P_res > 0 else float("inf")
        out["R_brut"] = (amp["lo"] / amp["hi"]) ** 2
    return out


def derivee_centree(hs, p, dt, hd=None):
    """Derivee temporelle de h_s (difference centree calculee sur tout l'enregistrement, puis restreinte aux pas p).
    None (colonne omise) si sa valeur efficace sur la fenetre est sous 1e-9 fois celle de h_d sur la fenetre."""
    hs = np.asarray(hs, float)
    d = np.zeros_like(hs)
    d[1:-1] = (hs[2:] - hs[:-2]) / (2.0 * dt)
    d = d[p]
    ref = math.sqrt(_mc(np.asarray(hd, float)[p])) if hd is not None else 0.0
    if math.sqrt(_mc(d)) < SEUIL_TRANSLATION * ref or not np.any(d != 0.0):
        return None
    return d


def lire(hd, hs, tau0, att, Tf, dt, translation=True):
    """Lecture d'un tir (une phase) avec les frequences de att, sur la fenetre de longueur Tf (7.2, 7.3).
    Renvoie None si aucun ajustement n'est fait (T_f <= 0 ou moins de 14 echantillons)."""
    if att["s"] is None or att["hi"] is None:
        return None
    p, taup = indices(tau0, Tf, dt)
    if len(p) < MIN_ECHANTILLONS or fenetre_depasse(tau0, Tf, dt, len(hd)):
        return None
    y = np.asarray(hd, float)[p]
    der = derivee_centree(hs, p, dt, hd) if (translation and hs is not None) else None
    f = ajuste(y, taup, att, der)
    out = dict(n=len(p), rang=f["rang"], n_colonnes=f["n_colonnes"], part=f["part"], P_raies=f["P_raies"],
               P_residu=f["P_residu"], residu_relatif=f["residu_relatif"], A_hi=f["amp"]["hi"], A_s=f["amp"]["s"],
               coef_translation=f["coef_translation"], translation=der is not None,
               part_translation_au_denominateur=f["part_translation_au_denominateur"], raies=f["raies"], p=p,
               mc_hd=_mc(y))
    if der is not None:
        out["part_sans_translation"] = ajuste(y, taup, att, None)["part"]
    else:
        out["part_sans_translation"] = f["part"]
    if att["lo"] is not None:
        Fh, Fl = att["hi"]["F"], att["lo"]["F"]
        R = f["R_brut"] * Fl / Fh
        f0 = ajuste(y, taup, att, der, sans_pertes=True)
        out.update(A_lo=f["amp"]["lo"], action_hi=f["amp"]["hi"] ** 2 * Fh, action_lo=f["amp"]["lo"] ** 2 * Fl, R=R,
                   R_non_corrige_des_pertes=f0["R_brut"] * Fl / Fh,
                   R_au_passage_du_bord=R * math.exp(2.0 * (att["lo"]["beta"] - att["hi"]["beta"])),
                   basse_sur_residu=f["basse_sur_residu"])
    else:
        out["raie_basse_absente"] = True          # quatre colonnes (raie haute, porteuse) plus la translation
    return out


def part_a_blanc(att, Tf, dt, tau0=0.0):
    """Moyenne de la part a rendue pour une sinusoide pure, 31 pulsations x 8 phases, sans translation ni pertes."""
    if att["lo"] is None or Tf is None or Tf <= 0:
        return None
    p, taup = indices(tau0, Tf, dt)
    if len(p) < MIN_ECHANTILLONS:
        return None
    cols = _colonnes(taup, att, ["hi", "lo", "s"], sans_pertes=True)
    A = np.column_stack(cols)
    nrm = np.sqrt((A * A).sum(axis=0))
    u, s, vt = np.linalg.svd(A / nrm, full_matrices=False)
    garde = s > 1e-8 * s[0]
    pinv = (vt[garde].T / s[garde]) @ u[:, garde].T
    parts = []
    for Om in np.linspace(att["lo"]["Omega"] - 4 * math.pi / Tf, att["hi"]["Omega"] + 4 * math.pi / Tf, 31):
        for j in range(8):
            y = np.cos(Om * taup + 2 * math.pi * j / 8)
            x = (pinv @ y) / nrm
            raies = A[:, :4] @ x[:4]
            res = y - A @ x
            parts.append(_mc(raies) / (_mc(raies) + _mc(res)))
    return float(np.mean(parts))


# ------------------------------------------------------------------ 7.4 lecture toleree
def lecture_toleree(tirs, U, cb0, dt, R0=0.0, Rj=None, translation=True):
    """tirs : liste de dict(hd, hs, tau0, Tf, omega_p, sonde) pour les frequences lisibles et les deux phases.
    Cherche c_b' dans [0,98 ; 1,02] c_b0 (81 valeurs, puis section doree jusqu'a 1e-6). Fenetres inchangees.
    Renvoie dict(cb_prime, rapport, au_bord, objectif, lectures (dans l'ordre de tirs), attendues)."""
    prep = []
    for tr in tirs:
        p, taup = indices(tr["tau0"], tr["Tf"], dt, len(tr["hd"]))
        y = np.asarray(tr["hd"], float)[p]
        der = derivee_centree(tr["hs"], p, dt, tr["hd"]) if (translation and tr.get("hs") is not None) else None
        prep.append((y, taup, der, _mc(y)))

    def objectif(cb):
        arr = arriere(U, cb, dt, R0, Rj)
        tot = 0.0
        for tr, (y, taup, der, my) in zip(tirs, prep):
            att = attendues(U, cb, tr["omega_p"], dt, R0, Rj, arr=arr, sp=tr["sonde"])
            if att["lo"] is None or att["hi"] is None:
                return float("inf")                      # une raie basse cesse d'exister : valeur ecartee
            tot += ajuste(y, taup, att, der)["P_residu"] / my
        return tot

    grille = np.linspace(0.98 * cb0, 1.02 * cb0, 81)
    J = np.array([objectif(c) for c in grille])
    if not np.isfinite(J).any():
        return dict(cb_prime=None, rapport=None, au_bord=True, objectif=None, lectures=None, attendues=None,
                    motif="aucune des 81 valeurs ne garde toutes les raies basses")
    i = int(np.argmin(J))
    au_bord = i in (0, 80)
    if au_bord:
        cbp = float(grille[i])
    else:
        lo, hi = grille[i - 1], grille[i + 1]
        x1, x2 = hi - PHI * (hi - lo), lo + PHI * (hi - lo)
        f1, f2 = objectif(x1), objectif(x2)
        while hi - lo > 1e-6:
            if f1 < f2:
                hi, x2, f2 = x2, x1, f1
                x1 = hi - PHI * (hi - lo)
                f1 = objectif(x1)
            else:
                lo, x1, f1 = x1, x2, f2
                x2 = lo + PHI * (hi - lo)
                f2 = objectif(x2)
        cbp = 0.5 * (lo + hi)
    arr = arriere(U, cbp, dt, R0, Rj)
    atts = [attendues(U, cbp, tr["omega_p"], dt, R0, Rj, arr=arr, sp=tr["sonde"]) for tr in tirs]
    lect = [lire(tr["hd"], tr.get("hs"), tr["tau0"], a, tr["Tf"], dt, translation) for tr, a in zip(tirs, atts)]
    return dict(cb_prime=cbp, rapport=cbp / cb0, au_bord=bool(au_bord), objectif=float(objectif(cbp)),
                objectif_a_cb0=float(J[40]), lectures=lect, attendues=atts,
                valeurs_ecartees=int(np.count_nonzero(~np.isfinite(J))))


# ------------------------------------------------------------------ section 5 : deux phases
def lire_cas_deux_phases(lect_sin, lect_cos):
    """R du cas : moyenne des deux R ; part a : la moins favorable. Les deux valeurs sont gardees."""
    if lect_sin is None or lect_cos is None:
        return None
    out = dict(part=min(lect_sin["part"], lect_cos["part"]), parts=[lect_sin["part"], lect_cos["part"]],
               part_sans_translation=min(lect_sin["part_sans_translation"], lect_cos["part_sans_translation"]),
               part_translation_au_denominateur=min(lect_sin["part_translation_au_denominateur"],
                                                    lect_cos["part_translation_au_denominateur"]))
    if "R" in lect_sin and "R" in lect_cos:
        out.update(R=0.5 * (lect_sin["R"] + lect_cos["R"]), Rs=[lect_sin["R"], lect_cos["R"]],
                   R_non_corrige_des_pertes=0.5 * (lect_sin["R_non_corrige_des_pertes"] + lect_cos["R_non_corrige_des_pertes"]),
                   R_au_passage_du_bord=0.5 * (lect_sin["R_au_passage_du_bord"] + lect_cos["R_au_passage_du_bord"]),
                   basse_sur_residu=min(lect_sin["basse_sur_residu"], lect_cos["basse_sur_residu"]),
                   actions_hi=[lect_sin["action_hi"], lect_cos["action_hi"]],
                   actions_lo=[lect_sin["action_lo"], lect_cos["action_lo"]])
    out["rangs"] = [lect_sin["rang"], lect_cos["rang"]]
    out["n_colonnes"] = [lect_sin["n_colonnes"], lect_cos["n_colonnes"]]
    out["translation"] = [lect_sin["translation"], lect_cos["translation"]]
    out["coef_translation"] = [lect_sin["coef_translation"], lect_cos["coef_translation"]]
    return out


# ------------------------------------------------------------------ 8 les quatre conditions
def condition_a(parts, lisibles):
    """parts[i] : part a du cas i (ou None) ; lisibles[i] : bool. Renvoie (statut, plus petite part lisible)."""
    pl = [p for p, l in zip(parts, lisibles) if l and p is not None]
    if any(p < 0.50 for p in pl):
        return "manque nettement", min(pl)
    if len(lisibles) == 3 and all(lisibles) and len(pl) == 3 and min(pl) >= 0.80:
        return "tenue", min(pl)
    return "non tenue", (min(pl) if pl else None)


def droite_ln_R(ws, Rs):
    """Droite des moindres carres non ponderes de ln R contre w ; ordonnee libre, et droite par l'origine."""
    w = np.asarray(ws, float)
    y = np.log(np.asarray(Rs, float))
    wm, ym = w.mean(), y.mean()
    pente = float(((w - wm) * (y - ym)).sum() / ((w - wm) ** 2).sum())
    ordo = float(ym - pente * wm)
    e = np.exp(y - (ordo + pente * w)) - 1.0
    pente0 = float((w * y).sum() / (w * w).sum())
    e0 = np.exp(y - pente0 * w) - 1.0
    return dict(pente=pente, ordonnee=ordo, prefacteur=math.exp(ordo), ecarts=e.tolist(), ecart_max=float(np.abs(e).max()),
                T=(-1.0 / pente if pente != 0 else float("inf")),
                pente_origine=pente0, T0=(-1.0 / pente0 if pente0 != 0 else float("inf")),
                ecarts_origine=e0.tolist(), ecart_max_origine=float(np.abs(e0).max()))


def condition_b(ws, Rs, lisibles):
    if not (len(lisibles) == 3 and all(lisibles)) or any(R is None or not (R > 0) for R in Rs):
        return "non evaluable", None
    d = droite_ln_R(ws, Rs)
    st = "tenue" if d["ecart_max"] <= 0.15 else ("manque nettement" if d["ecart_max"] > 0.30 else "non tenue")
    return st, d


def condition_c(droite, kappa):
    if droite is None:
        return "non evaluable", None
    if droite["pente"] >= 0:
        return "non tenue", None
    x = droite["T"] / (kappa / (2 * math.pi))
    return ("tenue" if 0.85 <= x <= 1.15 else "non tenue"), x


def lambda_rms(hd_k, k, hd_1, p):
    """rms(h_d(k)/k - h_d(1)) / rms(h_d(1)) sur la fenetre (controle 3 : k = 2 ; condition d : k = 10)."""
    a, b = np.asarray(hd_k, float)[p] / k, np.asarray(hd_1, float)[p]
    return math.sqrt(_mc(a - b) / _mc(b))


def fond_dans_la_bande(y, dt, om1, om2):
    """Tension efficace de y dans [om1 ; om2], niveau et pente retires, ponderation sin^2(pi j/n)."""
    y = np.asarray(y, float)
    n = len(y)
    j = np.arange(n)
    y = y - np.polyval(np.polyfit(j, y, 1), j)
    pj = np.sin(math.pi * j / n) ** 2
    tj = j * dt
    q = np.arange(0, n // 2 + 1)
    om = 2 * math.pi * q / (n * dt)
    if om1 is not None:
        om = om[(om >= om1) & (om <= om2)]
    tot = sum(abs(np.sum(pj * y * np.exp(-1j * o * tj))) ** 2 for o in om)
    return math.sqrt(2.0 * tot / (n * np.sum(pj ** 2)))


def condition_d(hd10, hs10, hd1, tau0, att, Tf, dt, translation=True, hs1=None, V_max=None):
    """Une frequence, une phase : proportionnalite lambda <= 0,05 et fond K <= 300 (section 8 d).
    K = fond de h_s(10) dans la bande [Omega_lo - 4 pi/T_f ; Omega_hi + 4 pi/T_f] (niveau et pente retires,
    ponderation sin^2, moitie positive du spectre) sur la tension efficace des deux raies ajustees sur h_d(10).
    A cote : K a 1e-3 V2 (h_s(1), raies ajustees sur h_d(1)), le meme rapport sans restriction de bande, et le
    rapport de la plus haute tension du tir a l'amplitude de la raie basse."""
    p, taup = indices(tau0, Tf, dt, len(hd1))
    lam = lambda_rms(hd10, 10.0, hd1, p)
    l10 = lire(hd10, hs10, tau0, att, Tf, dt, translation)
    raies_eff = math.sqrt(_mc(l10["raies"]))
    om1, om2 = att["lo"]["Omega"] - 4 * math.pi / Tf, att["hi"]["Omega"] + 4 * math.pi / Tf
    y = np.asarray(hs10, float)[p]
    fond = fond_dans_la_bande(y, dt, om1, om2)
    K = fond / raies_eff if raies_eff > 0 else float("inf")
    out = dict(lam=lam, K=K, fond_dans_la_bande=fond, raies_efficaces=raies_eff,
               K_sans_bande=(fond_dans_la_bande(y, dt, None, None) / raies_eff if raies_eff > 0 else float("inf")),
               bande=[om1, om2], A_lo_10=l10.get("A_lo"), R_a_s10=l10.get("R"), part_a_s10=l10["part"],
               tenue=bool(lam <= 0.05 and K <= 300.0))
    if V_max is not None and l10.get("A_lo"):
        out["V_max_sur_A_lo"] = V_max / l10["A_lo"]
    if hs1 is not None:
        l1 = lire(hd1, hs1, tau0, att, Tf, dt, translation)
        r1 = math.sqrt(_mc(l1["raies"]))
        out["K_a_1e-3"] = fond_dans_la_bande(np.asarray(hs1, float)[p], dt, om1, om2) / r1 if r1 > 0 else float("inf")
    return out
