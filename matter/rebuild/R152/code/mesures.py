#!/usr/bin/env python3
"""Equipe S1 -- mesures sur l'impulsion seule (complement version 2, section 6 ; precisions 2, 3 et 7).

    passages(t, V, niveau)        premier passage montant, polynome de degre 3, instant et pente
    vitesse_bord(...)             U et V_h par iteration depuis U_saut
    mesure_impulsion(...)         U, kappa, c_b0, palier, etat de la configuration
    passages_par_le_niveau(...)   nombre de passages dans les deux sens, le premier (celui du bord) compris

Ordre des etats (section 6, precisions 2 et 3) :
  1. tir hors domaine ou instable                                  -> « bord non mesure » (teste en premier)
  2. aucun U superieur a 1,001 n'a son niveau franchi a toutes les cellules 64 a 267 -> « pas de bord »
  3. un niveau est franchi partout mais l'iteration ne converge pas, ou rend U <= 1,001, ou le passage a la
     cellule 267 tombe apres t0 + 320, ou c_b0 <= U < 1,02 c_b0   -> « bord non mesure »
  4. 1,02 c_b0 <= U                                                -> « pas d'horizon »
  5. sinon etat None : bord et horizon mesures (les etats par frequence sont dans lecture.py).
"""
import math
import numpy as np

CELLULES_U = (64, 267)


def passages(t, V, niveau):
    """t : (P,), V : (P, n). Pour chaque colonne : instant du premier passage montant par le niveau (premier couple
    d'echantillons avec V < niveau puis V >= niveau), par le polynome de degre 3 des quatre echantillons les plus
    proches (deux avant, deux apres), et pente dV/dt sur ce polynome.
    nan si le niveau n'est pas franchi (ou franchi trop pres d'un bout de l'enregistrement)."""
    V = np.asarray(V, float)
    if V.ndim == 1:
        V = V[:, None]
    P, n = V.shape
    dt = t[1] - t[0]
    monte = (V[:-1] < niveau) & (V[1:] >= niveau)
    a_lieu = monte.any(axis=0)
    i = monte.argmax(axis=0)
    ok = a_lieu & (i >= 1) & (i <= P - 3)
    tn = np.full(n, np.nan)
    pente = np.full(n, np.nan)
    if not ok.any():
        return tn, pente
    col = np.nonzero(ok)[0]
    ii = i[col]
    y0, y1, y2, y3 = (V[ii + d, col] - niveau for d in (-1, 0, 1, 2))
    # polynome de Lagrange aux noeuds x = -1, 0, 1, 2 (x = (t - t_i)/dt) : c0 + c1 x + c2 x^2 + c3 x^3
    c0 = y1
    c1 = -y0 / 3.0 - y1 / 2.0 + y2 - y3 / 6.0
    c2 = (y0 + y2) / 2.0 - y1
    c3 = (-y0 + 3.0 * y1 - 3.0 * y2 + y3) / 6.0
    pol = lambda x: c0 + x * (c1 + x * (c2 + x * c3))
    lo, hi = np.zeros(len(col)), np.ones(len(col))
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        neg = pol(mid) < 0.0
        lo = np.where(neg, mid, lo)
        hi = np.where(neg, hi, mid)
    x = 0.5 * (lo + hi)
    tn[col] = t[ii] + x * dt
    pente[col] = (c1 + x * (2.0 * c2 + 3.0 * c3 * x)) / dt
    return tn, pente


def _pente_droite(n, tn):
    n = np.asarray(n, float)
    nm, tm = n.mean(), tn.mean()
    return float(((n - nm) * (tn - tm)).sum() / ((n - nm) ** 2).sum())


def vitesse_bord(t, V, cellules, m, U_saut, plage=CELLULES_U):
    """Iteration V_h = U^(2/m) - 1, U = inverse de la pente de t_n contre n sur les cellules plage[0]..plage[1],
    depuis U_saut, arretee quand deux valeurs successives different de moins de 1e-9, 50 tours au plus ; les
    abaissements de U par 1e-3 ne comptent pas dans les 50 tours.
    Renvoie dict(etat, motif, U, V_h, tn, pente, tours, abaissements, un_niveau_franchi_partout).
    etat : None (mesure), 'pas de bord', 'bord non mesure'."""
    cellules = np.asarray(cellules)
    sel = (cellules >= plage[0]) & (cellules <= plage[1])
    ns = cellules[sel]
    U = float(U_saut)
    abaisse = 0
    franchi = False            # un U > 1,001 a-t-il eu son niveau franchi a toutes les cellules de la plage ?
    dernier = None
    base = dict(U=None, V_h=None, abaissements=0)

    def rend(etat, motif, tour):
        d = dict(base, etat=etat, motif=motif, tours=tour, abaissements=abaisse, un_niveau_franchi_partout=franchi,
                 dernier_U_franchi_partout=dernier)
        return d

    for tour in range(1, 51):
        while True:
            if U <= 1.001:
                # « pas de bord » seulement si aucun U > 1,001 n'a eu son niveau franchi partout (precision 3)
                if franchi:
                    return rend("bord non mesure", "un niveau est franchi partout mais l'iteration ne converge pas "
                                                   "(U abaisse jusqu'a 1,001)", tour)
                return rend("pas de bord", "aucun U superieur a 1,001 n'a son niveau franchi aux cellules 64 a 267", tour)
            Vh = U ** (2.0 / m) - 1.0
            tn, pente = passages(t, V[:, sel], Vh)
            if np.isfinite(tn).all():
                franchi, dernier = True, U
                break
            U -= 1e-3
            abaisse += 1
        Un = 1.0 / _pente_droite(ns, tn)
        if not math.isfinite(Un) or Un <= 1.001:
            d = rend("bord non mesure", "un niveau est franchi partout mais la droite rend U <= 1,001 (ou non fini)", tour)
            d["U_rendu"] = Un if math.isfinite(Un) else None
            return d
        if abs(Un - U) < 1e-9:
            U = Un
            Vh = U ** (2.0 / m) - 1.0
            tn, pente = passages(t, V, Vh)
            if not np.isfinite(tn[sel]).all():
                return rend("bord non mesure", "niveau de la valeur convergee non franchi partout", tour)
            return dict(etat=None, motif=None, U=U, V_h=Vh, tn=tn, pente=pente, tours=tour, abaissements=abaisse,
                        un_niveau_franchi_partout=True, dernier_U_franchi_partout=U)
        U = Un
    return rend("bord non mesure", "iteration non convergee en 50 tours", 50)


def passages_par_le_niveau(t, v, niveau, t_fin):
    """Nombre de passages de v par le niveau, dans les deux sens, du premier passage montant (celui du bord,
    compte : precision 7) jusqu'a t_fin inclus. Un echantillon egal au niveau est range du cote haut, comme
    dans la definition du passage montant (V < V_h puis V >= V_h)."""
    v = np.asarray(v, float)
    haut = v >= niveau
    monte = (~haut[:-1]) & haut[1:]
    if not monte.any():
        return 0
    i0 = int(monte.argmax())                       # echantillon juste avant le premier passage
    fin = int(np.searchsorted(t, t_fin + 1e-9, side="right"))
    h = haut[i0:fin]
    if len(h) < 2:
        return 0
    return int(np.count_nonzero(h[1:] != h[:-1]))


def milieu_arriere(t, v267, m, t_passage, debut=2.0, duree=60.0):
    """c_b = racine de la moyenne de (1 + V)^m sur les echantillons de t_passage + debut inclus a
    t_passage + debut + duree exclu ; palier, derive entre les deux moities, demi-excursion.
    Renvoie None si la plage sort de l'enregistrement ou a moins de 4 echantillons."""
    if t_passage + debut + duree > t[-1] + 1e-9:
        return None
    ok = (t >= t_passage + debut - 1e-9) & (t < t_passage + debut + duree)
    y = v267[ok]
    if len(y) < 4:
        return None
    h = len(y) // 2
    return dict(cb=math.sqrt(float(np.mean((1.0 + y) ** m))), palier=float(y.mean()),
                derive=float(y[h:].mean() - y[:h].mean()), demi_excursion=float(0.5 * (y.max() - y.min())),
                n=int(len(y)))


def mesure_impulsion(t, V, cellules, m, U_saut, prise=267, hors_domaine=False, stable=True, t0=30.0,
                     V_max=None, V_min=None):
    """Mesures de la section 6 sur un tir impulsion seule enregistre a chaque pas entier.
    V : (P, n) aux cellules 'cellules' (au moins 64 a 267 ; 64 a 389 pour la constance).
    V_max, V_min : plus haute et plus basse tension du tir, toutes cellules (rendues par sim.tir) ; a defaut,
    celles des cellules enregistrees."""
    cellules = np.asarray(cellules)
    out = dict(etat=None, motif=None)
    out["V_max"] = float(V_max) if V_max is not None else float(np.nanmax(V))
    out["V_min"] = float(V_min) if V_min is not None else float(np.nanmin(V))
    # 1. hors domaine ou instable : teste en premier (precision 2)
    if hors_domaine or not stable:
        out["etat"] = "bord non mesure"
        out["motif"] = "tir hors domaine" if hors_domaine else "tir instable"
        return out
    # 2. et 3. vitesse du bord
    vb = vitesse_bord(t, V, cellules, m, U_saut)
    out.update({k: vb.get(k) for k in ("U", "V_h", "tours", "abaissements", "un_niveau_franchi_partout",
                                       "dernier_U_franchi_partout")})
    if "U_rendu" in vb:
        out["U_rendu"] = vb["U_rendu"]
    if vb["etat"] is not None:
        out["etat"], out["motif"] = vb["etat"], vb["motif"]
        return out
    U, Vh, tn, pente = vb["U"], vb["V_h"], vb["tn"], vb["pente"]
    pos = {int(c): k for k, c in enumerate(cellules)}

    def U_sur(a, b):
        s = (cellules >= a) & (cellules <= b) & np.isfinite(tn)
        if s.sum() < 2 or s.sum() < ((cellules >= a) & (cellules <= b)).sum():
            return None
        return 1.0 / _pente_droite(cellules[s], tn[s])

    out["U_64_165"], out["U_166_267"], out["U_267_389"] = U_sur(64, 165), U_sur(166, 267), U_sur(267, 389)
    if all(c in pos for c in (67, 167, 267)):
        k3 = [pos[67], pos[167], pos[267]]
        out["U_trois_prises"] = 1.0 / _pente_droite([67, 167, 267], tn[k3])
    if out["U_64_165"] and out["U_166_267"]:
        out["ecart_U_moities"] = out["U_166_267"] / out["U_64_165"] - 1.0
    cprime = (m / 2.0) * (1.0 + Vh) ** (m / 2.0 - 1.0)
    kn = cprime * np.abs(pente) / U
    s = (cellules >= 64) & (cellules <= 267)
    out["kappa"] = float(kn[s].mean())
    out["kappa_min"], out["kappa_max"] = float(kn[s].min()), float(kn[s].max())
    out["kappa_267"] = float(kn[pos[prise]])
    out["T_H"] = out["kappa"] / (2 * math.pi)
    tp = float(tn[pos[prise]])
    out["t_passage_prise"] = tp
    v = V[:, pos[prise]]
    out["passages_jusqu_a_la_fin_du_tir"] = passages_par_le_niveau(t, v, Vh, t[-1])
    # 3. passage a la prise apres t0 + 320 (precision 3)
    if tp > t0 + 320.0:
        out["etat"] = "bord non mesure"
        out["motif"] = "passage a la cellule 267 apres t0 + 320"
        return out
    ma = milieu_arriere(t, v, m, tp)
    out["cb0"] = ma["cb"] if ma else None
    out["palier"] = ma
    cb0 = out["cb0"]
    if cb0 is None:
        out["etat"] = "bord non mesure"
        out["motif"] = "plage de c_b0 hors de l'enregistrement"
    elif cb0 <= U < 1.02 * cb0:
        out["etat"] = "bord non mesure"
        out["motif"] = "c_b0 <= U < 1,02 c_b0"
    elif U >= 1.02 * cb0:
        out["etat"] = "pas d'horizon"
        out["motif"] = "1,02 c_b0 <= U"
    return out


def cb_du_cas(t, v267, m, t_passage, Tf):
    """c_b du cas : la meme moyenne, sur la fenetre de lecture du cas (tau de 2 a 2 + T_f), impulsion seule."""
    if Tf is None or Tf <= 0:
        return None
    ma = milieu_arriere(t, v267, m, t_passage, 2.0, Tf)
    return ma["cb"] if ma else None
