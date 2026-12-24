#!/usr/bin/env python3
# ds_self_formed_front.py -- verification autonome de l'entree R152 du registre.
#
# Objet (R152) : ligne electrique en echelle LC a capacites non lineaires (loi des diodes,
#   C(V) = (1 + V)^(-m), L = 1 par bobine, C(0) = 1). Une forte impulsion en echelon y forme
#   d'elle-meme un front. Sont mesures : la vitesse du bord U, sa raideur kappa, la vitesse d'onde
#   derriere le bord c_b0 ; puis, avec une sonde faible, la part a du signal de sonde expliquee par
#   les deux raies converties (raie haute et raie basse).
#
# Ce que le script refait, en Python pur (bibliotheque standard seulement, aucun fichier lu) :
#   1. les constantes nominales du tableau 3.6 pour (m = 1, echelon 4/9) et (m = 1,5 ; 4/9) ;
#   2. le coefficient A des pertes en racine (section 3.4) et l'exemple de controle du pas des
#      bobines (pas 1/6, Qb = 100), dont les nombres sont recopies ici ;
#   3. un tir impulsion seule, m = 1, echelon 4/9, sans pertes, pas 1/12, 400 cellules, et les
#      mesures de la section 6 (U, kappa, c_b0, horizon) ;
#   4. le meme tir avec les pertes en racine Qb = 200 (cinq sections par bobine) : U, kappa, c_b0,
#      U sous U_saut, derive de U entre les cellules 64-165 et 166-267 ;
#   5. la lecture stricte (section 7.3 : six colonnes plus la translation ; section 5 : la moins
#      favorable des deux phases) de l'unite m = 1,5 ; echelon 4/9 ; racine Qb = 200 de la grille B,
#      aux trois frequences (w = 0,3 ; 0,5 ; 0,7 fois w_lim). Toute la chaine est refaite : impulsion
#      seule, U, c_b0, regle de la grille B, t0, frequences attendues, fenetre, etat, c_b du cas,
#      quatre tirs avec sonde par frequence (deux phases, s = +1 et s = -1), moindres carres par
#      decomposition en valeurs singulieres (Jacobi unilateral) ; la plus petite part a est
#      comparee a celle du calcul scelle (0,325) et au seuil 0,50 ;
#   6. la lisibilite de l'unite m = 1,5 ; echelon 0,64 ; racine Qb = 100 : impulsion seule
#      remesuree (U, kappa, c_b0), puis nombre de battements (section 7.2) aux trois frequences
#      de la grille B, sous le minimum de 2,0 ("fenetre trop courte").
#
# Ce que le script ne refait pas :
#   - le pas 1/24 (tous les tirs sont au pas 1/12) ; les 36 autres configurations (4 refaites sur 40) ; la grille A ;
#   - les tirs s = +-2 et s = +-10 (controle 3 du protocole et condition d) ; la part a blanc ;
#     la lecture toleree (section 7.4) ; les conditions b, c, d ; la regle de jugement ; les
#     bilans de charge et d'energie ;
#   - le front impose apparie (temoin positif) et le soliton.
#   Reductions faites pour la duree : aux tirs impulsion seule, seules les cellules 64 a 267
#   sont enregistrees (U de 267 a 389 non refait) ; aux tirs avec sonde, la cellule 267 seule.
#   Duree mesuree : de l'ordre de 40 s sur un coeur (imprimee en fin de sortie).
#
# Les nombres dits "scelles" sont recopies du calcul de reference (table de l'etape 2, cas de
# l'etape 4). Sortie : une ligne PASS ou FAIL par controle, puis RESULT: N/N PASS; K FAIL.
# Code de sortie 1 s'il y a un FAIL.
import cmath
import math
import sys
import time

T_DEBUT = time.time()
L = 1.0
TAU = (0.3750011311, 2.458892714, 16.12302704, 105.719131, 693.2032448)
RHO = (1.577468631, 0.5240620506, 0.2170087337, 0.07519423656, 0.05717774114)
RAIDEUR_ECHELON = 0.9102392
N_CELLULES, PRISE, DUREE = 400, 267, 400.0
PHI = 0.5 * (math.sqrt(5.0) - 1.0)
SEUIL_BATTEMENTS = (("hi_lo", 2.0), ("hi_s", 0.65), ("s_lo", 1.2))
MIN_ECHANTILLONS = 14
SEUIL_TRANSLATION = 1e-9

N_PASS = 0
N_FAIL = 0


def check(nom, condition, detail):
    global N_PASS, N_FAIL
    if condition:
        N_PASS += 1
    else:
        N_FAIL += 1
    print(("PASS" if condition else "FAIL") + " | " + nom + " | " + detail, flush=True)


def proche(x, ref, tol):
    """Ecart relatif |x - ref| <= tol |ref|."""
    return abs(x - ref) <= tol * abs(ref)


# ------------------------------------------------------------------ loi des diodes, constantes (3.1, 3.6)
def Q_de_V(V, m):
    if m == 1:
        return math.log1p(V)
    return ((1.0 + V) ** (1.0 - m) - 1.0) / (1.0 - m)


def racine(f, a, b, tol=1e-15, tours=200):
    fa, fb = f(a), f(b)
    if fa == 0:
        return a
    if fb == 0:
        return b
    if fa * fb > 0:
        raise ValueError("pas de changement de signe")
    for _ in range(tours):
        c = 0.5 * (a + b)
        fc = f(c)
        if fa * fc <= 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
        if b - a < tol * max(1.0, abs(c)):
            break
    return 0.5 * (a + b)


def porteuse_continue(U, c):
    kc = 2.0 * math.acos(U / c)
    g = lambda k: U * k - 2.0 * c * math.sin(k / 2.0)
    ks = racine(g, kc, math.pi)
    return dict(k_c=kc, bande=-g(kc), k_s=ks, Omega_s=U * ks)


def constantes(m, r):
    V2 = r ** (-1.0 / m) - 1.0
    Q2 = Q_de_V(V2, m)
    I2 = math.sqrt(V2 * Q2)
    U = math.sqrt(V2 / (L * Q2))
    c2 = r ** -0.5
    pc = porteuse_continue(U, c2)
    return dict(m=m, r=r, V2=V2, Q2=Q2, I2=I2, U_saut=U, c2=c2, V_h=U ** (2.0 / m) - 1.0, E2=V2 + I2,
                Omega_s=pc["Omega_s"], k_s=pc["k_s"], bande=pc["bande"])


# ------------------------------------------------------------------ pertes (3.4)
def pertes_racine(Qb, Omega_s):
    """A et les cinq R_j = A rho_j."""
    x = [(Omega_s * t) ** 2 for t in TAU]
    A = (Omega_s / Qb) / sum(rho * xx / (1.0 + xx) for rho, xx in zip(RHO, x))
    return A, [A * rho for rho in RHO]


def coef_pas(dt, R0, Rj):
    a = [dt / (2.0 * t) for t in TAU]
    g = [R / (1.0 + aa) for R, aa in zip(Rj, a)]
    beta = dt * (R0 + sum(g)) / (2.0 * L)
    cV = (dt / L) / (1.0 + beta)
    return dict(beta=beta, cI=(1.0 - beta) / (1.0 + beta), cV=cV, cJ=[cV * gg for gg in g],
                e=[(1.0 - aa) / (1.0 + aa) for aa in a], f=[aa / (1.0 + aa) for aa in a])


def pas_bobines(I, mem, dV, co):
    """I+ = cI I- + cV dV + somme_j cJ_j i_j- ; i_j+ = e_j i_j- + f_j (I+ + I-). mem : cinq listes."""
    cJ = co["cJ"]
    Ip = [co["cI"] * i + co["cV"] * d + sum(cJ[j] * mem[j][n] for j in range(5))
          for n, (i, d) in enumerate(zip(I, dV))]
    memp = [[co["e"][j] * mem[j][n] + co["f"][j] * (Ip[n] + I[n]) for n in range(len(I))] for j in range(5)]
    return Ip, memp


# ------------------------------------------------------------------ un tir (3.2, 3.3) : saute-mouton
def tir(m, r, Qb, d, t0, t_fin, sonde, c_lo, c_hi):
    """Ligne a diodes de 400 cellules, echelon r, pas 1/d ; pertes en racine si Qb n'est pas None.
    sonde : None ou (omega_p, s, phase), amplitude 1e-3 V2. Enregistre a chaque pas entier les
    tensions des cellules c_lo a c_hi (liste de listes ; liste simple si c_lo == c_hi).
    Renvoie dict(V, P, hors_domaine, V_max, V_min, stable)."""
    N = N_CELLULES
    dt = 1.0 / d
    cst = constantes(m, r)
    if Qb is None:
        Rj = [0.0] * 5
        sections = False
    else:
        Rj = pertes_racine(Qb, cst["Omega_s"])[1]
        sections = True
    co = coef_pas(dt, 0.0, Rj)
    cI, cV = co["cI"], co["cV"]
    cJ0, cJ1, cJ2, cJ3, cJ4 = co["cJ"]
    e0, e1, e2, e3, e4 = co["e"]
    f0, f1, f2, f3, f4 = co["f"]
    P = int(math.ceil(t_fin / dt - 1e-9))
    tanh, sin, cos, expm1 = math.tanh, math.sin, math.cos, math.expm1
    E2 = cst["E2"]
    vs = []
    for p in range(P):
        t = p * dt + 0.5 * dt
        v = E2 * 0.5 * (1.0 + tanh((t - t0) / RAIDEUR_ECHELON))
        if sonde is not None:
            om, s, phase = sonde
            eps = 1e-3 * cst["V2"]
            f = sin(om * (t - t0 + 1.0)) if phase == "sin" else cos(om * (t - t0 + 1.0))
            v += 2.0 * s * eps * f * 0.5 * (1.0 + tanh((t - 30.0) / 6.0)) * 0.5 * (1.0 - tanh((t - (t0 - 1.0)) / 3.0))
        vs.append(v)
    Q = [0.0] * N
    I = [0.0] * (N - 1)
    M0 = [0.0] * (N - 1)
    M1, M2, M3, M4 = M0[:], M0[:], M0[:], M0[:]
    un_m = 1.0 - m
    ex = None if m == 1 else 1.0 / (1.0 - m)
    q_lim = None if m <= 1 else 1.0 / (m - 1.0)          # 1 + (1 - m) Q <= 0 au-dela (m > 1)
    une_cellule = c_lo == c_hi
    c_fin = c_hi + 1
    rec = []
    ajoute = rec.append
    hors = False
    vmax = vmin = 0.0
    for p in range(P + 1):
        Q0, QN = Q[0], Q[-1]
        # etape 1 : tensions (les condensateurs des bouts ont une demi-capacite)
        if m == 1:
            V = [expm1(q) for q in Q]
            V[0] = expm1(2.0 * Q0)
            V[-1] = expm1(2.0 * QN)
        else:
            if q_lim is not None and max(max(Q), 2.0 * Q0, 2.0 * QN) >= q_lim:
                hors = True
                break
            V = [(1.0 + un_m * q) ** ex - 1.0 for q in Q]
            V[0] = (1.0 + un_m * 2.0 * Q0) ** ex - 1.0
            V[-1] = (1.0 + un_m * 2.0 * QN) ** ex - 1.0
        s0 = V[0] / Q0 if abs(Q0) >= 1e-8 else 2.0
        sN = V[-1] / QN if abs(QN) >= 1e-8 else 2.0
        vm = max(V)
        if vm > vmax:
            vmax = vm
        vn = min(V)
        if vn < vmin:
            vmin = vn
        if une_cellule:
            ajoute(V[c_lo])
        else:
            ajoute(V[c_lo:c_fin])
        # etapes 2 et 3 : courants des bobines, courants de memoire
        if sections:
            Ip = [cI * i + cV * (a - b) + (cJ0 * m0 + cJ1 * m1 + cJ2 * m2 + cJ3 * m3 + cJ4 * m4)
                  for i, a, b, m0, m1, m2, m3, m4 in zip(I, V, V[1:], M0, M1, M2, M3, M4)]
            S = [a + b for a, b in zip(Ip, I)]
            M0 = [e0 * x + f0 * s for x, s in zip(M0, S)]
            M1 = [e1 * x + f1 * s for x, s in zip(M1, S)]
            M2 = [e2 * x + f2 * s for x, s in zip(M2, S)]
            M3 = [e3 * x + f3 * s for x, s in zip(M3, S)]
            M4 = [e4 * x + f4 * s for x, s in zip(M4, S)]
        else:
            Ip = [cI * i + cV * (a - b) for i, a, b in zip(I, V, V[1:])]
        if p == P:
            break
        # etape 4 : charges ; generateur et charge adaptes aux bouts, f.e.m. prise a t + dt/2
        a0, aN = 0.5 * dt * s0, 0.5 * dt * sN
        Qn = [q + dt * (a - b) for q, a, b in zip(Q[1:-1], Ip, Ip[1:])]
        Qn.insert(0, (Q0 * (1.0 - a0) + dt * (vs[p] - Ip[0])) / (1.0 + a0))
        Qn.append((QN * (1.0 - aN) + dt * Ip[-1]) / (1.0 + aN))
        Q, I = Qn, Ip
    c_max = (1.0 + vmax) ** (m / 2.0)
    return dict(V=rec, P=P, hors_domaine=hors, V_max=vmax, V_min=vmin, c_max=c_max,
                stable=bool((not hors) and math.isfinite(vmax) and dt < 1.0 / c_max))


# ------------------------------------------------------------------ mesures de la section 6
def passage(v, niveau, dt):
    """Premier passage montant de la suite v par le niveau (v < niveau puis v >= niveau) : instant
    et pente, par le polynome de degre 3 des quatre echantillons les plus proches. None si absent."""
    P = len(v)
    i = -1
    prec = v[0]
    for k in range(1, P):
        x = v[k]
        if x >= niveau and prec < niveau:
            i = k - 1
            break
        prec = x
    if i < 1 or i > P - 3:
        return None
    y0, y1, y2, y3 = v[i - 1] - niveau, v[i] - niveau, v[i + 1] - niveau, v[i + 2] - niveau
    c0 = y1
    c1 = -y0 / 3.0 - y1 / 2.0 + y2 - y3 / 6.0
    c2 = (y0 + y2) / 2.0 - y1
    c3 = (-y0 + 3.0 * y1 - 3.0 * y2 + y3) / 6.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if c0 + mid * (c1 + mid * (c2 + mid * c3)) < 0.0:
            lo = mid
        else:
            hi = mid
    x = 0.5 * (lo + hi)
    return i * dt + x * dt, (c1 + x * (2.0 * c2 + 3.0 * c3 * x)) / dt


def pente_droite(n, tn):
    nm = math.fsum(n) / len(n)
    tm = math.fsum(tn) / len(tn)
    return math.fsum((a - nm) * (b - tm) for a, b in zip(n, tn)) / math.fsum((a - nm) ** 2 for a in n)


def mesure_impulsion(cols, cellules, m, U_saut, dt):
    """cols[k] : tension de la cellule cellules[k] a chaque pas entier (cellules 64 a 267).
    Iteration V_h = U^(2/m) - 1, U = inverse de la pente de t_n contre n, depuis U_saut, arretee a 1e-9.
    Renvoie U, V_h, kappa, c_b0, t de passage a la prise, U des deux moities, etat."""
    U = float(U_saut)
    out = dict(etat="bord non mesure", U=None)
    tours = 0
    res = None
    for tour in range(1, 51):
        tours = tour
        while True:
            if U <= 1.001:
                out["etat"] = "pas de bord"
                return out
            Vh = U ** (2.0 / m) - 1.0
            res = [passage(c, Vh, dt) for c in cols]
            if all(x is not None for x in res):
                break
            U -= 1e-3
        Un = 1.0 / pente_droite(cellules, [x[0] for x in res])
        if not math.isfinite(Un) or Un <= 1.001:
            return out
        if abs(Un - U) < 1e-9:
            U = Un
            Vh = U ** (2.0 / m) - 1.0
            res = [passage(c, Vh, dt) for c in cols]
            if any(x is None for x in res):
                return out
            break
        U = Un
    else:
        return out
    tn = [x[0] for x in res]
    pente = [x[1] for x in res]

    def U_sur(a, b):
        sel = [(c, t) for c, t in zip(cellules, tn) if a <= c <= b]
        return 1.0 / pente_droite([c for c, _ in sel], [t for _, t in sel])

    cprime = (m / 2.0) * (1.0 + Vh) ** (m / 2.0 - 1.0)
    kn = [cprime * abs(q) / U for q in pente]
    kappa = math.fsum(kn) / len(kn)
    k_prise = cellules.index(PRISE)
    tp = tn[k_prise]
    v = cols[k_prise]
    out.update(U=U, V_h=Vh, tours=tours, kappa=kappa, t_passage=tp, U_64_165=U_sur(64, 165),
               U_166_267=U_sur(166, 267), v_prise=v)
    out["ecart_U_moities"] = out["U_166_267"] / out["U_64_165"] - 1.0
    cb0 = cb_moyen(v, m, tp, 60.0, dt)
    out["cb0"] = cb0
    if cb0 is None:
        out["etat"] = "bord non mesure"
    elif cb0 <= U < 1.02 * cb0:
        out["etat"] = "bord non mesure"
    elif U >= 1.02 * cb0:
        out["etat"] = "pas d'horizon"
    else:
        out["etat"] = None                      # bord et horizon mesures
    return out


def cb_moyen(v, m, t_passage, duree, dt):
    """Racine de la moyenne de (1 + V)^m a la prise, de t_passage + 2 inclus a t_passage + 2 + duree exclu."""
    P = len(v)
    if t_passage + 2.0 + duree > (P - 1) * dt + 1e-9:
        return None
    y = [(1.0 + v[p]) ** m for p in range(P)
         if p * dt >= t_passage + 2.0 - 1e-9 and p * dt < t_passage + 2.0 + duree]
    if len(y) < 4:
        return None
    return math.sqrt(math.fsum(y) / len(y))


# ------------------------------------------------------------------ dispersion du schema (3.5)
class Milieu:
    """Etat uniforme de capacite C, pas dt, pertes (R0, Rj). Onde en exp(i(omega t - k n))."""

    def __init__(self, C, dt, R0=0.0, Rj=None):
        self.C, self.dt, self.R0 = float(C), float(dt), float(R0)
        rj = [0.0] * 5 if Rj is None else [float(x) for x in Rj]
        self.sec = [(R, t) for R, t in zip(rj, TAU) if R != 0.0]

    def G(self, theta):
        T = cmath.tan(theta / 2.0)
        s = 2j * T / self.dt
        Z = s * L + self.R0
        for R, tau in self.sec:
            Z += R * s * tau / (1.0 + s * tau)
        return -self.C * s * Z / (1.0 + T * T)

    def dG(self, theta):
        T = cmath.tan(theta / 2.0)
        c2 = 1.0 / (1.0 + T * T)
        s = 2j * T / self.dt
        Z = s * L + self.R0
        Zp = L + 0j
        for R, tau in self.sec:
            dd = 1.0 + s * tau
            Z += R * s * tau / dd
            Zp += R * tau / (dd * dd)
        ds = (1j / self.dt) * (1.0 + T * T)
        return -self.C * (-T * c2 * s * Z + c2 * (Z + s * Zp) * ds)

    def k_de_omega(self, omega):
        S = self.G(omega * self.dt) / 4.0
        return 2.0 * cmath.asin(cmath.sqrt(S))

    def omega_de_k(self, k):
        x = self.dt * math.sin(k / 2.0) / math.sqrt(L * self.C)
        if x >= 1.0:
            raise ValueError("au-dela de la coupure du schema")
        theta = complex(2.0 * math.asin(x))
        cible = 4.0 * math.sin(k / 2.0) ** 2
        for _ in range(60):
            dd = (self.G(theta) - cible) / self.dG(theta)
            theta -= dd
            if abs(dd) < 1e-15 * (1.0 + abs(theta)):
                break
        return theta / self.dt, 2.0 * math.sin(k) / (self.dt * self.dG(theta))

    def mode(self, k):
        """(Omega, gamma, v) : partie reelle, taux de perte d'energie 2 Im omega, vitesse de groupe."""
        w, dw = self.omega_de_k(k)
        return w.real, 2.0 * w.imag, dw.real

    def Omega(self, k):
        return self.omega_de_k(k)[0].real

    def sonde(self, omega_p):
        kp = self.k_de_omega(omega_p).real
        Om, gam, v = self.mode(kp)
        return dict(omega_p=omega_p, k_p=kp, v_p=v, gamma_p=gam)


def horaire_t0(N, v_p):
    return math.floor(6.0 * (N / v_p + 60.0) + 0.5) / 6.0


# ------------------------------------------------------------------ 7.1 frequences attendues
def minimum(g, a, b, n=240, tol=1e-10):
    pas = (b - a) / (n - 1)
    ks = [a + i * pas for i in range(n)]
    ks[-1] = b
    v = [g(k) for k in ks]
    i = v.index(min(v))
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


def arriere(U, cb, dt, Rj):
    """Milieu derriere le bord (C = 1/cb^2) : k_c, w_lim, porteuse k_s. g(k) = U k - Omega(k)."""
    M = Milieu(1.0 / cb ** 2, dt, 0.0, Rj)
    kmax = math.pi - 1e-9
    if dt * cb >= 1.0:
        kmax = min(kmax, 2.0 * math.asin(1.0 / (dt * cb)) - 1e-9)
    g = lambda k: U * k - M.Omega(k)
    kc = minimum(g, 0.02, kmax)
    wlim = -g(kc)
    ks = racine(g, kc, kmax) if (wlim > 0 and g(kmax) > 0) else None
    return dict(M=M, g=g, k_c=kc, w_lim=wlim, k_s=ks, kmax=kmax, U=U, cb=cb, dt=dt)


def onde(arr, k, sp):
    M, U, cb, dt = arr["M"], arr["U"], arr["cb"], arr["dt"]
    Om, gam, v = M.mode(k)
    beta = (gam / v - sp["gamma_p"] / sp["v_p"]) / (1.0 / v - 1.0 / U)
    F = abs(U - v) * math.cos(Om * dt / 2.0) / (2.0 * cb * math.sin(k / 2.0))
    return dict(k=k, Omega=Om, gamma=gam, v=v, beta=beta, F=F)


def attendues(U, cb, omega_p, dt, Rj, sp):
    """Sonde au repos (C = 1) et les trois ondes derriere le bord. lo vaut None si w >= w_lim."""
    arr = arriere(U, cb, dt, Rj)
    w = U * sp["k_p"] - omega_p
    g, kc, ks, kmax = arr["g"], arr["k_c"], arr["k_s"], arr["kmax"]
    out = dict(U=U, cb=cb, sonde=sp, w=w, k_c=kc, w_lim=arr["w_lim"], hi=None, lo=None, s=None)
    if ks is None:
        return out
    out["s"] = onde(arr, ks, sp)
    if g(kmax) > w:
        out["hi"] = onde(arr, racine(lambda k: g(k) - w, ks, kmax), sp)
    if w < arr["w_lim"]:
        out["lo"] = onde(arr, racine(lambda k: g(k) + w, kc, ks), sp)
    return out


def sondes_grille_B(U, cb, dt, Rj, fractions=(0.3, 0.5, 0.7)):
    """Pulsations de sonde dont la pulsation vue du bord vaut 0,3 ; 0,5 ; 0,7 fois w_lim."""
    wlim = arriere(U, cb, dt, Rj)["w_lim"]
    M = Milieu(1.0, dt, 0.0, Rj)
    return wlim, [racine(lambda om, f=f: U * M.k_de_omega(om).real - om - f * wlim, 1e-6, 1.9) for f in fractions]


# ------------------------------------------------------------------ 7.2 fenetre, battements
def fenetre(att):
    U, vp = att["U"], att["sonde"]["v_p"]
    ng = 6.0 * vp * U / (U - vp) + 5.0
    out = dict(n_g=ng, T_f=None, battements=None, etat=None)
    if att["s"] is None or att["hi"] is None:
        out["etat"] = "raie basse absente" if att["lo"] is None else "fenetre trop courte"
        return out
    absente = att["lo"] is None
    v_ref = att["s"]["v"] if absente else att["lo"]["v"]
    Tf = (PRISE - ng) * (1.0 / v_ref - 1.0 / U) - 3.0
    out["T_f"] = Tf
    b = dict(hi_s=abs(att["hi"]["Omega"] - att["s"]["Omega"]) * Tf / (2 * math.pi))
    if not absente:
        b["hi_lo"] = abs(att["hi"]["Omega"] - att["lo"]["Omega"]) * Tf / (2 * math.pi)
        b["s_lo"] = abs(att["s"]["Omega"] - att["lo"]["Omega"]) * Tf / (2 * math.pi)
    out["battements"] = b
    if absente:
        out["etat"] = "raie basse absente"
    elif Tf > 0 and all(b[c] >= seuil for c, seuil in SEUIL_BATTEMENTS):
        out["etat"] = "lisible"
    else:
        out["etat"] = "fenetre trop courte"
    return out


def indices(tau0, Tf, dt):
    """Pas p tels que 2 - 1e-9 <= tau < 2 + T_f (tau = p dt - tau0) ; renvoie (p, tau - 2)."""
    ps, taup = [], []
    for p in range(max(int((tau0 + 2.0 + Tf) / dt) + 3, 0)):
        tau = p * dt - tau0
        if tau >= 2.0 - 1e-9 and tau < 2.0 + Tf:
            ps.append(p)
            taup.append(tau - 2.0)
    return ps, taup


# ------------------------------------------------------------------ 7.3 ajustement
def moindres_carres(cols, y):
    """Decomposition en valeurs singulieres (Jacobi unilateral), colonnes ramenees a la norme 1,
    valeurs singulieres sous 1e-8 fois la plus grande ecartees. Renvoie (coefficients, rang)."""
    nc = len(cols)
    nrm = [math.sqrt(math.fsum(x * x for x in c)) for c in cols]
    nrm = [x if x != 0 else 1.0 for x in nrm]
    A = [[x / nn for x in c] for c, nn in zip(cols, nrm)]
    Vm = [[1.0 if i == j else 0.0 for i in range(nc)] for j in range(nc)]      # Vm[j] : colonne j de V
    for _ in range(60):
        tourne = False
        for i in range(nc - 1):
            for j in range(i + 1, nc):
                ai, aj = A[i], A[j]
                al = math.fsum(x * x for x in ai)
                be = math.fsum(x * x for x in aj)
                ga = math.fsum(x * z for x, z in zip(ai, aj))
                if abs(ga) <= 1e-15 * math.sqrt(al * be):
                    continue
                tourne = True
                zeta = (be - al) / (2.0 * ga)
                t = math.copysign(1.0, zeta) / (abs(zeta) + math.sqrt(1.0 + zeta * zeta))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = c * t
                A[i] = [c * x - s * z for x, z in zip(ai, aj)]
                A[j] = [s * x + c * z for x, z in zip(ai, aj)]
                vi, vj = Vm[i], Vm[j]
                Vm[i] = [c * x - s * z for x, z in zip(vi, vj)]
                Vm[j] = [s * x + c * z for x, z in zip(vi, vj)]
        if not tourne:
            break
    sv = [math.sqrt(math.fsum(x * x for x in a)) for a in A]
    smax = max(sv)
    x = [0.0] * nc
    rang = 0
    for a, s, v in zip(A, sv, Vm):
        if s > 1e-8 * smax:
            rang += 1
            coef = math.fsum(p * q for p, q in zip(a, y)) / (s * s)       # (u . y) / s, u = a / s
            for k in range(nc):
                x[k] += coef * v[k]
    return [xx / nn for xx, nn in zip(x, nrm)], rang


def mc(x):
    return math.fsum(v * v for v in x) / len(x)


def lire(hd, hs, tau0, att, Tf, dt):
    """Lecture stricte d'un tir (une phase) : raie haute, raie basse, porteuse (cosinus et sinus
    amortis en exp(-beta tau'/2)), plus la colonne de translation (derivee centree de h_s)."""
    p, taup = indices(tau0, Tf, dt)
    if len(p) < MIN_ECHANTILLONS or p[-1] + 1 > len(hd) - 1 or p[0] < 1:
        return None
    y = [hd[q] for q in p]
    cols = []
    for nom in ("hi", "lo", "s"):
        o = att[nom]
        dmp = [math.exp(-0.5 * o["beta"] * t) for t in taup]
        cols.append([a * math.cos(o["Omega"] * t) for a, t in zip(dmp, taup)])
        cols.append([a * math.sin(o["Omega"] * t) for a, t in zip(dmp, taup)])
    der = [(hs[q + 1] - hs[q - 1]) / (2.0 * dt) for q in p]
    translation = not (math.sqrt(mc(der)) < SEUIL_TRANSLATION * math.sqrt(mc(y)) or all(v == 0.0 for v in der))
    if translation:
        cols.append(der)
    x, rang = moindres_carres(cols, y)
    n = len(y)
    raies = [x[0] * cols[0][k] + x[1] * cols[1][k] + x[2] * cols[2][k] + x[3] * cols[3][k] for k in range(n)]
    tout = [math.fsum(x[c] * cols[c][k] for c in range(len(cols))) for k in range(n)]
    res = [a - b for a, b in zip(y, tout)]
    P_r, P_res = mc(raies), mc(res)
    A_hi, A_lo = math.hypot(x[0], x[1]), math.hypot(x[2], x[3])
    return dict(n=n, rang=rang, n_colonnes=len(cols), part=P_r / (P_r + P_res), A_hi=A_hi, A_lo=A_lo,
                R=(A_lo / A_hi) ** 2 * att["lo"]["F"] / att["hi"]["F"], translation=translation)


# =================================================================== controles
def controle_1():
    print("--- controle 1 : constantes nominales (tableau 3.6)")
    ref = {(1, 4 / 9): (1.250000, 1.241547, 1.50), (1.5, 4 / 9): (0.717071, 1.230334, 1.50)}
    for (m, r), (V2, Us, c2) in ref.items():
        c = constantes(m, r)
        ok = abs(c["V2"] - V2) <= 1e-6 and abs(c["U_saut"] - Us) <= 1e-6 and abs(c["c2"] - c2) <= 1e-6
        check("1. constantes m = %g, echelon 4/9" % m, ok,
              "V2 = %.6f (tableau %.6f) ; U_saut = %.6f (%.6f) ; c2 = %.6f (%.2f) ; tolerance 1e-6"
              % (c["V2"], V2, c["U_saut"], Us, c["c2"], c2))


def controle_2():
    print("--- controle 2 : pertes en racine (section 3.4) et exemple de controle du pas des bobines")
    c = constantes(1, 4 / 9)
    A = pertes_racine(200, c["Omega_s"])[0]
    check("2a. coefficient A, m = 1, 4/9, Qb = 200", abs(A - 0.007969) <= 1e-6,
          "A = %.9f (section 3.4 : 0,007969 ; calcul scelle 0.007969364) ; tolerance 1e-6" % A)
    # exemple de controle : m = 1, r = 4/9, Qb = 100, pas 1/6 (nombres donnes a dix chiffres)
    co = coef_pas(1.0 / 6.0, 0.0, pertes_racine(100, c["Omega_s"])[1])
    ref_c = dict(cI=0.9943161407, cV=0.1661930117, beta=0.00285002921,
                 cJ=[0.003418827576, 0.001342686221, 0.0005718797353, 0.0001990255166, 0.0001514402064],
                 e=[0.6363645338, 0.9344406581, 0.9897159718, 0.9984247374, 0.9997595992],
                 f=[0.1818177331, 0.03277967096, 0.005142014087, 0.0007876313076, 0.0001202004134])
    ec = max([abs(co[k] - ref_c[k]) for k in ("cI", "cV", "beta")]
             + [abs(a - b) for k in ("cJ", "e", "f") for a, b in zip(co[k], ref_c[k])])
    check("2b. coefficients du pas (exemple de controle)", ec <= 1e-9,
          "plus grand ecart sur cI, cV, beta, cJ, e, f : %.2e ; tolerance 1e-9" % ec)
    I = [0.5, -0.25, 1.0]
    mem = [[0.1, -0.05, 0.9], [0.2, -0.1, 0.9], [0.3, -0.15, 0.9], [0.4, -0.2, 0.9], [0.5, -0.25, 0.9]]
    dV = [0.2, 0.1, -0.3]
    ref_I = [0.531333987, -0.2324283911, 0.9495737106]
    ref_m = [[0.251151261, -0.1195322632, 0.927195153], [0.2206949204, -0.1092579097, 0.904902977],
             [0.3022179254, -0.1509380494, 0.9007691101], [0.4001822059, -0.2000649232, 0.9001178089],
             [0.5000037664, -0.2499978879, 0.9000179788]]
    Ip, mp = pas_bobines(I, mem, dV, co)
    eI = max(abs(a - b) for a, b in zip(Ip, ref_I))
    em = max(abs(a - b) for la, lb in zip(mp, ref_m) for a, b in zip(la, lb))
    check("2c. un pas des bobines (exemple de controle)", max(eI, em) <= 1e-9,
          "ecart sur I : %.2e ; sur les memoires : %.2e ; tolerance 1e-9" % (eI, em))
    w, _ = Milieu(0.4444444444, 1.0 / 6.0, 0.0, pertes_racine(100, c["Omega_s"])[1]).omega_de_k(2.089876775)
    em = max(abs(w.real - 2.60832619), abs(w.imag - 0.01308093112))
    check("2d. mode du schema (exemple de controle)", em <= 1e-8,
          "w = %.9f + %.10f i (exemple : 2.60832619 + 0.01308093112 i) ; ecart %.2e ; tolerance 1e-8"
          % (w.real, w.imag, em))


def impulsion(m, r, Qb):
    """Tir impulsion seule (t0 = 30, fin a 430, pas 1/12) et mesures de la section 6."""
    t = time.time()
    o = tir(m, r, Qb, 12, 30.0, 30.0 + DUREE, None, 64, PRISE)
    cols = [list(c) for c in zip(*o["V"])]
    cellules = list(range(64, PRISE + 1))
    ms = mesure_impulsion(cols, cellules, m, constantes(m, r)["U_saut"], 1.0 / 12.0)
    ms["stable"], ms["hors_domaine"] = o["stable"], o["hors_domaine"]
    ms["secondes"] = time.time() - t
    return ms


def controle_3():
    print("--- controle 3 : impulsion seule, m = 1, echelon 4/9, sans pertes, pas 1/12, 400 cellules")
    ms = impulsion(1, 4 / 9, None)
    ref = dict(U=1.311179, kappa=0.627297, cb0=1.447650)
    print("    tir et mesures : %.1f s ; stable %s ; %d tours" % (ms["secondes"], ms["stable"], ms.get("tours", 0)))
    if ms["U"] is None:
        check("3. mesures du bord", False, "etat : %s" % ms["etat"])
        return
    for k, nom in (("U", "U"), ("kappa", "kappa"), ("cb0", "c_b0")):
        check("3. %s sans pertes" % nom, proche(ms[k], ref[k], 1e-4),
              "%s = %.6f (scelle %.6f) ; ecart relatif %.1e ; tolerance 1e-4"
              % (nom, ms[k], ref[k], abs(ms[k] / ref[k] - 1.0)))
    check("3. horizon (U < c_b0)", ms["etat"] is None and ms["U"] < ms["cb0"],
          "U = %.6f < c_b0 = %.6f ; U/c_b0 = %.4f ; etat : bord et horizon mesures" % (ms["U"], ms["cb0"], ms["U"] / ms["cb0"]))


def controle_4():
    print("--- controle 4 : impulsion seule, m = 1, echelon 4/9, pertes en racine Qb = 200, pas 1/12")
    ms = impulsion(1, 4 / 9, 200)
    ref = dict(U=1.224206, kappa=0.401088, cb0=1.443406)
    print("    tir et mesures : %.1f s ; stable %s ; %d tours" % (ms["secondes"], ms["stable"], ms.get("tours", 0)))
    if ms["U"] is None:
        check("4. mesures du bord", False, "etat : %s" % ms["etat"])
        return
    for k, nom in (("U", "U"), ("kappa", "kappa"), ("cb0", "c_b0")):
        check("4. %s, racine Qb = 200" % nom, proche(ms[k], ref[k], 1e-4),
              "%s = %.6f (scelle %.6f) ; ecart relatif %.1e ; tolerance 1e-4"
              % (nom, ms[k], ref[k], abs(ms[k] / ref[k] - 1.0)))
    Us = constantes(1, 4 / 9)["U_saut"]
    check("4. U sous U_saut", ms["U"] < Us, "U = %.6f < U_saut = %.6f ; U/U_saut = %.4f (scelle 0.9860)"
          % (ms["U"], Us, ms["U"] / Us))
    e = ms["ecart_U_moities"]
    check("4. derive negative de U (166-267 contre 64-165)", e < -1e-3,
          "U(64-165) = %.6f (scelle 1.236991) ; U(166-267) = %.6f (scelle 1.213319) ; ecart %+.4f %% "
          "(scelle -1.9137 %%) ; seuil : sous -0,1 %%" % (ms["U_64_165"], ms["U_166_267"], 100.0 * e))


def controle_5():
    print("--- controle 5 : lecture stricte, unite m = 1,5 ; echelon 4/9 ; racine Qb = 200 ; grille B ; "
          "trois frequences (w = 0,3 ; 0,5 ; 0,7 w_lim)")
    m, r, Qb, dt = 1.5, 4 / 9, 200, 1.0 / 12.0
    t_c5 = time.time()
    # nombres du calcul scelle (table de l'etape 2 et cas de l'etape 4, pas 1/12)
    ref = dict(U=1.2126508954106152, cb0=1.4397598234583615, t_passage=248.7392002613667)
    ref_f = (dict(omega_p=0.22643747563857541, t0=464.0, T_f=74.22647085692267, n=891, hi_lo=2.241748534625872,
                  cb_cas=1.4462744332247732, sin=0.4263791956637896, cos=0.3253759228058206),
             dict(omega_p=0.37342388093327994, t0=468.0, T_f=57.40964149399944, n=689, hi_lo=3.0084278530421273,
                  cb_cas=1.4379695965187884, sin=0.6212777771412771, cos=0.33548697851617154),
             dict(omega_p=0.5110181829502163, t0=474.3333333333333, T_f=39.82351415067341, n=478,
                  hi_lo=3.142010192950523, cb_cas=1.4254242076204044, sin=0.7045493965942186, cos=0.81367322274432))
    cst = constantes(m, r)
    Rj = pertes_racine(Qb, cst["Omega_s"])[1]
    ms = impulsion(m, r, Qb)
    print("    impulsion seule : %.1f s ; stable %s" % (ms["secondes"], ms["stable"]))
    if ms["U"] is None or ms["etat"] is not None:
        check("5. impulsion seule de l'unite", False, "etat : %s" % ms["etat"])
        return
    U, cb0, tp = ms["U"], ms["cb0"], ms["t_passage"]
    check("5a. U, c_b0 et passage a la prise de l'unite",
          proche(U, ref["U"], 1e-4) and proche(cb0, ref["cb0"], 1e-4) and abs(tp - ref["t_passage"]) <= 1e-3,
          "U = %.6f (scelle %.6f) ; c_b0 = %.6f (%.6f) ; passage a la cellule 267 : t = %.4f (%.4f)"
          % (U, ref["U"], cb0, ref["cb0"], tp, ref["t_passage"]))
    wlim, oms = sondes_grille_B(U, cb0, dt, Rj)
    M_repos = Milieu(1.0, dt, 0.0, Rj)
    parts = []
    for i, (om, rf) in enumerate(zip(oms, ref_f)):
        t_f = time.time()
        nom = "5.%d" % (i + 1)
        sp = M_repos.sonde(om)
        t0 = horaire_t0(N_CELLULES, sp["v_p"])
        att0 = attendues(U, cb0, om, dt, Rj, sp)
        fen = fenetre(att0)
        Tf = fen["T_f"]
        tau0 = tp + (t0 - 30.0)
        p_fen = indices(tau0, Tf, dt)[0] if (Tf is not None and Tf > 0) else []
        n_rec = int(math.ceil((t0 + DUREE) / dt - 1e-9)) + 1
        dans = bool(p_fen) and p_fen[0] >= 1 and p_fen[-1] + 1 <= n_rec - 1
        b = fen["battements"] or {}
        check(nom + " frequence, t0, fenetre et etat du cas",
              proche(om, rf["omega_p"], 1e-4) and abs(t0 - rf["t0"]) < 1e-9 and Tf is not None
              and abs(Tf - rf["T_f"]) <= 1e-2 and len(p_fen) == rf["n"] and fen["etat"] == "lisible" and dans,
              "omega_p = %.6f (scelle %.6f) ; t0 = %.4f (%.4f) ; T_f = %.4f (%.4f) ; %d echantillons (%d) ; "
              "battements hi_lo %.3f (%.3f), hi_s %.3f, s_lo %.3f ; etat : %s"
              % (om, rf["omega_p"], t0, rf["t0"], Tf if Tf else float("nan"), rf["T_f"], len(p_fen), rf["n"],
                 b.get("hi_lo", float("nan")), rf["hi_lo"], b.get("hi_s", float("nan")), b.get("s_lo", float("nan")),
                 fen["etat"]))
        if fen["etat"] != "lisible" or not dans:
            check(nom + " lecture stricte", False, "cas non lisible : aucune lecture")
            continue
        cb_cas = cb_moyen(ms["v_prise"], m, tp, Tf, dt)
        att = attendues(U, cb_cas, om, dt, Rj, sp)
        if att["lo"] is None or att["hi"] is None:
            check(nom + " lecture stricte", False, "avec c_b du cas une raie n'existe plus")
            continue
        lect = {}
        stables = True
        for ph in ("sin", "cos"):
            V = {}
            for s in (1, -1):
                o = tir(m, r, Qb, 12, t0, t0 + DUREE, (om, s, ph), PRISE, PRISE)
                stables = stables and o["stable"]
                V[s] = o["V"]
            hd = [0.5 * (a - c) for a, c in zip(V[1], V[-1])]
            hs = [0.5 * (a + c) for a, c in zip(V[1], V[-1])]
            lect[ph] = lire(hd, hs, tau0, att, Tf, dt)
        ls, lc = lect["sin"], lect["cos"]
        part = min(ls["part"], lc["part"])
        parts.append(part)
        print("    frequence %d : c_b du cas = %.6f (scelle %.6f) ; Omega_hi = %.6f ; Omega_lo = %.6f ; Omega_s = %.6f ; "
              "A_hi = %.4e et %.4e ; A_lo = %.4e et %.4e ; R = %.5f et %.5f ; quatre tirs et deux lectures en %.1f s"
              % (i + 1, cb_cas, rf["cb_cas"], att["hi"]["Omega"], att["lo"]["Omega"], att["s"]["Omega"], ls["A_hi"],
                 lc["A_hi"], ls["A_lo"], lc["A_lo"], ls["R"], lc["R"], time.time() - t_f))
        check(nom + " c_b du cas, tirs stables, sept colonnes, rang 7",
              proche(cb_cas, rf["cb_cas"], 1e-4) and stables
              and all(l["rang"] == 7 and l["n_colonnes"] == 7 and l["translation"] for l in lect.values()),
              "c_b du cas = %.6f (scelle %.6f) ; quatre tirs (deux phases, s = +1 et -1) stables : %s ; rangs %d et %d "
              "sur %d colonnes (six plus la translation)" % (cb_cas, rf["cb_cas"], stables, ls["rang"], lc["rang"],
                                                              ls["n_colonnes"]))
        check(nom + " part a des deux phases et du cas (la moins favorable)",
              abs(ls["part"] - rf["sin"]) <= 1e-3 and abs(lc["part"] - rf["cos"]) <= 1e-3
              and abs(part - min(rf["sin"], rf["cos"])) <= 1e-3,
              "phase sin : %.6f (scelle %.6f) ; phase cos : %.6f (scelle %.6f) ; a du cas = %.6f (scelle %.6f) ; "
              "tolerance 1e-3" % (ls["part"], rf["sin"], lc["part"], rf["cos"], part, min(rf["sin"], rf["cos"])))
    if len(parts) == 3:
        pmin = min(parts)
        check("5b. plus petite part a des trois frequences", abs(pmin - 0.3253759228058206) <= 1e-3,
              "parts a : %.4f ; %.4f ; %.4f (scelle 0.3254 ; 0.3355 ; 0.7045) ; la plus petite : %.6f (scelle 0.325376)"
              % (parts[0], parts[1], parts[2], pmin))
        check("5c. part a sous 0,50 (condition a : manque nettement)", pmin < 0.50,
              "a = %.4f < 0,50, a la frequence w = 0,3 w_lim ; trois frequences lisibles" % pmin)
    else:
        check("5b. trois lectures strictes", False, "%d lecture(s) sur trois" % len(parts))
    print("    duree du controle 5 : %.1f s" % (time.time() - t_c5))


def controle_6():
    print("--- controle 6 : lisibilite, unite m = 1,5 ; echelon 0,64 ; racine Qb = 100 ; grille B")
    m, r, Qb, dt = 1.5, 0.64, 100, 1.0 / 12.0
    ref = dict(U=1.0830678500714759, cb0=1.2064511209982658, kappa=0.10299142111496207)
    ref_om = (0.2128638177342078, 0.3535281214493381, 0.47969471675961783)
    ref_b = (0.8784892181426469, 1.223667971445043, 1.3204896911404314)
    ms = impulsion(m, r, Qb)
    print("    impulsion seule : %.1f s ; stable %s" % (ms["secondes"], ms["stable"]))
    if ms["U"] is None or ms["etat"] is not None:
        check("6. impulsion seule de l'unite", False, "etat : %s" % ms["etat"])
        return
    U, cb0 = ms["U"], ms["cb0"]
    check("6a. U, kappa et c_b0 de l'unite, remesures",
          proche(U, ref["U"], 1e-4) and proche(cb0, ref["cb0"], 1e-4) and proche(ms["kappa"], ref["kappa"], 1e-4),
          "U = %.6f (scelle %.6f) ; kappa = %.6f (%.6f) ; c_b0 = %.6f (%.6f) ; tolerance 1e-4 ; U < c_b0 : horizon"
          % (U, ref["U"], ms["kappa"], ref["kappa"], cb0, ref["cb0"]))
    Rj = pertes_racine(Qb, constantes(m, r)["Omega_s"])[1]
    wlim, oms = sondes_grille_B(U, cb0, dt, Rj)
    M = Milieu(1.0, dt, 0.0, Rj)
    bs, etats = [], []
    for om in oms:
        fen = fenetre(attendues(U, cb0, om, dt, Rj, M.sonde(om)))
        bs.append(fen["battements"]["hi_lo"])
        etats.append(fen["etat"])
    check("6b. frequences de la grille B et battements entre les deux raies",
          proche(wlim, 0.07020775406261892, 1e-4) and all(proche(a, c, 1e-4) for a, c in zip(oms, ref_om))
          and all(proche(a, c, 1e-4) for a, c in zip(bs, ref_b)),
          "w_lim = %.6f (scelle 0.070208) ; omega_p = %.6f ; %.6f ; %.6f (scelle %.6f ; %.6f ; %.6f) ; "
          "battements hi_lo = %.4f ; %.4f ; %.4f (scelle %.4f ; %.4f ; %.4f) ; tolerance 1e-4"
          % ((wlim,) + tuple(oms) + ref_om + tuple(bs) + ref_b))
    check("6c. battements sous le minimum de 2,0 : fenetre trop courte",
          all(x < 2.0 for x in bs) and all(e == "fenetre trop courte" for e in etats),
          "le plus grand des trois : %.4f < 2,0 ; etats : %s" % (max(bs), " ; ".join(etats)))


def main():
    print("ds_self_formed_front.py -- R152 : front forme de lui-meme sur une ligne a diodes ; "
          "verification en Python pur, pas 1/12")
    for c in (controle_1, controle_2, controle_3, controle_4, controle_5, controle_6):
        t = time.time()
        c()
        print("    (%s : %.1f s)" % (c.__name__, time.time() - t), flush=True)
    print("duree totale : %.1f s (visee : moins de 240 s sur un coeur)" % (time.time() - T_DEBUT))
    n = N_PASS + N_FAIL
    print("RESULT: %d/%d PASS; %d FAIL" % (N_PASS, n, N_FAIL))
    return 1 if N_FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
