#!/usr/bin/env python3
"""Equipe S1 -- simulation de la ligne (complement version 2, sections 3.1 a 3.6), ecrite depuis le complement seul.
Version 2 : seul ajout, la plus basse tension du tir (V_min) ; aucun nombre de tir ne change.

Tableaux numpy, une fonction de pas vectorisee, constantes des pertes recalculees depuis les dix nombres
du complement (tau_j, rho_j). Unites : L = 1 par bobine, C(0) = 1, phi = 1.

    tir(cfg) -> dict          un tir (ligne a diodes, ligne lineaire a front impose, soliton)
    constantes(m, r)          section 3.6
    pertes_coef, coef_pas     section 3.4
    pas_bobines               le pas des bobines (etapes 2 et 3), celui que l'exemple de pertes.json eprouve
    Milieu                    section 3.5 : relation de dispersion du schema, k(omega), omega(k), vitesse de groupe
"""
import cmath
import math
import numpy as np

L = 1.0
TAU = (0.3750011311, 2.458892714, 16.12302704, 105.719131, 693.2032448)
RHO = (1.577468631, 0.5240620506, 0.2170087337, 0.07519423656, 0.05717774114)
RAIDEUR_ECHELON = 0.9102392


# ------------------------------------------------------------------ loi des diodes (3.1)
def Q_de_V(V, m):
    if m == 1:
        return np.log1p(V)
    return ((1.0 + V) ** (1.0 - m) - 1.0) / (1.0 - m)


def V_de_Q(Q, m):
    if m == 1:
        return np.expm1(Q)
    return (1.0 + (1.0 - m) * Q) ** (1.0 / (1.0 - m)) - 1.0


def energie_condensateur(Q, m):
    """Integrale de V dQ depuis le repos, pour un condensateur entier de charge Q."""
    if m == 1:
        return np.expm1(Q) - Q
    p = (2.0 - m) / (1.0 - m)
    return ((1.0 + (1.0 - m) * Q) ** p - 1.0) / (2.0 - m) - Q


# ------------------------------------------------------------------ constantes nominales (3.6)
def _racine(f, a, b, tol=1e-15, tours=200):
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
    """Temps continu, sans pertes : k_c, bande, k_s (racine de U k = 2 c sin(k/2)) et Omega_s = U k_s."""
    kc = 2.0 * math.acos(U / c)
    g = lambda k: U * k - 2.0 * c * math.sin(k / 2.0)
    ks = _racine(g, kc, math.pi)
    return dict(k_c=kc, bande=-g(kc), k_s=ks, Omega_s=U * ks)


def constantes(m, r):
    """Tableau 3.6 pour la loi m et l'echelon r = C(V2)/C(0)."""
    V2 = r ** (-1.0 / m) - 1.0
    Q2 = float(Q_de_V(V2, m))
    I2 = math.sqrt(V2 * Q2)
    U = math.sqrt(V2 / (L * Q2))
    c2 = r ** -0.5
    pc = porteuse_continue(U, c2)
    return dict(m=m, r=r, V2=V2, Q2=Q2, I2=I2, U_saut=U, c2=c2, V_h=U ** (2.0 / m) - 1.0, E2=V2 + I2,
                Omega_s=pc["Omega_s"], k_s=pc["k_s"], bande=pc["bande"])


# ------------------------------------------------------------------ pertes (3.4)
def pertes_coef(pertes, Qb=None, Omega_s=None):
    """R0 et les cinq R_j (zeros si absents). pertes : 'aucune' | 'constante' | 'racine'."""
    zero = np.zeros(5)
    if pertes == "aucune":
        return dict(R0=0.0, Rj=zero, A=0.0, sections=False)
    if pertes == "constante":
        return dict(R0=Omega_s * L / Qb, Rj=zero, A=0.0, sections=False)
    if pertes == "racine":
        x = [(Omega_s * t) ** 2 for t in TAU]
        A = (Omega_s / Qb) / sum(rho * xx / (1.0 + xx) for rho, xx in zip(RHO, x))
        return dict(R0=0.0, Rj=A * np.array(RHO), A=A, sections=True)
    raise ValueError(pertes)


def coef_pas(dt, R0, Rj):
    tau = np.array(TAU)
    a = dt / (2.0 * tau)
    g = np.asarray(Rj, float) / (1.0 + a)
    beta = dt * (R0 + g.sum()) / (2.0 * L)
    cV = (dt / L) / (1.0 + beta)
    return dict(a=a, g=g, beta=beta, cI=(1.0 - beta) / (1.0 + beta), cV=cV, cJ=cV * g,
                e=(1.0 - a) / (1.0 + a), f=a / (1.0 + a))


def pas_bobines(I, mem, dV, co, sections=True):
    """Etapes 2 et 3 : I+ = cI I- + cV dV + somme_j cJ_j i_j- ; i_j+ = e_j i_j- + f_j (I+ + I-).
    I : (n,), mem : (5, n), dV = V_n - V_{n+1} : (n,)."""
    Ip = co["cI"] * I + co["cV"] * dV
    if not sections:
        return Ip, mem
    Ip = Ip + co["cJ"] @ mem
    memp = co["e"][:, None] * mem + co["f"][:, None] * (Ip + I)
    return Ip, memp


# ------------------------------------------------------------------ dispersion du schema (3.5)
class Milieu:
    """Etat uniforme de capacite C, pas dt, pertes (R0, Rj). Onde en exp(i(omega t - k n))."""

    def __init__(self, C, dt, R0=0.0, Rj=None):
        self.C, self.dt, self.R0 = float(C), float(dt), float(R0)
        rj = [0.0] * 5 if Rj is None else [float(x) for x in Rj]
        self.sec = [(R, t) for R, t in zip(rj, TAU) if R != 0.0]

    def G(self, theta):
        """Second membre : -cos^2(theta/2) C s_d (s_d L + R0 + somme R_j s_d tau_j/(1 + s_d tau_j))."""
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
            d = 1.0 + s * tau
            Z += R * s * tau / d
            Zp += R * tau / (d * d)
        ds = (1j / self.dt) * (1.0 + T * T)
        return -self.C * (-T * c2 * s * Z + c2 * (Z + s * Zp) * ds)

    def k_de_omega(self, omega):
        """k complexe pour omega reel ; Im k < 0 : l'onde decroit vers les n croissants."""
        S = self.G(omega * self.dt) / 4.0
        return 2.0 * cmath.asin(cmath.sqrt(S))

    def omega_de_k(self, k):
        """Pulsation complexe du mode oscillant de nombre d'onde reel k, et d omega/dk."""
        x = self.dt * math.sin(k / 2.0) / math.sqrt(L * self.C)
        if x >= 1.0:
            raise ValueError("au-dela de la coupure du schema")
        theta = complex(2.0 * math.asin(x))
        cible = 4.0 * math.sin(k / 2.0) ** 2
        for _ in range(60):
            d = (self.G(theta) - cible) / self.dG(theta)
            theta -= d
            if abs(d) < 1e-15 * (1.0 + abs(theta)):
                break
        return theta / self.dt, 2.0 * math.sin(k) / (self.dt * self.dG(theta))

    def mode(self, k):
        """(Omega, gamma, v) : partie reelle, taux de perte d'energie 2 Im omega, vitesse de groupe d Omega/dk."""
        w, dw = self.omega_de_k(k)
        return w.real, 2.0 * w.imag, dw.real

    def Omega(self, k):
        return self.omega_de_k(k)[0].real

    def sonde(self, omega_p):
        """Sonde de pulsation reelle : k_p = Re k(omega_p), puis v_p et gamma_p du mode de nombre d'onde k_p."""
        kp = self.k_de_omega(omega_p).real
        Om, gam, v = self.mode(kp)
        return dict(omega_p=omega_p, k_p=kp, v_p=v, gamma_p=gam, Omega_kp=Om, k_complexe=self.k_de_omega(omega_p))


def horaire_t0(N, v_p):
    """t0 = (1/6) x entier le plus proche de 6 (N/v_p + 60)."""
    return math.floor(6.0 * (N / v_p + 60.0) + 0.5) / 6.0


def kappa_front_impose(U, cb, W):
    return U ** 3 * (1 - 1 / U ** 2) * (1 / U ** 2 - 1 / cb ** 2) / ((1 - 1 / cb ** 2) * W)


# ------------------------------------------------------------------ soliton de Toda (10.1, point 5)
def soliton(q, n0, t, N, dt_demi=0.0):
    """Charges ln(1 + V_n(t)) et courants I_n(t - dt_demi) du soliton exact, pour N cellules."""
    n = np.arange(N, dtype=float)
    sh = math.sinh(q)
    X = q * (n - n0) - t * sh
    with np.errstate(over="ignore"):               # cosh^2 deborde loin du soliton : V y vaut 0
        V = sh * sh / np.cosh(X) ** 2
    Xc = q * (n - n0) - (t - dt_demi) * sh
    th = np.tanh(Xc)
    return np.log1p(V), sh * (th[1:] - th[:-1])


# ------------------------------------------------------------------ un tir
def fem(cfg, t, cst=None):
    """f.e.m. totale v_s(t) = e(t) + p(t) (section 3.3), t tableau. Renvoie (v_s, eps)."""
    t = np.asarray(t, float)
    sonde = cfg.get("sonde")
    t0 = cfg.get("t0", sonde["t0"] if sonde else 30.0)
    v = np.zeros_like(t)
    if cst is not None:
        v += cst["E2"] * 0.5 * (1.0 + np.tanh((t - t0) / RAIDEUR_ECHELON))
    eps = None
    if sonde and sonde.get("s", 0) != 0:
        if "eps" in sonde:
            eps = sonde["eps"]
        elif cfg.get("front_impose") is not None:
            eps = 1e-3
        elif cst is not None:
            eps = 1e-3 * cst["V2"]
        else:
            raise ValueError("amplitude de sonde non definie")
        om = sonde["omega"]
        ph = sonde.get("phase", "sin")
        if ph == "sin":
            f = np.sin(om * (t - t0 + 1.0))
        elif ph == "cos":
            f = np.cos(om * (t - t0 + 1.0))
        elif ph == "r141":                       # controle 1 : p en sin(omega_p t)
            f = np.sin(om * t)
        else:
            raise ValueError(ph)
        v += 2.0 * sonde["s"] * eps * f * 0.5 * (1.0 + np.tanh((t - 30.0) / 6.0)) \
            * 0.5 * (1.0 - np.tanh((t - (t0 - 1.0)) / 3.0))
    return v, eps


def tir(cfg):
    """Un tir. cfg (dict) :
      m            0.5, 0.75, 1, 1.5, ou None pour la ligne lineaire
      r            rapport C(V2)/C(0) de l'echelon, ou None (pas d'echelon de f.e.m.)
      pertes       'aucune' | 'constante' | 'racine' ; Qb ; Omega_s (facultatif : sinon tableau 3.6, ou U k_s du front)
      dt, N (400), prise (267), t_fin
      sonde        None ou dict(omega, s, phase 'sin'|'cos'|'r141', t0[, eps])
      t0           depart de l'echelon ou du front (defaut : sonde['t0'], sinon 30)
      front_impose None ou dict(U, cb, W) : ligne lineaire a capacite commandee
      soliton      None ou dict(q, n0, t) : soliton de Toda ajoute au pas entier t
      enregistre   liste de cellules (chaque pas entier), ou 'toutes' (avec pas_enr, defaut 1)
      bilans       liste d'instants ou sont lus les bilans de 10.1 point 2 (defaut : [t_fin]) ; None pour s'en passer
    Retour : t, V (pas, cellules), cellules, bilans, hors_domaine, stable, c_max, Qfin, Ifin, t_arret, constantes.
    V_max et V_min : plus haute et plus basse tension du tir, toutes cellules et tous pas entiers confondus.
    """
    m, r = cfg.get("m"), cfg.get("r")
    N = cfg.get("N", 400)
    dt = float(cfg["dt"])
    fi = cfg.get("front_impose")
    sonde = cfg.get("sonde")
    t0 = cfg.get("t0", sonde["t0"] if sonde else 30.0)
    nonlin = m is not None
    if nonlin and fi is not None:
        raise ValueError("front impose : ligne lineaire seulement")
    cst = constantes(m, r) if (nonlin and r is not None) else None

    pertes = cfg.get("pertes", "aucune")
    Omega_s = cfg.get("Omega_s")
    if pertes != "aucune" and Omega_s is None:
        Omega_s = cst["Omega_s"] if cst is not None else porteuse_continue(fi["U"], fi["cb"])["Omega_s"]
    pc = pertes_coef(pertes, cfg.get("Qb"), Omega_s)
    co = coef_pas(dt, pc["R0"], pc["Rj"])
    sections = pc["sections"]
    R0, Rj = pc["R0"], pc["Rj"]
    Lj = Rj * np.array(TAU)

    P = int(math.ceil(cfg["t_fin"] / dt - 1e-9))
    t_ent = np.arange(P + 1) * dt
    vs, eps = fem(cfg, t_ent[:-1] + 0.5 * dt, cst)

    enr = cfg.get("enregistre", [cfg.get("prise", 267)])
    if isinstance(enr, str):
        pas_enr = int(cfg.get("pas_enr", 1))
        cells = np.arange(N)
    else:
        pas_enr = 1
        cells = np.array(list(enr), dtype=int)
    idx_enr = np.arange(0, P + 1, pas_enr)
    rec = np.full((len(idx_enr), len(cells)), np.nan)

    bil_t = cfg.get("bilans", [cfg["t_fin"]])
    bil_p = {} if bil_t is None else {int(round(tb / dt)): tb for tb in bil_t}
    compte = bool(bil_p)
    bilans = []

    sol = cfg.get("soliton")
    p_sol = int(round(sol["t"] / dt)) if sol else -1

    Q = np.zeros(N)
    I = np.zeros(N - 1)
    mem = np.zeros((5, N - 1))
    nn = np.arange(N, dtype=float)
    if fi is not None:
        Uf, Wf, delta = fi["U"], fi["W"], 1.0 - 1.0 / fi["cb"] ** 2
    ex = None if (not nonlin or m == 1) else 1.0 / (1.0 - m)

    hors, t_arret = False, None
    vmax = 0.0
    vmin = 0.0
    cmin = 1.0
    S_ig = S_igc = E_f = E_r = E_d = 0.0
    ig_prec = ic_prec = V0_prec = VN_prec = 0.0
    cI, cV, cJ, ce, cf = co["cI"], co["cV"], co["cJ"], co["e"][:, None], co["f"][:, None]

    for p in range(P + 1):
        if p == p_sol:
            dQ, dI = soliton(sol["q"], sol["n0"], 0.0, N, dt_demi=0.5 * dt)
            Q = Q + dQ
            I = I + dI
        # --- etape 1 : tensions
        if nonlin:
            Qe = Q.copy()
            Qe[0] *= 2.0
            Qe[-1] *= 2.0
            if m == 1:
                V = np.expm1(Qe)
            else:
                arg = 1.0 + (1.0 - m) * Qe
                if arg.min() <= 0.0:
                    hors, t_arret = True, p * dt
                    break
                V = arg ** ex - 1.0
            s0 = V[0] / Q[0] if abs(Q[0]) >= 1e-8 else 2.0
            sN = V[-1] / Q[-1] if abs(Q[-1]) >= 1e-8 else 2.0
        else:
            if fi is not None:
                C = 1.0 - delta * 0.5 * (1.0 - np.tanh((nn - Uf * (p * dt - t0)) / Wf))
                cm = C.min()
                if cm < cmin:
                    cmin = cm
            else:
                C = np.full(N, float(cfg.get("C_uniforme", 1.0)))
                cmin = min(cmin, C[0])
            V = Q / C
            V[0] *= 2.0
            V[-1] *= 2.0
            s0, sN = 2.0 / C[0], 2.0 / C[-1]
        vm = V.max()
        if vm > vmax:
            vmax = vm
        vn = V.min()
        if vn < vmin:
            vmin = vn
        if not np.isfinite(vm):
            t_arret = p * dt
            break
        if p % pas_enr == 0:
            rec[p // pas_enr] = V[cells]
        # --- etapes 2 et 3 : courants, memoires
        Ip = cI * I + cV * (V[:-1] - V[1:])
        if sections:
            Ip += cJ @ mem
            memp = ce * mem + cf * (Ip + I)
        else:
            memp = mem
        # --- bilans (10.1, point 2)
        if compte:
            if p > 0:
                E_f += dt * ig_prec * 0.5 * (V0_prec + V[0])
                E_r += dt * ic_prec * 0.5 * (VN_prec + V[-1])
            Ib = 0.5 * (I + Ip)
            D = R0 * float(Ib @ Ib)
            if sections:
                dj = Ib[None, :] - 0.5 * (mem + memp)
                D += float(Rj @ np.einsum("ij,ij->i", dj, dj))
            if p in bil_p:
                if nonlin:
                    wc = energie_condensateur(Qe, m)
                    wc[0] *= 0.5
                    wc[-1] *= 0.5
                    E_cap = float(wc.sum())
                else:
                    E_cap = float(0.5 * (Q * V).sum())
                E_bob = 0.5 * L * float(I @ Ip)
                E_sec = 0.5 * float(Lj @ np.einsum("ij,ij->i", mem, memp)) if sections else 0.0
                E_dis = E_d + 0.5 * dt * D
                E_lig = E_cap + E_bob + E_sec
                defaut = E_lig + E_r + E_dis - E_f
                sq = float(Q.sum())
                bilans.append(dict(
                    t=p * dt, charge_ligne=sq, charge_comptee=dt * S_igc, charge_entree=dt * S_ig,
                    ecart_charge=abs(sq - dt * S_igc), seuil_charge=1e-6 * dt * S_ig,
                    ecart_charge_relatif=(abs(sq - dt * S_igc) / abs(dt * S_ig) if S_ig != 0 else None),
                    E_fournie=E_f, E_rendue=E_r, E_dissipee=E_dis, E_condensateurs=E_cap, E_bobines=E_bob,
                    E_sections=E_sec, E_ligne=E_lig, defaut=defaut,
                    defaut_relatif=(defaut / E_f if E_f != 0 else None)))
            E_d += dt * D
        if p == P:
            break
        # --- etape 4 : charges, f.e.m. prise a t + dt/2
        a0, aN = 0.5 * dt * s0, 0.5 * dt * sN
        Qn = Q.copy()
        Qn[1:-1] += dt * (Ip[:-1] - Ip[1:])
        Qn[0] = (Q[0] * (1.0 - a0) + dt * (vs[p] - Ip[0])) / (1.0 + a0)
        Qn[-1] = (Q[-1] * (1.0 - aN) + dt * Ip[-1]) / (1.0 + aN)
        if compte:
            ig_prec = vs[p] - s0 * 0.5 * (Q[0] + Qn[0])
            ic_prec = sN * 0.5 * (Q[-1] + Qn[-1])
            V0_prec, VN_prec = V[0], V[-1]
            S_ig += ig_prec
            S_igc += ig_prec - ic_prec
        Q, I, mem = Qn, Ip, memp

    if nonlin:
        c_max = (1.0 + vmax) ** (m / 2.0) if np.isfinite(vmax) else float("inf")
    else:
        c_max = 1.0 / math.sqrt(cmin)
    fini = bool(np.isfinite(Q).all() and np.isfinite(vmax))
    return dict(t=t_ent[idx_enr], V=rec, cellules=cells, bilans=bilans, hors_domaine=hors, t_arret=t_arret,
                c_max=c_max, V_max=float(vmax), V_min=float(vmin), stable=bool(fini and dt < 1.0 / c_max), fini=fini, Qfin=Q, Ifin=I,
                constantes=cst, eps=eps, t0=t0, dt=dt, pertes=dict(R0=R0, Rj=Rj.tolist(), A=pc["A"], Omega_s=Omega_s))
