#!/usr/bin/env python3
# -*- coding: ascii -*-
"""R154 : unicite du noeud de Johns, role de la symetrie miroir, famille chirale.

Objet
-----
Le noeud condense symetrique de Johns (methode TLM) est une matrice de
diffusion S reelle 12 x 12 (6 bras, 2 polarisations par bras, sans stubs).
Ce script verifie de facon autonome les enonces de l'entree R154 :
  - sous le groupe complet du cube O_h (48 elements, miroirs inclus) il n'y a
    que 16 matrices orthogonales invariantes, 4 avec les conditions de charge
    et de flux, et le noeud de Johns est la seule isotrope a vitesse 1/2 ;
  - sous les 24 rotations seules il existe une famille continue chirale
    S(theta) = U(theta/2) S U(theta/2)^T, de meme limite continue, qui dedouble
    les deux polarisations circulaires et perd la loi de Gauss a q fini ;
  - la famille dite "rotation" est anisotrope.

Ce que le script refait
-----------------------
Tout est construit ici : ports, representation de O_h, matrice de Johns,
projecteurs, famille, matrice de Bloch, valeurs propres (methode de Jacobi
complexe ecrite dans le script). Python pur, bibliotheque standard seule,
aucun fichier lu.

Ce que le script ne refait pas
------------------------------
  - aucune recherche bibliographique (la nouveaute n'est pas etablie ici) ;
  - aucune demonstration analytique de la loi de dedoublement : elle est
    verifiee numeriquement sur trois directions et un petit q (q = 0.02).
    La loi w = q/2 +- q^2 tan(theta/2)/8 (1 - I4/2) est l'ordre dominant :
    le controle porte sur le demi-ecart entre les deux ondes (a 1e-3), et
    sur le fait que leur centre ne s'ecarte de q/2 qu'a l'ordre q^3 ;
  - aucune simulation temporelle en espace reel ;
  - l'erreur de vitesse au pire est prise sur un jeu reduit de 19 directions
    (triplets entiers 0..2), pas sur toute la sphere ;
  - l'enonce "16 solutions" repose sur l'algebre (4 projecteurs orthogonaux
    engendrant l'espace invariant de dimension 4), pas sur une recherche
    exhaustive numerique.

Conventions
-----------
Port (a, s, p) : bras a, cote s = +1 ou -1, polarisation p differente de a.
La tension d'un port se transforme comme la composante p d'un vecteur polaire.
Connexion : l'onde sortant par (a, s, p) entre par (a, -s, p) de la cellule
voisine, avec la phase exp(-i s q_a). Pulsations : valeurs propres exp(-i w)
de P(q) S. Un pas de temps par diffusion ; vitesse de Johns = 1/2.
"""
import cmath
import itertools
import math
import sys
import time

T0 = time.time()
N = 12
PORTS = [(a, s, p) for a in range(3) for s in (1, -1) for p in range(3) if p != a]
IDX = {pt: i for i, pt in enumerate(PORTS)}
NPASS = 0
NFAIL = 0


def check(nom, condition, detail=""):
    global NPASS, NFAIL
    if condition:
        NPASS += 1
    else:
        NFAIL += 1
    print("%s  %s  %s" % ("PASS" if condition else "FAIL", nom, detail))


# ---------------------------------------------------------------- algebre
def zeros():
    return [[0.0] * N for _ in range(N)]


def ident():
    return [[1.0 if i == j else 0.0 for j in range(N)] for i in range(N)]


def mul(A, B):
    Bt = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in Bt] for row in A]


def tr(A):
    return [list(r) for r in zip(*A)]


def lin(*termes):
    """Combinaison lineaire : lin((c1, A1), (c2, A2), ...)."""
    R = zeros()
    for c, A in termes:
        for i in range(N):
            Ri, Ai = R[i], A[i]
            for j in range(N):
                Ri[j] += c * Ai[j]
    return R


def dist(A, B):
    return max(abs(A[i][j] - B[i][j]) for i in range(N) for j in range(N))


TOL = 1e-12


# ---------------------------------------------------------------- groupe
def groupe():
    out = []
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((-1, 1), repeat=3):
            # R e_j = sg[j] e_perm[j]
            R = [[0] * 3 for _ in range(3)]
            for j in range(3):
                R[perm[j]][j] = sg[j]
            out.append(R)
    return out


def det3(R):
    return (R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1])
            - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
            + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]))


def action(R):
    """Action sur les ports : colonne c -> ligne dest[c], signe sig[c]."""
    dest, sig = [0] * N, [0] * N
    for c, (a, s, p) in enumerate(PORTS):
        a2 = [i for i in range(3) if R[i][a] != 0][0]
        s2 = s * R[a2][a]
        p2 = [i for i in range(3) if R[i][p] != 0][0]
        dest[c] = IDX[(a2, s2, p2)]
        sig[c] = R[p2][p]
    return dest, sig


def conj_g(g, M):
    """g M g^T pour une permutation signee g."""
    dest, sig = g
    R = zeros()
    for i in range(N):
        for j in range(N):
            R[dest[i]][dest[j]] = sig[i] * sig[j] * M[i][j]
    return R


def mat_g(g):
    dest, sig = g
    R = zeros()
    for c in range(N):
        R[dest[c]][c] = float(sig[c])
    return R


G3 = groupe()
GA = [action(R) for R in G3]
DET = [det3(R) for R in G3]
ROT = [g for g, d in zip(GA, DET) if d == 1]
MIROIR = action([[-1, 0, 0], [0, 1, 0], [0, 0, 1]])
PARITE = action([[-1, 0, 0], [0, -1, 0], [0, 0, -1]])


def invariante(M, elems):
    return max(dist(conj_g(g, M), M) for g in elems)


def dim_invariants(elems, symetrique=False):
    """Nombre d'orbites de couples (i, j) non annulees par un signe."""
    vu = {}
    n = 0
    for depart in itertools.product(range(N), repeat=2):
        if depart in vu:
            continue
        vu[depart] = 1
        pile = [depart]
        ok = True
        while pile:
            (i, j) = pile.pop()
            sg0 = vu[(i, j)]
            images = [((d[i], d[j]), sg0 * s[i] * s[j]) for d, s in elems]
            if symetrique:
                images.append(((j, i), sg0))
            for cle, sg in images:
                if cle in vu:
                    if vu[cle] != sg:
                        ok = False
                else:
                    vu[cle] = sg
                    pile.append(cle)
        if ok:
            n += 1
    return n


# ---------------------------------------------------------------- Johns
def johns():
    S = zeros()
    for c, (a, s, p) in enumerate(PORTS):
        t = 3 - a - p
        for s2 in (1, -1):
            S[IDX[(t, s2, p)]][c] = 0.5          # meme polarisation, axe tiers
            S[IDX[(p, s2, a)]][c] = 0.5 * s * s2  # couplage croise
    return S


SJ = johns()

print("R154 : noeud de Johns, symetrie miroir, famille chirale")
print("--- 1. matrice de Johns ---")
vals = sorted(set(round(x, 12) for r in SJ for x in r))
check("1a entrees dans {0, +1/2, -1/2}", vals == [-0.5, 0.0, 0.5], str(vals))
check("1b symetrique", dist(SJ, tr(SJ)) < TOL)
check("1c S^2 = 1", dist(mul(SJ, SJ), ident()) < TOL)
check("1d groupe : 48 elements, 24 rotations", len(GA) == 48 and len(ROT) == 24)
check("1e invariante par les 48 elements de O_h", invariante(SJ, GA) < TOL,
      "ecart max %.1e" % invariante(SJ, GA))

print("--- 2. espace des matrices invariantes ---")
d48, d24, d24s, d48s = (dim_invariants(GA), dim_invariants(ROT),
                        dim_invariants(ROT, True), dim_invariants(GA, True))
check("2a dimension 4 sous O_h", d48 == 4, "trouve %d" % d48)
check("2b dimension 4 symetrique sous O_h", d48s == 4, "trouve %d" % d48s)
check("2c dimension 8 sous les 24 rotations", d24 == 8, "trouve %d" % d24)
check("2d dont 6 symetriques", d24s == 6, "trouve %d" % d24s)
chi = [sum(s[c] for c in range(N) if d[c] == c) for d, s in GA]
n48 = sum(x * x for x in chi) / 48.0
n24 = sum(x * x for x, dd in zip(chi, DET) if dd == 1) / 24.0
check("2e recoupement par les caracteres (4 et 8)", n48 == 4.0 and n24 == 8.0,
      "%.1f et %.1f" % (n48, n24))


# ---------------------------------------------------------------- projecteurs
def projecteur(bloc, parite):
    P = zeros()
    for R, g, d in zip(G3, GA, DET):
        Rp = [[d * x for x in row] for row in R]       # partie propre
        t = Rp[0][0] + Rp[1][1] + Rp[2][2]
        absdet = det3([[abs(x) for x in row] for row in Rp])
        c = t if bloc == "T1" else t * absdet           # T2 = T1 x A2
        if parite == "u":
            c *= d
        dest, sig = g
        for k in range(N):
            P[dest[k]][k] += c * sig[k]
    return [[3.0 / 48.0 * x for x in row] for row in P]


PE, PH = projecteur("T1", "u"), projecteur("T1", "g")
PG, PU = projecteur("T2", "g"), projecteur("T2", "u")

# vecteurs de charge (somme par polarisation) et de flux (circulation)
UE = [[1.0 if PORTS[k][2] == p else 0.0 for k in range(N)] for p in range(3)]
WH = [[0.0] * N for _ in range(3)]
for k, (a, s, p) in enumerate(PORTS):
    # s * (e_a x e_p) : composante sur l'axe tiers
    t = 3 - a - p
    signe = 1 if (a, p) in ((0, 1), (1, 2), (2, 0)) else -1
    WH[t][k] = float(s * signe)


def ligne_fois(v, M):
    return [sum(v[i] * M[i][j] for i in range(N)) for j in range(N)]


def charge_ok(S):
    return all(max(abs(x - y) for x, y in zip(ligne_fois(u, S), u)) < TOL for u in UE)


def flux_ok(S):
    return all(max(abs(x + y) for x, y in zip(ligne_fois(w, S), w)) < TOL for w in WH)


# ---------------------------------------------------------------- Bloch
def jacobi_hermitien(H):
    """Vecteurs propres d'une matrice hermitienne (Jacobi cyclique complexe)."""
    n = len(H)
    H = [row[:] for row in H]
    V = [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    for _ in range(60):
        off = sum(abs(H[i][j]) ** 2 for i in range(n) for j in range(i + 1, n))
        if off < 1e-30:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                b = H[p][q]
                ab = abs(b)
                if ab < 1e-300:
                    continue
                e = b / ab
                th = 0.5 * math.atan2(2 * ab, (H[p][p] - H[q][q]).real)
                c, s = math.cos(th), math.sin(th)
                u, w = s * e.conjugate(), s * e
                for M in (H, V):
                    for k in range(n):
                        x, y = M[k][p], M[k][q]
                        M[k][p] = c * x + u * y
                        M[k][q] = -w * x + c * y
                rp, rq = H[p], H[q]
                H[p] = [c * x + w * y for x, y in zip(rp, rq)]
                H[q] = [-u * x + c * y for x, y in zip(rp, rq)]
    return V


def pulsations(S, q):
    """Pulsations w (triees) telles que exp(-i w) soit valeur propre de P(q) S."""
    M = [[0j] * N for _ in range(N)]
    for c, (a, s, p) in enumerate(PORTS):
        r = IDX[(a, -s, p)]
        ph = cmath.exp(-1j * s * q[a])
        Sc = S[c]
        M[r] = [ph * x for x in Sc]
    for coef in (0.6180339887, 1.3247179572, 0.2360679775):
        # K = A + coef * B hermitienne, A = (M + M^+)/2, B = (M - M^+)/(2i)
        K = [[0.5 * (M[i][j] + M[j][i].conjugate())
              + coef * (M[i][j] - M[j][i].conjugate()) / 2j
              for j in range(N)] for i in range(N)]
        V = jacobi_hermitien(K)
        ws, pire = [], 0.0
        for k in range(N):
            v = [V[i][k] for i in range(N)]
            Mv = [sum(M[i][j] * v[j] for j in range(N)) for i in range(N)]
            lam = sum(v[i].conjugate() * Mv[i] for i in range(N))
            res = math.sqrt(sum(abs(Mv[i] - lam * v[i]) ** 2 for i in range(N)))
            pire = max(pire, res)
            ws.append(-cmath.phase(lam))
        if pire < 1e-9:
            return sorted(ws)
    raise RuntimeError("valeurs propres non resolues")


def unite(d):
    n = math.sqrt(sum(x * x for x in d))
    return [x / n for x in d]


DIRS = {"[100]": unite((1, 0, 0)), "[110]": unite((1, 1, 0)), "[111]": unite((1, 1, 1))}


def i4(n):
    return 4.0 * (n[0] ** 2 * n[1] ** 2 + n[1] ** 2 * n[2] ** 2 + n[2] ** 2 * n[0] ** 2)


def vitesses(S, n, q=0.01):
    """Vitesses w/q des branches 0 < w < 3q."""
    ws = pulsations(S, [q * x for x in n])
    return [w / q for w in ws if 1e-9 < w < 3 * q]


print("--- 3. solutions sous O_h ---")
PROJ = [PE, PH, PG, PU]
okp = all(dist(mul(P, P), P) < TOL and invariante(P, GA) < TOL
          and abs(sum(P[i][i] for i in range(N)) - 3) < TOL for P in PROJ)
okp = okp and dist(lin(*[(1.0, P) for P in PROJ]), ident()) < TOL
okp = okp and all(dist(mul(PROJ[i], PROJ[j]), zeros()) < TOL
                  for i in range(4) for j in range(4) if i != j)
check("3a quatre projecteurs invariants de rang 3, orthogonaux, de somme 1", okp)
check("3b Johns = P_E - P_H + P_T2g - P_T2u",
      dist(SJ, lin((1, PE), (-1, PH), (1, PG), (-1, PU))) < TOL)
SOL = {}
for e in itertools.product((1, -1), repeat=4):
    SOL[e] = lin(*[(float(x), P) for x, P in zip(e, PROJ)])
n_orth = sum(1 for S in SOL.values()
             if dist(mul(S, tr(S)), ident()) < TOL and invariante(S, GA) < TOL)
distinctes = all(dist(SOL[a], SOL[b]) > 0.1 for a in SOL for b in SOL if a < b)
check("3c 16 solutions orthogonales invariantes, distinctes (dimension 4 => pas d'autre)",
      n_orth == 16 and distinctes, "trouve %d" % n_orth)
CF = [e for e, S in SOL.items() if charge_ok(S) and flux_ok(S)]
check("3d 4 solutions avec charge et flux", len(CF) == 4 and all(e[:2] == (1, -1) for e in CF),
      "signes (E,H,T2g,T2u) : %s" % sorted(CF))
isotropes = []
for e in sorted(CF):
    vs = [vitesses(SOL[e], n) for n in DIRS.values()]
    iso = all(len(v) == 2 and max(abs(x - 0.5) for x in v) < 1e-4 for v in vs)
    print("      signes %s : v[100]=%s v[110]=%s v[111]=%s" % (
        e, *[[round(x, 4) for x in v] for v in vs]))
    if iso:
        isotropes.append(e)
check("3e Johns seule isotrope a vitesse 1/2 parmi ces 4", isotropes == [(1, -1, 1, -1)],
      str(isotropes))

print("--- 4. famille chirale S(theta) = U(theta/2) S U(theta/2)^T ---")
# entrelaceur J : T2g -> T2u, commutant avec les 24 rotations
GEN = [[math.sin(1.0 + 7.0 * i + 13.0 * j + 0.5 * i * j) for j in range(N)] for i in range(N)]
XM = zeros()
for g in ROT:
    XM = lin((1.0, XM), (1.0 / 24.0, conj_g(g, GEN)))
J = mul(PU, mul(XM, PG))
nj = math.sqrt(sum(J[i][j] ** 2 for i in range(N) for j in range(N)) / 3.0)
J = [[x / nj for x in row] for row in J]
check("4a entrelaceur isometrique T2g -> T2u, invariant par rotation",
      nj > 1e-3 and dist(mul(tr(J), J), PG) < 1e-10 and dist(mul(J, tr(J)), PU) < 1e-10
      and invariante(J, ROT) < 1e-10)


def U_rot(th):
    return lin((1, PE), (1, PH), (math.cos(th), PG), (math.cos(th), PU),
               (math.sin(th), J), (-math.sin(th), tr(J)))


def S_fam(th):
    U = U_rot(th / 2.0)
    return mul(U, mul(SJ, tr(U)))


def S_rotation(th):
    """Famille 'rotation' : +1 sur E, -1 sur H, rotation d'angle th sur le bloc T2."""
    return lin((1, PE), (-1, PH), (math.cos(th), PG), (math.cos(th), PU),
               (math.sin(th), J), (-math.sin(th), tr(J)))


def type_couplage(src, dst):
    (a, s, p), (a2, s2, p2) = src, dst
    if src == dst:
        return "propre"
    if a2 == a and p2 == p:
        return "droit"
    if a2 == a:
        return "droit_tourne" if s2 == -s else "meme_bras"
    if p2 == p or (a2 == p and p2 == a):
        return "johns"
    return "interdit"


for th in (0.2, 0.5, 1.0):
    S = S_fam(th)
    c, s = math.cos(th), math.sin(th)
    attendu = {"propre": 0.0, "meme_bras": 0.0, "johns": (1 + c) / 4, "droit": (1 - c) / 2,
               "droit_tourne": s / 2, "interdit": s / 4}
    ec = max(abs(abs(S[i][j]) - attendu[type_couplage(PORTS[j], PORTS[i])])
             for i in range(N) for j in range(N))
    e_sym = dist(S, tr(S))
    e_ort = dist(mul(S, S), ident())
    e_rot = invariante(S, ROT)
    e_mir = dist(conj_g(MIROIR, S), S)
    e_img = max(dist(conj_g(MIROIR, S), S_fam(-th)), dist(conj_g(PARITE, S), S_fam(-th)))
    check("4b theta=%.1f symetrique, orthogonale, S^2=1" % th, e_sym < 1e-10 and e_ort < 1e-10)
    check("4c theta=%.1f invariante par les 24 rotations" % th, e_rot < 1e-10)
    check("4d theta=%.1f NON invariante par un miroir" % th, e_mir > 0.05,
          "ecart %.4f" % e_mir)
    check("4e theta=%.1f image miroir = S(-theta)" % th, e_img < 1e-10)
    check("4f theta=%.1f charge et flux conserves" % th, charge_ok(S) and flux_ok(S))
    check("4g theta=%.1f coefficients (1+cos)/4, (1-cos)/2, sin/2, sin/4" % th, ec < 1e-10,
          "valeurs %.4f %.4f %.4f %.4f" % ((1 + c) / 4, (1 - c) / 2, s / 2, s / 4))
SPI = S_fam(math.pi)
decouple = all(abs(SPI[i][j] - (1.0 if type_couplage(PORTS[j], PORTS[i]) == "droit" else 0.0))
               < 1e-10 for i in range(N) for j in range(N))
check("4h theta=pi : lignes decouplees (transmission droite pure)", decouple)

print("--- 5. dispersion sur reseau cubique ---")
Q = 0.02
TH = 1.0
tt = math.tan(TH / 2) / 8
S1 = S_fam(TH)
for nom, n in DIRS.items():
    qv = [Q * x for x in n]
    wj = pulsations(SJ, qv)
    tj = [w for w in wj if 0.3 * Q < w < 0.8 * Q]
    nzj = sum(1 for w in wj if abs(w) < 1e-9)
    check("5a Johns %s : deux ondes de meme pulsation, deux modes immobiles" % nom,
          len(tj) == 2 and abs(tj[0] - tj[1]) < 1e-11 and nzj == 2,
          "w/q = %.8f, ecart %.1e" % (tj[0] / Q, abs(tj[0] - tj[1])))
    w1 = pulsations(S1, qv)
    t1 = [w for w in w1 if 0.3 * Q < w < 0.8 * Q]
    att = tt * Q * Q * (1 - i4(n) / 2)
    rg = (t1[1] - t1[0]) / 2 / att
    check("5b theta=1 %s : demi-ecart = q^2 tan(theta/2)/8 (1 - I4/2) a 1e-3" % nom,
          len(t1) == 2 and abs(rg - 1) < 1e-3,
          "mesure/formule %.6f (I4 = %.4f, demi-ecart %.4e)" % (rg, i4(n), (t1[1] - t1[0]) / 2))
    # centre des deux ondes : q/2 a l'ordre q^2, decalage commun d'ordre q^3
    c1 = (t1[0] + t1[1]) / 2 - Q / 2
    wd = pulsations(S1, [0.5 * x for x in qv])
    td = [w for w in wd if 0.15 * Q < w < 0.4 * Q]
    c2 = (td[0] + td[1]) / 2 - Q / 4
    if abs(c1) < 1e-11:
        okc, det = True, "decalage %.1e (nul)" % c1
    else:
        okc, det = 7.0 < c1 / c2 < 9.0, "decalage %.3e, rapport q / (q/2) = %.3f (8 attendu)" % (c1, c1 / c2)
    check("5b' theta=1 %s : centre = q/2 + terme d'ordre q^3" % nom, okc, det)
    lents = sorted(abs(w) for w in w1)[:2]
    att_l = tt * Q * Q * i4(n)
    if i4(n) == 0:
        check("5c theta=1 %s : pas de mode lent (deux modes immobiles)" % nom,
              max(lents) < 1e-9, "max |w| = %.1e" % max(lents))
    else:
        rl = [x / att_l for x in lents]
        check("5c theta=1 %s : mode lent w = +-q^2 tan(theta/2)/8 I4 a 1e-3 (Gauss perdu)" % nom,
              all(abs(x - 1) < 1e-3 for x in rl),
              "rapports %.6f %.6f ; w = %.3e" % (rl[0], rl[1], lents[0]))
w0 = pulsations(S1, [0.0, 0.0, 0.0])
par = sorted(abs(w) for w in w0)
check("5d theta=1, q=0 : 6 modes a 0 et 6 modes parasites a pi -+ theta",
      max(par[:6]) < 1e-9 and max(abs(x - (math.pi - TH)) for x in par[6:]) < 1e-9,
      "|w| parasites = %.6f" % par[6])

print("--- 6. erreur de vitesse au pire, 10 mailles par longueur d'onde ---")
JEU = sorted(set(tuple(unite(d)) for d in itertools.product(range(3), repeat=3) if any(d)))
QN = 2 * math.pi / 10


def pire_erreur(S):
    pire = 0.0
    for n in JEU:
        ws = pulsations(S, [QN * x for x in n])
        br = [w for w in ws if 0.3 * QN < w < 0.8 * QN]
        if len(br) != 2:
            return float("nan")
        pire = max(pire, max(abs(w / QN / 0.5 - 1) for w in br))
    return 100 * pire


ej, e1 = pire_erreur(SJ), pire_erreur(S1)
print("      jeu reduit : %d directions (triplets entiers 0..2, normalises)" % len(JEU))
check("6a Johns : 0.570 %", abs(ej - 0.570) < 0.001, "trouve %.4f %%" % ej)
check("6b theta=1 : 8.45 %", abs(e1 - 8.451) < 0.005, "trouve %.4f %%" % e1)
check("6c la famille est moins precise que Johns", e1 > 10 * ej, "rapport %.1f" % (e1 / ej))

print("--- 7. famille rotation ---")
SR = S_rotation(0.7)
check("7a orthogonale, invariante par rotation, charge et flux, non symetrique",
      dist(mul(SR, tr(SR)), ident()) < 1e-10 and invariante(SR, ROT) < 1e-10
      and charge_ok(SR) and flux_ok(SR) and dist(SR, tr(SR)) > 0.05)
ATT = {"[100]": [0.7071, 0.7071], "[110]": [0.5, 0.5, 0.7071], "[111]": [0.5774, 0.5774, 0.5774]}
for nom, n in DIRS.items():
    v = sorted(vitesses(SR, n))
    check("7b vitesses %s" % nom,
          len(v) == len(ATT[nom]) and max(abs(x - y) for x, y in zip(v, ATT[nom])) < 1e-4,
          "trouve %s, attendu %s" % ([round(x, 4) for x in v], ATT[nom]))
qg = [0.31, -0.74, 1.13]
ea = max(abs(x - y) for x, y in zip(pulsations(S_rotation(0.3), qg), pulsations(S_rotation(1.9), qg)))
check("7c spectre independant de l'angle (q generique)", ea < 1e-9, "ecart %.1e" % ea)

print("duree : %.1f s" % (time.time() - T0))
print("RESULT: %d/%d PASS; %d FAIL" % (NPASS, NPASS + NFAIL, NFAIL))
sys.exit(1 if NFAIL else 0)
