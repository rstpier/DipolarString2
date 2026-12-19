#!/usr/bin/env python3
"""R145 -- L'orientation a la place de l'acceleration : temps, position, vitesse, orientation.

Decision (13 decembre 2026), apres R144 : l'orientation remplace l'acceleration. Les dix dimensions deviennent : un
temps, trois de position, trois de vitesse, trois d'orientation. Ce sont les dix parametres du groupe de Poincare, le
groupe des symetries de l'espace et du temps : decaler l'instant, decaler la position, changer de vitesse, tourner. Ce
script calcule ce que ce choix contient, ce qu'il impose et ce qu'il casse.

  A. L'objet. L'algebre du groupe, ses dix generateurs, ses deux invariants : la masse et le spin.
  B. Les trois trios ne sont pas trois blocs separes : deux changements de vitesse font une rotation.
  C. L'orientation est-elle une direction libre ? Ce que la chaleur des gaz en dit, et le tour complet d'un spin.
  D. Est-ce le dix de la corde ? Trois calculs : la metrique invariante, le signe des directions, le flux.
  E. Ou ce choix est vrai.
  Verdict : IDENTITE. Avec l'orientation, le compte est le groupe de Poincare, l'objet qui definit une particule par
  sa masse et son spin. EXCLU comme les dix dimensions de la corde : ce groupe n'a pas de metrique invariante, sa
  partie vitesse et orientation a trois directions de genre temps ou demande un flux imaginaire.
  Rien de neuf a mesurer : ce que le choix contient de vrai est deja la physique a quatre dimensions.

Valeurs citees de memoire, a verifier a la source : chaleurs molaires de l'argon, de l'azote et de la vapeur d'eau ;
ecart de structure fine de l'hydrogene, 10 969 MHz ; l'experience des neutrons de 1975.
"""
import random
from fractions import Fraction
from math import cos, sin, sqrt, pi, asin, atan2

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

R_GAS = 8.314462618

# ---------- algebre de Poincare en dimension d (signature - + + ...) ----------
def poincare(d):
    """Generateurs en matrices (d+1)x(d+1) : rotations et changements de vitesse J_ab (a < b), puis translations P_a.
    Renvoie les noms et les constantes de structure f[i][j] = {k: coefficient}."""
    eta = [-1] + [1] * (d - 1)
    n = d + 1
    names, mats, pairs = [], [], []
    for a in range(d):
        for b in range(a + 1, d):
            m = [[0] * n for _ in range(n)]
            m[a][b] = eta[b]; m[b][a] = -eta[a]
            names.append(f"J{a}{b}"); mats.append(m); pairs.append((a, b))
    for a in range(d):
        m = [[0] * n for _ in range(n)]
        m[a][d] = 1
        names.append(f"P{a}"); mats.append(m)
    nj = len(pairs)
    def mul(x, y): return [[sum(x[i][k] * y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    def expand(m):                                                   # coordonnees d'une matrice de l'algebre dans la base
        c = {}
        for idx, (a, b) in enumerate(pairs):
            v = m[a][b] * eta[b]
            if v: c[idx] = v
        for a in range(d):
            if m[a][d]: c[nj + a] = m[a][d]
        return c
    N = len(mats); f = [[None] * N for _ in range(N)]; closed = True
    for i in range(N):
        for j in range(N):
            xy, yx = mul(mats[i], mats[j]), mul(mats[j], mats[i])
            com = [[xy[r][s] - yx[r][s] for s in range(n)] for r in range(n)]
            c = expand(com); f[i][j] = c
            rec = [[sum(v * mats[k][r][s] for k, v in c.items()) for s in range(n)] for r in range(n)]
            closed = closed and rec == com
    return names, f, closed, nj

def rank(rows, tol=None):
    """Rang par elimination exacte (fractions)."""
    m = [[Fraction(v) for v in r] for r in rows]
    rk = 0; ncol = len(m[0]) if m else 0
    for c in range(ncol):
        piv = next((r for r in range(rk, len(m)) if m[r][c] != 0), None)
        if piv is None: continue
        m[rk], m[piv] = m[piv], m[rk]
        pv = m[rk][c]
        for r in range(rk + 1, len(m)):
            if m[r][c] != 0:
                fac = m[r][c] / pv
                m[r] = [a - fac * b for a, b in zip(m[r], m[rk])]
        rk += 1
        if rk == len(m): break
    return rk

def invariant_forms(f):
    """Formes bilineaires symetriques invariantes B([X,Y],Z) + B(Y,[X,Z]) = 0. Renvoie leur nombre et le rang maximal."""
    N = len(f); idx = {};
    for p in range(N):
        for q in range(p, N): idx[(p, q)] = len(idx)
    key = lambda p, q: idx[(p, q) if p <= q else (q, p)]
    rows = []
    for i in range(N):
        for j in range(N):
            for k in range(j, N):
                row = [0] * len(idx)
                for l, v in f[i][j].items(): row[key(l, k)] += v
                for l, v in f[i][k].items(): row[key(j, l)] += v
                if any(row): rows.append(row)
    # forme echelonnee reduite pour lire le noyau
    m = [[Fraction(v) for v in r] for r in rows]; ncol = len(idx); pivots = []; rk = 0
    for c in range(ncol):
        piv = next((r for r in range(rk, len(m)) if m[r][c] != 0), None)
        if piv is None: continue
        m[rk], m[piv] = m[piv], m[rk]
        pv = m[rk][c]; m[rk] = [a / pv for a in m[rk]]
        for r in range(len(m)):
            if r != rk and m[r][c] != 0:
                fac = m[r][c]; m[r] = [a - fac * b for a, b in zip(m[r], m[rk])]
        pivots.append(c); rk += 1
        if rk == len(m): break
    free = [c for c in range(ncol) if c not in pivots]
    basis = []
    for fc in free:
        v = [Fraction(0)] * ncol; v[fc] = Fraction(1)
        for r, pc in enumerate(pivots): v[pc] = -m[r][fc]
        basis.append(v)
    rnd = random.Random(7)
    comb = [sum(Fraction(rnd.randint(1, 9)) * b[c] for b in basis) for c in range(ncol)] if basis else [Fraction(0)] * ncol
    B = [[comb[key(p, q)] for q in range(N)] for p in range(N)]
    return len(basis), rank(B)

def killing_diag(f):
    N = len(f)
    return [sum(f[i][l].get(m, 0) * f[i][m].get(l, 0) for l in range(N) for m in range(N)) for i in range(N)]

def orbit_dimension(f, seed=3):
    N = len(f); rnd = random.Random(seed); xi = [rnd.randint(1, 9) for _ in range(N)]
    return rank([[sum(v * xi[k] for k, v in f[i][j].items()) for j in range(N)] for i in range(N)])

# ---------- changements de vitesse ----------
def boost(bx, by):
    b2 = bx * bx + by * by
    if b2 == 0: return [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    g = 1 / sqrt(1 - b2); n = [bx, by, 0.0]
    L = [[0.0] * 4 for _ in range(4)]
    L[0][0] = g
    for i in range(3):
        L[0][i + 1] = L[i + 1][0] = g * n[i]
        for j in range(3):
            L[i + 1][j + 1] = (1.0 if i == j else 0.0) + (g - 1) * n[i] * n[j] / b2
    return L

def matmul(a, b): return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

def wigner_angle(b1, b2):
    """Deux changements de vitesse perpendiculaires, l'un apres l'autre : le resultat est un changement de vitesse et une rotation."""
    lam = matmul(boost(b1, 0.0), boost(0.0, b2))
    g = lam[0][0]; vx, vy = lam[0][1] / g, lam[0][2] / g              # vitesse du changement equivalent
    rot = matmul(lam, boost(-vx, -vy))
    resid = max(abs(rot[0][i] - (1.0 if i == 0 else 0.0)) for i in range(4))
    return atan2(rot[2][1], rot[1][1]), g, resid

def eps_contraction(sig):
    """H = h eps en dimension 3, metrique diag(sig, 1, 1) : renvoie c tel que H_mrs H_n^rs = c h^2 g_mn."""
    g = [sig, 1, 1]
    def eps(i, j, k):
        return ((i - j) * (j - k) * (k - i)) // 2 if len({i, j, k}) == 3 else 0
    tot = sum(eps(0, r, s) * eps(0, r, s) / (g[r] * g[s]) for r in range(3) for s in range(3))   # composante (0,0), sqrt|g| = 1
    return tot / g[0]

def main():
    print("R145 -- temps, position, vitesse, orientation : le groupe de Poincare comme dix dimensions\n")

    # A
    print("A. L'objet")
    names, f, closed, nj = poincare(4)
    dim = len(names); orb = orbit_dimension(f)
    print(f"    Dix generateurs : {' '.join(names)}. Trois changent la vitesse (J01 J02 J03), trois tournent (J12 J13 J23),")
    print("    quatre decalent l'instant et la position. Leurs produits croises se referment sur eux-memes : c'est un groupe.")
    print(f"    Deux nombres restent inchanges par toutes ces operations : {dim} - {orb} = {dim - orb}. Ce sont la masse et le spin. En physique une")
    print(f"    particule elementaire est exactement cela : une masse et un spin (Wigner, 1939). Les {orb} dimensions restantes sont l'espace des")
    print("    etats d'une particule qui tourne : position et impulsion, six, plus la direction du spin, deux.")
    print("    Dix grandeurs conservees leur repondent : l'energie, l'impulsion, le moment cinetique, le mouvement du centre de masse.\n")
    check("A. objet : algebre fermee a 10 generateurs, 6 + 4 ; orbite generique de dimension 8, donc deux invariants",
          closed and dim == 10 and nj == 6 and orb == 8, f"{dim} generateurs ; orbite {orb} ; {dim - orb} invariants")

    # B
    print("B. Les trois trios ne sont pas trois blocs separes")
    th, g, resid = wigner_angle(0.6, 0.6)
    g1 = 1 / sqrt(1 - 0.36)
    s_pred = g1 * g1 * 0.36 / (1 + g1 * g1)
    small, _, _ = wigner_angle(0.01, 0.01)
    print(f"    Deux changements de vitesse a angle droit, de 0,6 c chacun : le resultat est un changement de vitesse de facteur {g:.4f}")
    print(f"    (produit des deux facteurs, {g1*g1:.4f} : c'est le theoreme de Pythagore de l'espace des vitesses, qui est courbe) et une rotation")
    print(f"    de {abs(th)*180/pi:.2f} degres (sinus {abs(sin(th)):.6f}, formule {s_pred:.6f}).")
    print(f"    A petite vitesse l'angle vaut {abs(small)/1e-4:.4f} fois v1 v2 / c2 : le facteur un demi de Thomas (1926).")
    a4 = (1 / 137.035999084) ** 4 * 0.51099895e6 / 32 / 4.135667696e-15 / 1e6
    print(f"    Il se mesure : dans l'hydrogene il divise par deux l'ecart de structure fine, {a4:.0f} MHz calcule pour 10 969 MHz mesure ; sans lui, {2*a4:.0f}.")
    print("    -> la vitesse et l'orientation ne sont pas deux espaces poses cote a cote : se deplacer dans l'un fait tourner dans l'autre.\n")
    check("B. deux changements de vitesse perpendiculaires donnent une rotation : sinus conforme a la formule a 1e-12, reste nul ; un demi a petite vitesse ; structure fine a 0,3 % de la mesure avec le facteur, a un facteur 2 sans lui",
          abs(abs(sin(th)) - s_pred) < 1e-12 and resid < 1e-12 and abs(g - g1 * g1) < 1e-12 and abs(abs(small) / 1e-4 - 0.5) < 1e-4
          and abs(a4 / 10969 - 1) < 0.003, f"{abs(th)*180/pi:.3f} degres ; {abs(small)/1e-4:.5f} ; {a4:.0f} MHz")

    # C
    print("C. L'orientation est-elle une direction libre ?")
    cv = {"argon, un atome seul": (20.79 - R_GAS, 1.5), "azote, deux atomes en ligne": (29.12 - R_GAS, 2.5), "vapeur d'eau, trois atomes en triangle": (33.58 - R_GAS, 3.0)}
    devs = []
    for name, (val, nR) in cv.items():
        devs.append(abs(val / (nR * R_GAS) - 1))
        print(f"    {name:40s} : {val:5.2f} J/(mol K) mesure, {nR} R = {nR*R_GAS:5.2f}")
    print("    Un atome seul n'a que ses trois vitesses. Deux atomes en ligne ajoutent deux angles, trois atomes en triangle en ajoutent trois.")
    print("    -> oui, pour un corps qui a une etendue : chaque angle d'orientation recoit sa part d'energie. Non pour un point.")
    half = (cos(pi), -sin(pi))                                       # exp(-i theta sigma_z / 2) pour theta = 2 pi : element diagonal
    print(f"    Pour une particule sans etendue l'orientation devient le spin. Un tour complet multiplie un spin un demi par {half[0]:+.0f} :")
    print("    il faut deux tours pour revenir au depart. Mesure sur des neutrons en 1975.\n")
    check("C. orientation : argon a 3R/2, azote a 5R/2, vapeur d'eau a 3R, a moins de 2 % ; un tour complet donne -1 pour un spin un demi",
          max(devs) < 0.02 and abs(half[0] + 1) < 1e-12 and abs(half[1]) < 1e-12, " ; ".join(f"{100*d:.1f} %" for d in devs) + f" ; {half[0]:+.0f}")

    # D
    print("D. Est-ce le dix de la corde ?")
    n4, r4 = invariant_forms(f)
    names3, f3, closed3, _ = poincare(3)
    n3, r3 = invariant_forms(f3)
    print(f"    1. Une corde se propage exactement sur un groupe quand ce groupe a une mesure des distances que toutes ses operations")
    print(f"       respectent. Pour le groupe de Poincare a quatre dimensions : {n4} formes possibles, de rang {r4} au plus sur 10 : elles ne mesurent")
    print(f"       rien le long des quatre translations. A trois dimensions d'espace-temps il y en a {n3}, dont une de rang {r3} sur {len(names3)} : la, cela marche.")
    kd = killing_diag(f)
    sig = (sum(1 for v in kd if v > 0), sum(1 for v in kd if v < 0), sum(1 for v in kd if v == 0))
    print(f"    2. Sur la partie vitesse et orientation, la mesure naturelle compte les trois vitesses avec un signe et les trois angles avec")
    print(f"       l'autre : {sig[0]} directions d'un signe, {sig[1]} de l'autre, {sig[2]} nulles. Si les vitesses sont de l'espace, les angles sont du temps :")
    print("       trois temps de plus, refermes sur eux-memes. Exclu.")
    c_riem, c_lor = eps_contraction(1), eps_contraction(-1)
    print(f"    3. Si l'on force six directions d'espace : l'espace des vitesses est courbe en creux, celui des orientations en bosse. La corde")
    print(f"       tient une courbure par un flux, selon courbure = flux au carre / 4 fois {c_riem:+.0f} pour un bloc d'espace, {c_lor:+.0f} pour un bloc qui contient")
    print("       le temps. Une bosse d'espace : flux reel. Un creux d'espace : flux au carre negatif, donc imaginaire. Exclu.")
    k = 5.0
    ctot = 4 * 1.5 + (3 + 6 / k + 1.5) + (3 - 6 / k + 1.5)
    print(f"    4. Le compte voisin qui marche en cordes est 3 + 3 + 4 = 10, avec le meme bilan ({ctot:.1f} sur 15) : mais le bloc creux y contient le")
    print("       temps et quatre directions plates sont repliees. Il ne reste que deux dimensions d'espace visibles, courbes (R129).")
    print("    5. La corde demande 45 operations qui melangent ses dix directions ; ici dix operations, et dix directions de trois natures.\n")
    check("D. corde : 2 formes invariantes de rang 6 au plus sur 10 a quatre dimensions, une forme de rang 6 sur 6 a trois ; signature 3, 3, 4 ; flux reel pour une sphere, imaginaire pour un espace creux, reel pour un bloc creux avec le temps ; bilan 15",
          n4 == 2 and r4 == 6 and closed3 and r3 == 6 and len(names3) == 6 and sig == (3, 3, 4) and c_riem == 2 and c_lor == -2 and abs(ctot - 15) < 1e-12,
          f"{n4} formes, rang {r4} ; a trois dimensions rang {r3} sur {len(names3)} ; signature {sig} ; {c_riem:+.0f} et {c_lor:+.0f} ; bilan {ctot:.0f}")

    # E
    print("E. Ou ce choix est vrai")
    print("    1. C'est le groupe des symetries de l'espace et du temps : dix operations, dix grandeurs conservees.")
    print("    2. C'est ce qui definit une particule : une masse et un spin, les deux invariants du groupe.")
    print("    3. Deux faits mesures en sortent : la rotation de Thomas dans les atomes, et les deux tours du spin un demi.")
    print("    4. Comme espace a dix dimensions, c'est l'espace-temps ordinaire muni en chaque point de tous ses reperes possibles. La gravitation")
    print("       s'ecrit dessus (Cartan, 1922 ; Kibble et Sciama, 1961) : on retrouve la relativite generale, plus un effet du spin trop faible")
    print("       pour etre mesure. Aucune dimension nouvelle : six des dix sont des facons de regarder, pas des endroits ou aller.\n")

    print("Verdict : avec l'orientation, le compte est le groupe de Poincare, le socle de toute la physique des particules a")
    print("quatre dimensions. Ce n'est pas le dix de la corde, et il ne contient rien de neuf a mesurer : la masse, le spin, la rotation de")
    print("Thomas et les deux tours du spin sont deja acquis.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
