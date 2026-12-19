#!/usr/bin/env python3
"""R149 -- Des masses enormes entre deux observations, un temps ralenti et un espace replie ?

Hypothese examinee (19 decembre 2026), apres R148 qui excluait une intrication a 2 c : entre deux observations, une
masse enorme, le signal de masse, apparait autour des deux particules intriquees ; le temps y ralentit, l'espace se
replie, les deux particules se trouvent voisines, et un signal qui respecte c suffit a les relier.

  A. Ce qu'une masse fait a la lumiere : elle la retarde. Le retard pres du Soleil, mesure depuis 1964.
  B. La masse qu'il faudrait pour replier la distance d'une experience d'intrication.
  C. Entre deux echantillons : la gravite d'une masse qui apparait ne s'etend qu'a c, et l'energie a emprunter.
  D. Une grosse masse fait un piege, pas un passage : ce qu'il faut pour tenir un passage ouvert.
  E. Ou l'hypothese est vraie : l'intrication reliee a la forme de l'espace.
  Complement, le meme jour : le signal de masse ne serait visible que lorsqu'il est faible, et les observations
  seraient des minimums locaux de masse. Question jointe : une grosse masse rapproche-t-elle les elements de
  l'espace ?
  F. N'observer que les creux : la logique est juste. Mais le signal ralentit avec les horloges.
  G. Une grosse masse rapproche les objets, pas les points de l'espace : elle en ajoute.
  H. Replier puis deplier : ce que la matiere ordinaire ne sait pas faire.
  Lu a la source pour F : arXiv:2109.12238 (Bothwell et al., 2021).
  Verdict : EXCLU pour le mecanisme. Une masse retarde la lumiere au lieu de raccourcir le trajet ; sa gravite ne se
  propage qu'a c ; elle fait un trou noir, pas un raccourci. OUVERT pour l'idee de fond : relier l'intrication a un
  pont d'espace est une conjecture publiee, ou le pont ne laisse rien passer et respecte donc c. Aucune mesure.

Lus a la source le 19 decembre 2026, resumes d'arXiv : arXiv:1306.0533 (Maldacena et Susskind, 2013), arXiv:1710.05834
(LIGO, Virgo, Fermi et INTEGRAL, 2017), arXiv:1608.05687 (Gao, Jafferis et Wall, 2016).
De memoire, a verifier : la distribution d'intrication sur 1 200 km par satellite (2017) ; Morris et Thorne (1988).
"""
from math import log, sqrt

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

G = 6.67430e-11
C = 2.99792458e8
HBAR = 1.054571817e-34
MSUN = 1.98892e30
AU = 1.495978707e11
RSUN = 6.957e8
T_PLANCK = 5.391247e-44

def shapiro(m, r1, r2, b):
    """Retard, dans un sens, d'un signal qui passe a la distance b d'une masse m, entre deux points a r1 et r2."""
    return 2 * G * m / C ** 3 * log(4 * r1 * r2 / b ** 2)

def main():
    print("R149 -- des masses enormes entre deux observations, un temps ralenti et un espace replie ?\n")

    # A
    print("A. Ce qu'une masse fait a la lumiere")
    d_sun = shapiro(MSUN, AU, 1.523679 * AU, RSUN)
    print(f"    Un signal qui va de la Terre a Mars en frolant le Soleil arrive en retard de {1e6*d_sun:.0f} microsecondes (effet Shapiro, mesure")
    print("    depuis 1964, verifie a un cent-millieme pres). Pres d'une masse le temps ralentit, et vu de loin la lumiere y avance moins vite.")
    delays = [shapiro(k * MSUN, AU, AU, 10 * RSUN) for k in (0.1, 1, 10, 100)]
    slow = sqrt(1 - 2 * G * MSUN / (C * C * RSUN))
    print(f"    Le retard grandit avec la masse : " + " ; ".join(f"{1e6*d:.0f}" for d in delays) + " microsecondes pour 0,1, 1, 10 et 100 masses solaires.")
    print(f"    A la surface du Soleil une horloge bat {1e6*(1-slow):.1f} millioniemes plus lentement.")
    print("    -> une masse allonge le trajet de la lumiere. Elle ne le raccourcit jamais.\n")
    check("A. retard : 120 a 127 microsecondes en frolant le Soleil ; toujours positif et croissant avec la masse ; horloge ralentie de 2,1 millioniemes",
          120e-6 < d_sun < 127e-6 and all(d > 0 for d in delays) and delays == sorted(delays) and abs(1e6 * (1 - slow) - 2.12) < 0.02,
          f"{1e6*d_sun:.1f} microsecondes ; {1e6*(1-slow):.2f} millioniemes")

    # B
    print("B. La masse qu'il faudrait")
    need = {L: C * C * L / (2 * G) / MSUN for L in (1.3e3, 18e3, 1.2e6)}
    print("    Pour qu'une masse replie l'espace sur une distance L, il faut que L soit de l'ordre de son rayon de trou noir, 2GM/c2 :")
    for L, m in need.items():
        print(f"      {L/1e3:7.1f} km : {m:6.1f} masses solaires")
    e18 = need[18e3] * MSUN * C * C
    print(f"    Pour les 18 km de l'experience de R148 : {need[18e3]:.1f} masses solaires, soit {e18:.1e} joules, a faire apparaitre et disparaitre.\n")
    check("B. masse : 6,1 masses solaires pour 18 km, 0,44 pour 1,3 km, environ 400 pour 1 200 km ; 1,1e48 joules",
          abs(need[18e3] - 6.1) < 0.05 and abs(need[1.3e3] - 0.44) < 0.01 and 395 < need[1.2e6] < 415 and abs(e18 / 1.09e48 - 1) < 0.02,
          f"{need[18e3]:.2f} ; {need[1.3e3]:.2f} ; {need[1.2e6]:.0f} ; {e18:.2e} J")

    # C
    print("C. Entre deux echantillons")
    t_cross = 18e3 / C
    dv_lo, dv_hi = -3e-15, 7e-16
    print(f"    La gravite d'une masse qui apparait ne s'etend pas d'un coup : elle avance a c. Mesure en 2017 sur une fusion d'etoiles a")
    print(f"    neutrons : la gravite et la lumiere vont a la meme vitesse, a {dv_lo:.0e} et {dv_hi:+.0e} pres.")
    print(f"    Pour replier 18 km, l'influence de la masse met donc {1e6*t_cross:.0f} microsecondes : le temps que met la lumiere. Le repli ne peut")
    print("    pas se faire plus vite que le signal qu'il devait aider.")
    dt = HBAR / e18
    reach = C * dt
    print(f"    Et la mecanique quantique ne prete une energie E que pendant un temps de l'ordre de hbar / E : ici {dt:.1e} s,")
    print(f"    soit {T_PLANCK/dt:.0e} fois moins que le plus petit temps qui ait un sens ({T_PLANCK:.1e} s). En ce temps la gravite avance de {reach:.0e} m.\n")
    check("C. vitesse de la gravite egale a c a mieux que 1e-14 ; 60 microsecondes pour 18 km ; pret d'energie de 1e-82 s, plus de 1e38 fois sous le temps de Planck",
          max(abs(dv_lo), abs(dv_hi)) < 1e-14 and abs(1e6 * t_cross - 60.0) < 0.1 and 5e-83 < dt < 2e-82 and T_PLANCK / dt > 1e38,
          f"{1e6*t_cross:.1f} microsecondes ; {dt:.1e} s ; rapport {T_PLANCK/dt:.1e}")

    # D
    print("D. Un piege, pas un passage")
    print("    Une masse assez grosse pour replier l'espace sur elle-meme fait un trou noir : ce qui y entre n'en sort pas. Deux trous noirs")
    print("    peuvent etre relies par un pont d'espace, mais ce pont se referme avant qu'un signal l'ait traverse.")
    print("    Pour tenir un passage ouvert il faut de l'energie negative, pas une grosse masse (Gao, Jafferis et Wall, 2016). Et meme alors,")
    print("    ecrivent-ils, le passage ne peut pas servir a violer la causalite : il equivaut a envoyer l'etat d'une particule avec l'aide")
    print("    d'un message ordinaire, qui va a c au plus.\n")

    # E
    print("E. Ou l'hypothese est vraie")
    print("    1. Relier l'intrication a la forme de l'espace est une conjecture publiee (Maldacena et Susskind, 2013) : deux trous noirs")
    print("       intriques sont relies par un pont d'espace, et il pourrait en etre de meme pour toute paire intriquee.")
    print("    2. Dans cette conjecture le pont ne laisse rien passer : c'est ainsi que c est respecte. Ce n'est pas un raccourci pour un signal.")
    print("    3. Elle vient du cote de la theorie des cordes, et n'a aucune mesure a ce jour.\n")

    # F
    print("F. N'observer que les creux")
    eps, f = 1e-6, 0.999
    lived = eps * f / (eps * f + (1 - f))
    print(f"    Si le temps coule un million de fois moins vite quand la masse est forte, et que ces phases occupent {100*f:.1f} % de la duree vue")
    print(f"    de loin, elles ne comptent que pour {100*lived:.2f} % du temps vecu sur place. L'enonce est juste sur ce point : on ne vivrait, et on n'observerait,")
    print("    que les creux.")
    slow = [1 / e ** 2 for e in (1e-1, 1e-3, 1e-6)]
    print("    Mais quand le temps ralentit quelque part, tout y ralentit, le signal aussi. Mesure sur place, il va toujours a c et ne gagne rien.")
    print("    Vu de loin il met plus de temps a traverser : " + " ; ".join(f"{v:.0e} fois plus" for v in slow) + " pour un temps ralenti de 10, 1 000 et un million.")
    print("    Le ralentissement du temps par la gravite est lui-meme mesure jusqu'a un millimetre de hauteur, a 7,6e-21 pres (Bothwell et al., 2021).")
    print("    -> la phase forte ne donne pas plus de temps au signal pour passer : elle lui en donne moins. Elle est sautee par tout le monde.\n")
    check("F. creux : les phases fortes comptent pour moins de 0,2 % du temps vecu ; le retard vu de loin grandit quand le temps ralentit",
          lived < 0.002 and slow == sorted(slow) and slow[0] > 1, f"{100*lived:.3f} % ; " + " ; ".join(f"{v:.0e}" for v in slow))

    # G
    print("G. Une grosse masse rapproche-t-elle les elements de l'espace ?")
    GM_SUN, GM_EARTH = G * MSUN, 3.986004418e14
    ex_sun, ex_earth = GM_SUN / (3 * C * C), GM_EARTH / (3 * C * C)
    stretch = 1 / sqrt(1 - 2 * GM_SUN / (C * C * RSUN))
    print("    Elle rapproche les objets, qui tombent vers elle. Mais elle ne rapproche pas les points de l'espace : elle en ajoute.")
    print(f"    Le rayon d'une boule massive est plus long que ce que sa surface laisse attendre, de GM / 3c2 : {ex_sun:.0f} metres pour le Soleil,")
    print(f"    {1e3*ex_earth:.1f} millimetre pour la Terre. A la surface du Soleil un metre radial vaut {1e6*(stretch-1):.1f} millioniemes de plus.")
    print("    C'est l'image de la toile creusee : le creux ajoute du chemin. Le retard de la lumiere (A) en est la moitie ; l'autre moitie est le temps ralenti.\n")
    check("G. espace ajoute : 492 metres pour le Soleil, 1,5 mm pour la Terre ; distances radiales allongees, jamais raccourcies",
          abs(ex_sun - 492) < 1 and abs(1e3 * ex_earth - 1.48) < 0.01 and stretch > 1, f"{ex_sun:.0f} m ; {1e3*ex_earth:.2f} mm ; {1e6*(stretch-1):.2f} millioniemes")

    # H
    print("H. Replier puis deplier")
    def accel(rho, w): return -(4 * 3.141592653589793 * G / 3) * rho * (1 + 3 * w)     # acceleration relative d'un espace rempli de densite rho, pression w rho c2
    rho = need[18e3] * MSUN / (4 / 3 * 3.141592653589793 * 18e3 ** 3)
    rate = sqrt(8 * 3.141592653589793 * G * rho / 3)
    signs = {w: accel(rho, w) for w in (0.0, 1 / 3, -1 / 3, -1.0)}
    print(f"    Six masses solaires etalees sur 18 km : l'espace s'y referme en {1e6/rate:.0f} microsecondes, le temps que met la lumiere.")
    print("    L'acceleration est toujours du cote de la fermeture pour une matiere ordinaire, quelle que soit sa pression positive ; elle ne change")
    print("    de signe que pour une pression negative plus forte qu'un tiers de la densite d'energie : " + " ; ".join(f"{w:+.2f} : {'ferme' if a < 0 else ('neutre' if a == 0 else 'rouvre')}" for w, a in signs.items()) + ".")
    need_p = rho * C * C / 3; dark = 5.3e-10
    print(f"    -> une masse ordinaire sait refermer l'espace, pas le rouvrir. Pour le deplier a chaque battement il faudrait une pression negative")
    print(f"       de plus de {need_p:.0e} J/m3. L'energie sombre en a une, {need_p/dark:.0e} fois trop faible.\n")
    check("H. replier et deplier : fermeture en 60 microsecondes a 5 % pres ; acceleration negative pour une pression nulle ou positive, positive seulement sous -1/3",
          abs(1e6 / rate / 60.0 - 1) < 0.05 and signs[0.0] < 0 and signs[1 / 3] < 0 and abs(signs[-1 / 3]) < 1e-3 * abs(signs[0.0]) and signs[-1.0] > 0
          and need_p / dark > 1e43, f"{1e6/rate:.1f} microsecondes ; pression requise {need_p:.1e} J/m3, {need_p/dark:.0e} fois l'energie sombre")

    print("Verdict : le mecanisme ne tient pas. Une masse retarde la lumiere, sa gravite ne se propage qu'a c, il en faudrait six fois")
    print("celle du Soleil pour 18 km, et elle ferait un piege. L'idee de fond, un pont d'espace entre deux particules intriquees, est une")
    print("conjecture serieuse et non mesuree, ou le pont ne transmet rien.")
    print("Complement : n'observer que les creux est coherent, mais le temps ralenti freine aussi le signal ; une masse ajoute de l'espace")
    print("au lieu d'en retirer ; et replier puis deplier demande une pression negative que rien de connu ne fournit a cette echelle.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
