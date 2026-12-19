#!/usr/bin/env python3
"""R148 -- Une intrication a 2 c dans un espace echantillonne ?

Hypothese examinee (19 decembre 2026) : l'espace serait echantillonne a une cadence fs, la lumiere avancant d'un pas
par battement ; l'intrication agirait au double de cette cadence, donc a deux fois la vitesse de la lumiere ; et un
observateur limite a c ne verrait qu'un etat sur deux.

  A. L'image du signal. Un phenomene qui bat a un multiple de la cadence d'echantillonnage parait fige : exact.
  B. La cadence de l'espace. C'est la maille, deja exclue ; ce que la borne du dossier en dit.
  C. Une influence a 2 c. Ce que deux experiences ont mesure, et ce qu'un theoreme dit de toute vitesse finie.
  D. Ne voir qu'un etat sur deux ne suffit pas : les franges.
  E. Entre deux echantillons. Remarque examinee, le meme jour : rien ne dit l'etat d'un signal entre deux
     echantillons ; sa continuite est presumee, pas prouvee. Exact ; et deux moyens de savoir quand meme.
  F. Ou l'enonce est vrai.
  Verdict : EXCLU pour une influence a 2 c, il en faudrait au moins 10 000 c, et toute vitesse finie permettrait
  d'envoyer un message plus vite que la lumiere. EXCLU pour l'espace echantillonne (R123). VRAI pour la fin de
  l'enonce, et pour la remarque sur l'echantillonnage : on n'observe qu'un resultat, et la comparaison des deux
  resultats ne va pas plus vite que la lumiere.

Lus a la source le 19 decembre 2026, resumes d'arXiv : arXiv:0808.3316 (Salart et al., 2008), arXiv:1303.0614 (Yin et
al., 2013), arXiv:1110.3795 (Bancal et al., 2012), arXiv:1508.05949 (Hensen et al., 2015).
De memoire, a verifier : les franges mesurees sur des molecules de plus de 25 000 unites de masse atomique (2019).
"""
from math import cos, pi, sqrt

RESULTS = []
def check(name, cond, detail):
    RESULTS.append(("PASS" if cond else "FAIL", name, detail))

C = 2.99792458e8

def main():
    print("R148 -- une intrication a 2 c dans un espace echantillonne ?\n")

    # A
    print("A. L'image du signal")
    fs = 1.0
    def sampled(f, n=12): return [1 if cos(2 * pi * f * k / fs) > 0 else -1 for k in range(n)]
    s2 = sampled(2.0); s205 = sampled(2.05); s05 = sampled(0.5 + 1e-9)
    print(f"    Un etat qui bascule a 2 fs, regarde a la cadence fs : {s2[:8]} -> toujours le meme etat.")
    print(f"    A 2,05 fs : {s205[:12]} -> un battement lent, vingt fois plus lent que la cadence.")
    print("    -> l'image est juste : ce qui bat a un multiple exact de la cadence d'echantillonnage parait fige, on n'en voit qu'un etat.")
    print("       Un milieu echantillonne ne transporte fidelement que ce qui bat a moins de fs / 2.\n")
    check("A. signal : un basculement a 2 fs echantillonne a fs est constant ; a 2,05 fs il change de signe",
          len(set(s2)) == 1 and len(set(s205)) == 2, f"{len(set(s2))} etat vu a 2 fs ; {len(set(s205))} a 2,05 fs")

    # B
    print("B. La cadence de l'espace")
    pas_max = 9.3e-28                       # m, R142 A : pas maximal d'un reseau qui porte le photon
    fs_min = C / pas_max
    print(f"    Un espace echantillonne a un pas, et la lumiere avance d'un pas par battement. Le dossier borne ce pas : moins de {pas_max:.1e} m")
    print(f"    (R123, R142). La cadence serait donc superieure a {fs_min:.1e} battements par seconde.")
    print("    Mais un pas fixe donne aussi un repere au repos, que les mesures excluent (R124, R131). L'espace echantillonne est la maille.\n")
    check("B. cadence : au-dessus de 3e35 battements par seconde pour un pas sous 9,3e-28 m", 3e35 < fs_min < 4e35, f"{fs_min:.1e} Hz")

    # C
    print("C. Une influence a 2 c")
    L = 18e3
    t_c, t_2c, t_1e4 = L / C, L / (2 * C), L / (1e4 * C)
    print(f"    Deux detecteurs a 18 km (Salart et al., 2008). La lumiere met {1e6*t_c:.0f} microsecondes, une influence a 2 c en mettrait {1e6*t_2c:.0f}.")
    print(f"    Les deux mesures ont ete faites au meme instant a mieux que {1e9*t_1e4:.0f} nanosecondes pres, pendant 24 heures, et les correlations")
    print("    de l'intrication sont restees au-dessus du seuil. Borne : au moins 10 000 c, si la Terre va a moins d'un millieme de c dans")
    print("    le repere ou l'influence se propagerait. Seconde experience, sans echappatoire de localite (Yin et al., 2013) : meme borne.")
    ratio = 1e4 / 2
    s_loc, s_q, s_mes, ds_mes = 2.0, 2 * sqrt(2), 2.42, 0.20
    print(f"    Une influence a 2 c est donc exclue d'un facteur {ratio:.0f} sur la vitesse.")
    print(f"    Le seuil lui-meme : sans intrication la correlation combinee ne depasse pas {s_loc:.0f} ; la mecanique quantique permet {s_q:.3f} ;")
    print(f"    mesure {s_mes} +- {ds_mes} entre deux spins separes de 1,3 km (Hensen et al., 2015).")
    print("    Et aucune vitesse finie ne convient (Bancal et al., 2012) : si l'influence avait une vitesse, meme cachee, on pourrait s'en servir")
    print("    pour envoyer un message plus vite que la lumiere, avec des appareils ordinaires. Cela ne s'est jamais vu, et la relativite l'interdit.\n")
    check("C. vitesse : 60 microsecondes pour la lumiere sur 18 km, 30 a 2 c, 6 nanosecondes a 10 000 c ; 2 c exclu d'un facteur 5000 ; seuil 2, maximum quantique 2,828, mesure au-dessus de 2",
          abs(1e6 * t_c - 60.0) < 0.1 and abs(1e6 * t_2c - 30.0) < 0.1 and abs(1e9 * t_1e4 - 6.0) < 0.1 and ratio == 5000 and abs(s_q - 2.828) < 1e-3 and s_mes - 2 * ds_mes > s_loc - 1e-9,
          f"{1e6*t_c:.1f} et {1e6*t_2c:.1f} microsecondes ; {1e9*t_1e4:.1f} ns ; facteur {ratio:.0f} ; {s_mes} +- {ds_mes}")

    # D
    print("D. Ne voir qu'un etat sur deux ne suffit pas")
    xs = [0.05 * k for k in range(0, 126)]
    both = [abs(1 + complex(cos(x), __import__("math").sin(x))) ** 2 for x in xs]      # deux chemins a la fois : les amplitudes s'ajoutent
    one = [1.0 + 1.0 for _ in xs]                                                     # un chemin a la fois, en alternance : les intensites s'ajoutent
    vis = lambda y: (max(y) - min(y)) / (max(y) + min(y))
    print(f"    Un objet qui passe par deux chemins a la fois donne des franges : contraste {vis(both):.2f}. Un objet qui alterne entre les deux,")
    print(f"    un seul a la fois, aussi vite qu'on veut, n'en donne pas : contraste {vis(one):.2f}. Les franges sont mesurees, des electrons jusqu'a des")
    print("    molecules de plusieurs milliers d'atomes. Etre a deux endroits a la fois n'est donc pas etre a un endroit puis a l'autre, trop vite pour etre vu.\n")
    check("D. franges : contraste 1 pour deux chemins a la fois, 0 pour une alternance", abs(vis(both) - 1) < 1e-3 and vis(one) == 0, f"{vis(both):.3f} et {vis(one):.3f}")

    # E
    print("E. Entre deux echantillons")
    fa, fb = 0.1, 1.1
    sa = [cos(2 * pi * fa * k) for k in range(40)]; sb = [cos(2 * pi * fb * k) for k in range(40)]
    same = max(abs(x - y) for x, y in zip(sa, sb))
    print(f"    L'enonce est juste sur ce point : deux signaux differents, l'un a {fa} et l'autre a {fb} fois la cadence, donnent les memes echantillons (ecart {same:.0e}).")
    print("    Sans une hypothese de plus, rien ne dit ce qui se passe entre deux echantillons. Deux moyens de le savoir quand meme :")
    def beat(f, rate, n=400):                                        # un etat qui bascule a f, regarde a la cadence rate : nombre de changements vus
        v = [1 if cos(2 * pi * f * k / rate) > 0 else -1 for k in range(n)]
        return sum(1 for x, y in zip(v, v[1:]) if x != y)
    b_exact, b_off = beat(2.0, 1.0), beat(2.0, 0.97)
    print(f"    1. Changer de cadence. Le basculement a 2 fs, fige quand on regarde a fs ({b_exact} changement), bat des qu'on regarde a 0,97 fs")
    print(f"       ({b_off} changements en 400 regards). Un phenomene cache ne reste fige que pour un multiple exact. Les experiences regardent a des")
    print("       cadences tres differentes, et aucune n'a montre ce battement.")
    print("    2. Le test de Bell. Il ne regarde pas entre les mesures : il compte. Quoi qu'il se passe entre deux mesures, si cela reste local")
    print("       la correlation combinee ne depasse pas 2. Elle le depasse (C). C'est une preuve sur ce qu'on ne voit pas.\n")
    check("E. echantillons : deux signaux distincts aux memes echantillons a 1e-12 pres ; fige a la cadence exacte, plus de dix changements a 0,97 fs",
          same < 1e-12 and b_exact == 0 and b_off > 10, f"ecart {same:.0e} ; {b_exact} et {b_off} changements")

    # F
    print("F. Ou l'enonce est vrai")
    print("    1. L'image du signal est exacte (A), et la continuite entre deux echantillons est bien une hypothese (E).")
    print("    2. Un seul etat observe : une mesure donne toujours un seul resultat.")
    print("    3. Une observation limitee a c : oui. La correlation ne se voit qu'en comparant les deux resultats, et cette comparaison")
    print("       ne va pas plus vite que la lumiere. C'est pourquoi l'intrication ne permet d'envoyer aucun message, et ne contredit pas la relativite.\n")

    print("Verdict : l'intrication n'est pas une influence qui court a 2 c, ni a aucune vitesse finie : les mesures en demandent plus de")
    print("10 000 c, et un theoreme exclut toute vitesse. L'espace echantillonne est la maille deja exclue. Ce qui est juste dans l'enonce est")
    print("sa fin : on n'observe qu'un resultat, et rien d'observable ne depasse c.\n")

    print("Bilan :")
    for status, name, detail in RESULTS:
        print(f"  [{status}] {name}: {detail}")
    failed = [r for r in RESULTS if r[0] == "FAIL"]
    print(f"\nRESULT: {len(RESULTS)-len(failed)}/{len(RESULTS)} PASS; {len(failed)} FAIL")
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
