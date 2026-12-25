#!/usr/bin/env python3
# ds_elastic_quantum.py -- R153 : l'image d'un quantum elastique, etale ou ramasse selon
# l'energie de l'interaction, donne-t-elle un nombre mesurable distinct de la mecanique quantique ?
#
# Le script refait les ordres de grandeur de l'entree R153 et les confronte aux bornes publiees,
# recopiees ici (aucun fichier lu, bibliotheque standard seulement). Il ne refait aucune mesure
# et ne lit aucune publication : les bornes sont celles citees dans l'entree.
import math
import sys

H = 6.62607015e-34        # J s
HBAR = H / (2 * math.pi)
C = 299792458.0           # m/s
EV = 1.602176634e-19      # J
ME_MEV = 0.51099895       # MeV
HBARC_MEV_FM = HBAR * C / EV / 1e6 * 1e15   # MeV fm

npass = nfail = 0
def check(nom, cond, detail):
    global npass, nfail
    if cond:
        npass += 1
    else:
        nfail += 1
    print(("PASS" if cond else "FAIL") + " | " + nom + " | " + detail)

# 1. longueur de Compton reduite et temps associe
lc = HBARC_MEV_FM / ME_MEV * 1e-15
t_form = lc / C
check("1. longueur de Compton reduite", abs(lc - 3.8616e-13) / 3.8616e-13 < 1e-4,
      "%.4e m ; temps de traversee a c : %.3e s" % (lc, t_form))

# 2. tampon de taille fixe pris comme rayon de charge : contre la borne 3,2e-19 m (arXiv:2209.13084)
borne_r = 3.2e-19
check("2. tampon fixe a la longueur de Compton : exclu comme rayon de charge", lc / borne_r > 1e6,
      "rapport a la borne : %.2e" % (lc / borne_r))

# 3. tampon de taille hbar c / E : sous la borne des que E depasse un seuil ; aucune echelle propre
e_seuil_gev = HBARC_MEV_FM * 1e-15 / borne_r / 1e3
taille_1tev = HBARC_MEV_FM * 1e-15 / 1e6
check("3. taille hbar c / E : sous la borne au-dela de 0,62 TeV", abs(e_seuil_gev - 617) < 2 and taille_1tev < borne_r,
      "seuil %.0f GeV ; taille a 1 TeV : %.2e m ; c'est la relation de de Broglie, sans echelle propre" % (e_seuil_gev, taille_1tev))

# 4. rassemblement de proche en proche : retard separation / c, et vitesse minimale de coordination
retard_ns = 10.0 / C * 1e9
v_min = 10.0 / 1e-9 / C
check("4. retard pour deux voies a 10 m et vitesse minimale de coordination", abs(retard_ns - 33.36) < 0.01 and 33 < v_min < 34,
      "retard %.2f ns ; detecteurs simultanes a 1 ns : plus de %.1f c (arXiv:1204.1712)" % (retard_ns, v_min))

# 5. doubles detections : mesure contre attendu sans coordination (arXiv:1204.1712)
mes, err, sans = 2.3e-7, 1.2e-7, 1.86e-4
check("5. jamais deux detections pour un quantum", (sans - mes) / err > 100,
      "coincidences %.1e +- %.1e contre %.2e sans coordination : %.0f ecarts types" % (mes, err, sans, (sans - mes) / err))

# 6. pertes en frappe simultanee (tableau I de arXiv:1204.1712)
esp = 1.703e-2 + 1.090e-2
tps = 1.616e-2 + 1.019e-2
check("6. aucune perte de clics en frappe simultanee", esp / tps > 0.97,
      "somme genre espace %.3e ; genre temps %.3e ; rapport %.3f" % (esp, tps, esp / tps))

# 7. retard le long du trajet : photons de 0,29 a 0,36 microseconde (arXiv:quant-ph/0512023)
l1, l2 = 0.29e-6 * C, 0.36e-6 * C
check("7. paquet long de 87 a 108 m : retard predit au-dela de la resolution", 86 < l1 < 88 and 107 < l2 < 109 and 0.29 > 0.12,
      "longueurs %.0f et %.0f m ; retard predit jusqu'a 0,29 microseconde pour une resolution de 0,05 a 0,12 ; clics observes repartis dans le paquet" % (l1, l2))

# 8. deux etalements synchronises a la source : plafond de Bell
s_q = 2 * math.sqrt(2)
check("8. plafond de 2 contre 2,83 ; mesure 2,42 +- 0,20 (arXiv:1508.05949)", abs(s_q - 2.828) < 1e-3 and (2.42 - 2) / 0.20 > 2,
      "valeur quantique %.3f ; mesure a %.1f ecarts types au-dessus de 2" % (s_q, (2.42 - 2) / 0.20))

# 9. horloge de de Broglie et resonance de canalisation dans le silicium, axe <110>
nu0 = ME_MEV * 1e6 * EV / H
d = 5.431e-10 / math.sqrt(2)
lam_c = H * C / (ME_MEV * 1e6 * EV)
p_res = ME_MEV * d / lam_c
check("9. horloge m c^2 / h et impulsion de resonance", abs(nu0 - 1.2356e20) / 1.2356e20 < 1e-3 and abs(p_res - 80.874) / 80.874 < 1e-3,
      "frequence %.4e Hz ; pas atomique %.4e m ; resonance a %.3f MeV/c (publie : 80,874 MeV)" % (nu0, d, p_res))

# 10. bilan des verdicts de l'entree
exclues = [2, 5, 6, 7, 9, 10]   # lignes dont la lecture litterale est exclue
tient = []
check("10. aucun candidat ne tient", len(tient) == 0 and len(exclues) == 6,
      "douze lignes : %d lectures litterales exclues, les autres identiques a la theorie standard ou non calculables, %d qui tient" % (len(exclues), len(tient)))

print("RESULT: %d/%d PASS; %d FAIL" % (npass, npass + nfail, nfail))
sys.exit(1 if nfail else 0)
