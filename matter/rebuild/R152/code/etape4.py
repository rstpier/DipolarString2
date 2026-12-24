#!/usr/bin/env python3
"""Equipe S1 -- etape 4 du complement version 2 (section 5, point 4) : tirs avec sonde des deux grilles, lecture
stricte et toleree, conditions a, b, c, d, controles 3 et 4, regle de la section 9, issues A et B, issues
partielles par echelon, reglement de l'attendu, temoin negatif (10.3).

CE PILOTE NE DOIT PAS ETRE LANCE SUR LES GRILLES AVANT LE SCELLEMENT DE L'ETAPE 3. Il refuse de tirer sur la ligne
a echelon tant que l'archive scellee n'est pas donnee (--archive) et que son empreinte SHA-256 n'est pas inscrite
dans horodatage.txt, et tant que les fichiers du code ne sont pas ceux de l'archive.

Usage (apres le scellement) :
  python3 etape4.py --archive CHEMIN [--grille A|B|AB] [--echelon 4sur9|0.64|tous] [--loi 0.5,1] [--niveau racine_Qb200,...]
                    [--etapes cas,rejeu,issues] [--processus 1|2]
     cas     tirs au pas 1/12 (douze par cas ; s = +-1 seulement si la raie basse est absente), npz par cas, lectures
     rejeu   controle 4 : rejeu au pas 1/24 des unites tenues ou qui manquent nettement (10.1, point 4)
     issues  regle de la section 9, issues A et B, issues partielles, reglement de l'attendu, temoin negatif
  Un cas deja ecrit (son npz, ou le json de sa configuration) n'est pas refait. --relire refait les lectures a
  partir des npz gardes, sans tirer.

Essais permis avant le scellement (aucun tir avec sonde sur la ligne a echelon) :
  python3 etape4.py --essai temoin|synthese|regle|pilote|tout
     temoin    temoin positif (front impose) passe par la meme chaine, aux pas 1/12 et 1/24
     synthese  signaux de synthese (deux raies de rapport connu + porteuse + translation ; une raie seule ; bruit...)
     regle     chaque categorie et chaque mention de la section 9 sur des unites fabriquees
     pilote    chemin des grilles (npz, reprise, relecture, rejeu, issues, scellement) sur des tirs fabriques

Sorties : etape4_cas.json, etape4_unites.json, etape4_issues.json, etape4_sortie.txt, etape4_enregistrements/*.npz
(essais : etape4_essais.json, etape4_essais_sortie.txt, etape4_essais_enregistrements/).
"""
import argparse
import hashlib
import json
import math
import os
import sys
import tarfile
import time

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(os.path.dirname(ICI))
sys.path.insert(0, ICI)
import sim
import lecture as le
import mesures as me
import regle as rg
import chaine as ch

D_ENR = os.path.join(ICI, "etape4_enregistrements")
D_TRAVAIL = os.path.join(ICI, "etape4_travail")
CODE = ("sim.py", "mesures.py", "lecture.py", "regle.py", "chaine.py", "etape1.py", "etape2.py", "etape4.py")


# =================================================================== sources de tirs
def _cle(phase, s):
    return f"{phase}_{'p' if s > 0 else 'm'}{abs(int(s))}"


class SourceGardee:
    """Source qui garde l'enregistrement de la cellule 267 de chaque tir (un npz par cas) et ne refait pas un tir
    deja ecrit. tire(i, omega_p, t0, phase, s) -> sortie de sim.tir ; a definir par la classe fille."""

    def __init__(self, dossier, prefixe, d, sans_tir=False):
        self.dossier, self.prefixe, self.d, self.sans_tir = dossier, prefixe, d, sans_tir
        self.mem, self.modifie, self.n_tires, self.n_relus = {}, set(), 0, 0
        os.makedirs(dossier, exist_ok=True)

    def chemin(self, i):
        return os.path.join(self.dossier, f"{self.prefixe}_f{i}_pas{self.d}.npz")

    def _cas(self, i):
        if i not in self.mem:
            self.mem[i] = {}
            if os.path.exists(self.chemin(i)):
                with np.load(self.chemin(i)) as z:
                    self.mem[i] = {k: z[k] for k in z.files}
        return self.mem[i]

    def tir(self, i, omega_p, t0, phase, s):
        c = self._cas(i)
        k = _cle(phase, s)
        if k in c and "meta_" + k in c and abs(float(c["omega_p"]) - omega_p) < 1e-12 and abs(float(c["t0"]) - t0) < 1e-9:
            self.n_relus += 1
        else:
            if self.sans_tir:
                raise RuntimeError(f"--relire : tir absent du npz ({self.chemin(i)}, {k})")
            o = self.tire(i, omega_p, t0, phase, s)
            c[k] = np.asarray(o["V"][:, 0], float)
            c["meta_" + k] = np.array([float(o["stable"]), float(o["hors_domaine"]), o["V_max"], o["V_min"], o["c_max"]])
            c["omega_p"], c["t0"], c["dt"] = np.array(omega_p), np.array(t0), np.array(1.0 / self.d)
            self.modifie.add(i)
            self.n_tires += 1
        mt = c["meta_" + k]
        return dict(V=c[k], stable=bool(mt[0]), hors_domaine=bool(mt[1]), V_max=float(mt[2]), V_min=float(mt[3]))

    def clos(self, i):
        if i in self.modifie:
            tmp = self.chemin(i) + ".tmp.npz"
            np.savez_compressed(tmp, **self.mem[i])
            os.replace(tmp, self.chemin(i))
            self.modifie.discard(i)
        self.mem.pop(i, None)


class SourceLigne(SourceGardee):
    """Ligne a diodes a echelon, avec sonde : section 3.3 (eps = 1e-3 V2, fin du tir a t0 + 400)."""

    def __init__(self, cfg, d, dossier, prefixe, sans_tir=False, permis=False):
        super().__init__(dossier, prefixe, d, sans_tir)
        self.cfg, self.permis = cfg, permis

    def tire(self, i, omega_p, t0, phase, s):
        if not self.permis:
            raise RuntimeError("tir avec sonde sur la ligne a echelon refuse : scellement de l'etape 3 non verifie")
        c = self.cfg
        return sim.tir(dict(m=c["m"], r=c["r"], pertes=c["pertes"], Qb=c["Qb"], dt=1.0 / self.d, N=ch.N_CELLULES, prise=ch.PRISE,
                            t0=t0, t_fin=t0 + ch.DUREE, sonde=dict(omega=omega_p, s=s, phase=phase, t0=t0),
                            enregistre=[ch.PRISE], bilans=None))


class SourceFront(SourceGardee):
    """Temoin positif : front impose sur la ligne lineaire (section 3.1), eps = 1e-3."""

    def __init__(self, U, cb, W, pertes, Qb, Omega_s, d, dossier, prefixe):
        super().__init__(dossier, prefixe, d)
        self.p = dict(U=U, cb=cb, W=W, pertes=pertes, Qb=Qb, Omega_s=Omega_s)

    def tire(self, i, omega_p, t0, phase, s):
        p = self.p
        return sim.tir(dict(m=None, r=None, pertes=p["pertes"], Qb=p["Qb"], Omega_s=p["Omega_s"], dt=1.0 / self.d, N=ch.N_CELLULES,
                            prise=ch.PRISE, t_fin=t0 + ch.DUREE, front_impose=dict(U=p["U"], cb=p["cb"], W=p["W"]),
                            sonde=dict(omega=omega_p, s=s, phase=phase, t0=t0), enregistre=[ch.PRISE], bilans=None))


# =================================================================== textes
def _x(v, fmt="{:.4f}"):
    if v is None:
        return "-"
    if isinstance(v, str):
        return v
    return fmt.format(v)


def lignes_resultat(titre, res):
    L = [f"{titre} : pas 1/{round(1 / res['dt'])} ; etat {('« ' + res['etat'] + ' »') if res['etat'] else 'bord et horizon'} ; "
         f"U = {_x(res.get('U'), '{:.6f}')} ; c_b0 = {_x(res.get('cb0'), '{:.6f}')} ; kappa = {_x(res.get('kappa'), '{:.6f}')} ; "
         f"frequences lisibles : {res.get('n_lisibles', 0)} sur {len(res['frequences'])}"]
    for i, fr in enumerate(res["frequences"]):
        ti = fr.get("tirs", {})
        s = (f"   f{i} omega_p = {fr['omega_p']:.4f}, t0 = {fr['t0']:.4f} : {fr['etat']}" + (f" [{fr['motif']}]" if fr.get("motif") else "")
             + f" ; {ti.get('n', 0)} tirs" + ("" if ti.get("tous_stables", True) else " DONT INSTABLES") + (" HORS DOMAINE" if ti.get("hors_domaine") else ""))
        if fr.get("T_f") is not None:
            b = fr["battements"]
            s += (f" ; w/w_lim = {fr['w_sur_w_lim']:.3f} ; T_f = {fr['T_f']:.2f} ({fr['n_echantillons']} echantillons) ; battements "
                  + " / ".join(f"{b[k]:.2f}" for k in ("hi_lo", "hi_s", "s_lo") if k in b)
                  + f" ; c_b du cas / c_b0 = {_x(fr.get('cb_cas_sur_cb0'), '{:.5f}')} ; part a blanc {_x(fr.get('part_a_blanc'), '{:.3f}')}")
        L.append(s)
        st = fr.get("stricte")
        if st:
            s = f"      stricte : part a {st['part']:.4f} ({st['parts'][0]:.4f} ; {st['parts'][1]:.4f}) ; sans translation {st['part_sans_translation']:.4f} ; "
            s += f"translation au denominateur {st['part_translation_au_denominateur']:.4f} ; rang {st['rangs']} sur {st['n_colonnes']} colonnes"
            if "R" in st:
                s += (f" ; R = {st['R']:.5f} ({st['Rs'][0]:.5f} ; {st['Rs'][1]:.5f}) ; non corrige des pertes {st['R_non_corrige_des_pertes']:.5f} ; "
                      f"ramene au passage {st['R_au_passage_du_bord']:.5f} ; raie basse / residu {st['basse_sur_residu']:.3g}")
            if fr.get("lambda2") is not None:
                s += f" ; lambda2 = {fr['lambda2']:.2e} ({'tenu' if fr['controle3'] else 'NON TENU'})"
            L.append(s)
            d = fr.get("d_stricte")
            if d:
                L.append(f"      d stricte : lambda = {d['lam']:.3e} ; K = {d['K']:.4g} ; K a 1e-3 V2 = {_x(d.get('K_a_1e-3'), '{:.4g}')} ; sans bande "
                         f"{d['K_sans_bande']:.4g} ; V_max / A_lo = {_x(d.get('V_max_sur_A_lo'), '{:.4g}')} ; {'tenue' if d['tenue'] else 'non tenue'}")
            e = [fr["phases"][ph].get("ecart_hs_impulsion_seule_sur_hd_efficace") for ph in ch.PHASES]
            if all(x is not None for x in e):
                L.append(f"      ecart efficace entre h_s et l'impulsion seule, rapporte a h_d : {e[0]:.3g} ; {e[1]:.3g}")
        elif fr.get("lambda2") is not None:
            L.append(f"      pas d'ajustement ; lambda2 = {fr['lambda2']:.2e} ({'tenu' if fr['controle3'] else 'NON TENU'})")
        to = fr.get("toleree")
        if to:
            s = f"      toleree : part a {to['part']:.4f}"
            if "R" in to:
                s += f" ; R = {to['R']:.5f} ({to['Rs'][0]:.5f} ; {to['Rs'][1]:.5f}) ; raie basse / residu {to['basse_sur_residu']:.3g}"
            d = fr.get("d_toleree")
            if d:
                s += f" ; d : lambda = {d['lam']:.3e}, K = {d['K']:.4g}, {'tenue' if d['tenue'] else 'non tenue'}"
            L.append(s)
    for nom in ("stricte", "toleree"):
        c = res.get(nom)
        if not c:
            L.append(f"   lecture {nom} : non faite")
            continue
        s = f"   lecture {nom} : a {c['a']} (part min {_x(c.get('part_min'))}) ; b {c['b']}"
        if c.get("ecart_b_max") is not None:
            s += (f" (plus grand ecart {100 * c['ecart_b_max']:.2f} %, prefacteur {c['prefacteur']:.3f}) ; c {c['c']} (T/(kappa/2pi) = "
                  f"{_x(c.get('T_sur_TH'))}) ; par l'origine : ecart {100 * c['ecart_b_max_origine']:.1f} %, T0/(kappa/2pi) = {_x(c.get('T0_sur_TH'))}, "
                  f"niveau de la loi {'tenu' if c.get('niveau_de_la_loi_tenu') else 'non tenu'}")
        else:
            s += f" ; c {c['c']}"
        s += f" ; d {c.get('d')}"
        if c.get("K_max") is not None:
            s += f" (lambda max {c['lambda_max']:.3e}, K max {c['K_max']:.4g})"
        if nom == "toleree":
            s += f" ; c_b'/c_b0 = {_x(c.get('cb_prime_sur_cb0'), '{:.6f}')}" + (" AU BORD : aucune condition tenue ni manquee" if c.get("au_bord") else "")
        L.append(s)
    c3 = res.get("controle3") or []
    L.append("   controle 3 : " + " ; ".join("sans objet" if x is None else ("tenu" if x else "NON TENU") for x in c3))
    return L


def lignes_issue(titre, iss):
    L = [f"{titre} : {iss.get('issue')}" + (" (sans mention)" if iss.get("issue") == "OUI" and iss.get("sans_mention") else "")]
    if iss.get("issue") == "pas d'issue":
        L.append("   garde-fous non tenus : " + " ; ".join(iss.get("motif", [])))
        return L
    if iss.get("issue") is None:
        L.append(f"   {iss.get('motif')}")
        return L
    d = iss["decompte"]
    L.append(f"   decompte : {d[rg.TENUE]} tenue(s), {d[rg.MANQUE]} qui manque(nt) nettement, {d[rg.INDET]} indeterminee(s) ; "
             f"unites a trois frequences lisibles : {iss['n_unites_trois_lisibles']} sur {len(iss['unites'])}")
    for u in iss["unites"]:
        L.append(f"   {u['nom']} : {u['categorie']} ; {u['n_lisibles']} frequence(s) lisible(s) ; {u['motif']}")
    for mm in iss.get("mentions", []):
        L.append(f"   mentions du OUI, unite {mm['nom']} : " + (" ; ".join(mm["mentions"]) if mm["mentions"] else "aucune"))
    if iss.get("mention_d_ensemble"):
        L.append(f"   mention : {iss['mention_d_ensemble']} (issue avant garde-fou : {iss.get('issue_avant_garde_fou')})")
    if iss.get("garde_fou_temoin_negatif"):
        L.append(f"   garde-fou du temoin negatif : {iss['garde_fou_temoin_negatif']}")
    for mn in iss.get("mentions_des_unites_qui_manquent", []):
        L.append(f"   unite {mn['nom']} (manque par {mn['manque_par']}) : ecart de U entre les deux moities {_x(mn.get('ecart_U_moities'), '{:+.3%}')}"
                 + (f" ; mention « {mn['mention']} » ; complement H3 {mn['complement_H3']}" if mn.get("mention") else ""))
    return L


# =================================================================== grilles : une configuration a un pas
def charge_table():
    T = json.load(open(os.path.join(ICI, "etape2_table.json")))
    return T


def description(T, grille, d, imp_npz):
    """Description d'une configuration pour la chaine, a partir de la table de l'etape 2 (pas d)."""
    ms = T["pas"][str(d)]
    dt = 1.0 / d
    desc = dict(nom=f"{grille}:{T['id']}", m=T["m"], dt=dt, R0=T["R0"], Rj=T["Rj"], etat=ms["etat"], U=ms.get("U"),
                cb0=ms.get("cb0"), kappa=ms.get("kappa"), condition_d=True,
                frequences=[dict(omega_p=f["omega_p"], t0=f["t0"]) for f in T["grilles"][grille]["frequences"]])
    if ms["etat"] is None:
        tp = ms["t_passage_prise"]
        desc["tau0_de_t0"] = lambda t0, tp=tp: tp + (t0 - 30.0)          # report par le decalage t0 - 30 (7.2)
        v = imp_npz[f"{T['id']}__pas{d}"]
        desc["imp"] = dict(t=np.arange(len(v)) * dt, v=v, t_passage=tp)
    return desc


def fichier_travail(grille, ident, d):
    return os.path.join(D_TRAVAIL, f"{grille}_{ident}_pas{d}.json")


def traite(tache):
    """Une configuration d'une grille a un pas : tirs (ou relecture des npz), lectures, json de travail."""
    grille, ident, d, relire, permis = tache
    f = fichier_travail(grille, ident, d)
    if os.path.exists(f) and not relire:
        return f, 0, 0, 0.0
    t = time.time()
    table = charge_table()
    T = table["configurations"][ident]
    cfg = dict(m=T["m"], r=T["r"], pertes=T["pertes"], Qb=T["Qb"])
    with np.load(os.path.join(ICI, "etape2_impulsions.npz")) as z:
        desc = description(T, grille, d, z)
    src = SourceLigne(cfg, d, D_ENR, f"{grille}_{ident}", sans_tir=relire, permis=permis)
    res = ch.lire_configuration(desc, src)
    res.update(grille=grille, id=ident, m=T["m"], r=T["r"], niveau=T["niveau"], pertes=T["pertes"], Qb=T["Qb"], realiste=T["realiste"],
               ecart_U_moities=T["pas"][str(d)].get("ecart_U_moities"), tirs_faits=src.n_tires, tirs_relus=src.n_relus,
               secondes=time.time() - t)
    os.makedirs(D_TRAVAIL, exist_ok=True)
    tmp = f + ".tmp"
    json.dump(ch.propre(res), open(tmp, "w"), indent=1, ensure_ascii=False)
    os.replace(tmp, f)
    return f, src.n_tires, src.n_relus, time.time() - t


def lance(taches, processus):
    if not taches:
        return []
    if processus == 2 and len(taches) > 1:
        import multiprocessing as mp
        with mp.Pool(2) as pool:
            return pool.map(traite, taches, chunksize=1)
    return [traite(x) for x in taches]


def charge(grille, ident, d):
    f = fichier_travail(grille, ident, d)
    return json.load(open(f)) if os.path.exists(f) else None


def unite_complete(res12, res24):
    """Unite de jugement d'une configuration realiste, avec son rejeu au pas 1/24 s'il existe."""
    u = ch.unite_de(res12, nom=res12.get("id", res12.get("nom")), m=res12.get("m"), r=res12.get("r"), Qb=res12.get("Qb"),
                    ecart_U_moities=res12.get("ecart_U_moities"))
    u["pas_moitie"] = None if res24 is None else ch.unite_de(res24, nom=u["nom"])
    return u


def temoin_negatif_de(grilleB):
    """10.3 : loi m = 1 sans pertes, les deux echelons, frequences de la grille B, lu echelon par echelon.
    grilleB : dict id -> resultat au pas 1/12. Renvoie (dict pour regle.issue, detail)."""
    detail, trois, tient = [], False, False
    for r in ch.ECHELONS:
        res = grilleB.get(ch.ident(1, r, "sans_pertes"))
        if res is None:
            return None, None
        t = res.get("toleree") or {}
        n3 = res.get("n_lisibles", 0) == 3
        abc = bool(n3 and not t.get("au_bord") and all(t.get(c) == "tenue" for c in "abc"))
        detail.append(dict(echelon=ch.nom_echelon(r), etat=res.get("etat"), n_lisibles=res.get("n_lisibles", 0), trois_lisibles=n3,
                           tient_abc_toleree=abc, a=t.get("a"), b=t.get("b"), c=t.get("c"), au_bord=bool(t.get("au_bord")),
                           pouvoir="eprouve" if n3 else "sans pouvoir : le garde-fou n'a pas ete eprouve a cet echelon"))
        trois, tient = trois or n3, tient or abc
    return dict(trois_lisibles=trois, tient_abc_toleree=tient), detail


def garde_fous_etape1():
    f = os.path.join(ICI, "etape1_resultats.json")
    if not os.path.exists(f):
        return None
    return json.load(open(f)).get("garde_fous")


def assemble(grilles, dit):
    """Regle de la section 9 sur ce qui est ecrit ; issues rendues seulement pour un ensemble complet."""
    table = charge_table()
    cfgs = ch.configurations()
    gf = garde_fous_etape1()
    tout_cas, tout_unites, tout_issues = {}, {}, {}
    resB = {c["id"]: charge("B", c["id"], 12) for c in cfgs}
    tn, tn_detail = temoin_negatif_de({k: v for k, v in resB.items() if v is not None})
    dit("")
    dit("== Garde-fous de l'etape 1 (etape1_resultats.json, a refaire avec le code scelle avant l'etape 4) ==")
    dit("   " + ("ABSENTS : pas d'issue possible" if gf is None else " ; ".join(f"{k} : {'tenu' if v else 'NON TENU'}" for k, v in gf.items())))
    dit("== Temoin negatif (10.3 : m = 1, sans pertes, frequences de la grille B) ==")
    if tn_detail is None:
        dit("   non calcule (cas de la grille B manquants) : les issues ne peuvent pas etre rendues")
    else:
        for x in tn_detail:
            dit(f"   echelon {x['echelon']} : {x['n_lisibles']} frequence(s) lisible(s) ; a {x['a']}, b {x['b']}, c {x['c']} (lecture toleree"
                f"{', au bord' if x['au_bord'] else ''}) ; {x['pouvoir']}")
        dit("   garde-fou : " + ("DECLENCHE (trois frequences lisibles et a, b, c tenues a un echelon au moins)" if tn["tient_abc_toleree"]
                                 else ("eprouve, non declenche" if tn["trois_lisibles"] else "sans objet (pas trois frequences lisibles) : tout OUI porterait « non eprouve par le temoin negatif »")))
    for g in grilles:
        tout_cas[g], unites, manquants = {}, [], []
        dit("")
        dit(f"== Grille {g} : cas ==")
        for c in cfgs:
            r12, r24 = charge(g, c["id"], 12), charge(g, c["id"], 24)
            tout_cas[g][c["id"]] = dict(pas12=r12, pas24=r24)
            if r12 is None:
                manquants.append(c["id"])
                continue
            for l in lignes_resultat(f"grille {g}, {c['id']}", r12):
                dit(l)
            if r24 is not None:
                for l in lignes_resultat(f"grille {g}, {c['id']} (rejeu, controle 4)", r24):
                    dit(l)
            if c["realiste"]:
                u = unite_complete(r12, r24)
                u["categorie"] = rg.categorie(u)
                unites.append(u)
        tout_unites[g] = unites
        dit("")
        dit(f"== Grille {g} : unites de jugement (configurations realistes, racine de la frequence) ==")
        for u in unites:
            k = u["categorie"]
            dit(f"   {u['nom']} : {k['categorie']} ; au pas 1/12 : {k['categorie_au_pas_1_12']} ; au pas 1/24 : {_x(k['categorie_au_pas_1_24'])} ; "
                f"mouvement de R : {_x(k['mouvement_R'], '{:.3%}')} ; {u['n_lisibles']} frequence(s) lisible(s) ; {k['motif']}")
        # ---- issues : d'ensemble si les seize unites sont la, partielle si les huit de l'echelon sont la
        iss = {}
        complet = lambda us, n: len(us) == n and tn is not None and gf is not None
        if gf is None:
            iss["ensemble"] = dict(issue="pas d'issue", motif=["etape1_resultats.json absent"])
        else:
            if complet(unites, 16) or not all(gf.values()):
                iss["ensemble"] = rg.issue(unites, gf, tn)
            else:
                iss["ensemble"] = dict(issue=None, motif=f"incomplet : {len(unites)} unites sur 16 ecrites" + ("" if tn is not None else " ; temoin negatif non calcule"))
            for r in ch.ECHELONS:
                us = [u for u in unites if u["r"] == r]
                cle = f"echelon_{r:.4f}"
                if complet(us, 8) or not all(gf.values()):
                    iss[cle] = rg.issue(us, gf, tn)
                else:
                    iss[cle] = dict(issue=None, motif=f"incomplet : {len(us)} unites sur 8 ecrites" + ("" if tn is not None else " ; temoin negatif non calcule"))
        iss["reglement_de_l_attendu"] = rg.reglement_attendu(iss) if iss["ensemble"].get("issue") else None
        if g == "B":
            iss["raison_2"] = rg.raison_2(unites) if len(unites) == 16 else None
        iss["temoin_negatif"] = dict(pour_la_regle=tn, detail=tn_detail)
        iss["configurations_manquantes"] = manquants
        tout_issues[g] = iss
        dit("")
        dit(f"== Grille {g} : issues ==")
        for l in lignes_issue(f"Issue {g} (ensemble)", iss["ensemble"]):
            dit(l)
        for r in ch.ECHELONS:
            for l in lignes_issue(f"Issue {g}, partielle, echelon {ch.nom_echelon(r)}", iss[f"echelon_{r:.4f}"]):
                dit(l)
        ra = iss["reglement_de_l_attendu"]
        if ra:
            dit(f"   reglement de l'attendu (grille {g}) : la loi sort : {'oui' if ra['la_loi_sort'] else 'non'} ; attendu « non » : {ra['attendu_non']} "
                f"(issue partielle de l'echelon 4/9 : {ra['issue_partielle_echelon_4_9']})" + ("" if g == "B" else " [donne a cote ; la reponse se lit sur l'issue B]"))
        if g == "B" and iss.get("raison_2"):
            dit("   raison 2 du critere, pour l'echelon (10.1, point 5) : " + " ; ".join(
                f"echelon {ch.nom_echelon(x['r'])}, Qb = {x['Qb']} : {x['raison_2']}" for x in iss["raison_2"]))
    return tout_cas, tout_unites, tout_issues


# =================================================================== scellement
def verifie_scellement(archive):
    """L'archive scellee de l'etape 3 doit etre inscrite (empreinte SHA-256) dans horodatage.txt, et les fichiers
    du code en place doivent etre ceux de l'archive."""
    if not archive or not os.path.exists(archive):
        return False, "archive scellee absente (--archive)"
    h = hashlib.sha256(open(archive, "rb").read()).hexdigest()
    hor = open(os.path.join(RACINE, "horodatage.txt")).read()
    if h not in hor:
        return False, f"empreinte de l'archive ({h[:16]}...) non inscrite dans horodatage.txt"
    with tarfile.open(archive) as tar:
        noms = {os.path.basename(m.name): m for m in tar.getmembers() if m.isfile()}
        for f in CODE + ("etape2_table.json",):
            if f not in noms:
                return False, f"{f} absent de l'archive"
            if tar.extractfile(noms[f]).read() != open(os.path.join(ICI, f), "rb").read():
                return False, f"{f} differe de l'archive scellee"
    return True, h


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--archive")
    ap.add_argument("--grille", default="AB", choices=("A", "B", "AB"))
    ap.add_argument("--echelon", default="tous", choices=("4sur9", "0.64", "tous"))
    ap.add_argument("--loi", default="")
    ap.add_argument("--niveau", default="")
    ap.add_argument("--etapes", default="cas,rejeu,issues")
    ap.add_argument("--processus", type=int, default=1, choices=(1, 2))
    ap.add_argument("--relire", action="store_true")
    ap.add_argument("--essai", choices=("temoin", "synthese", "regle", "pilote", "tout"))
    args = ap.parse_args()
    if args.essai:
        import etape4_essais
        etape4_essais.main(args.essai)
        return
    S = []

    def dit(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        S.append(s)

    etapes = [e for e in args.etapes.split(",") if e]
    permis, motif = verifie_scellement(args.archive)
    if not permis and not args.relire and any(e in etapes for e in ("cas", "rejeu")):
        print("REFUS : " + motif + ". Aucun tir avec sonde n'est fait sur la ligne a echelon avant le scellement de l'etape 3 "
              "(complement, section 5). Essais permis : --essai temoin|synthese|regle|pilote|tout.")
        sys.exit(2)
    t_debut = time.time()
    grilles = list(args.grille)
    lois = [float(x) for x in args.loi.split(",") if x] or list(ch.LOIS)
    niveaux = [x for x in args.niveau.split(",") if x] or [n[0] for n in ch.NIVEAUX]
    sel = [c for c in ch.configurations() if (args.echelon == "tous" or ch.nom_echelon(c["r"]) == args.echelon)
           and any(abs(c["m"] - l) < 1e-9 for l in lois) and c["niveau"] in niveaux]
    dit("Equipe S1 -- etape 4 du complement version 2 : tirs avec sonde, lectures, regle d'ensemble.")
    dit(f"archive scellee : {motif if permis else 'non verifiee (' + motif + ')'} ; selection : grille(s) {args.grille}, echelon {args.echelon}, "
        f"{len(sel)} configuration(s) ; etapes : {', '.join(etapes)}")
    emp = {f: hashlib.sha256(open(os.path.join(ICI, f), "rb").read()).hexdigest() for f in CODE}
    dit("empreintes SHA-256 : " + " ; ".join(f"{k} {v[:16]}" for k, v in emp.items()))
    if "cas" in etapes:
        r = lance([(g, c["id"], 12, args.relire, permis) for g in grilles for c in sel], args.processus)
        dit(f"cas au pas 1/12 : {len(r)} configuration(s) ; {sum(x[1] for x in r)} tirs faits, {sum(x[2] for x in r)} relus des npz ; {sum(x[3] for x in r):.0f} s")
    if "rejeu" in etapes:
        # controle 4 : toute unite tenue ou qui manque nettement au pas 1/12 est rejouee au pas 1/24 (memes omega_p, memes t0)
        taches = []
        for g in grilles:
            for c in sel:
                if not c["realiste"]:
                    continue
                r12 = charge(g, c["id"], 12)
                if r12 is None:
                    continue
                cat, _, _ = rg.categorie_a_un_pas(ch.unite_de(r12))
                if cat in (rg.TENUE, rg.MANQUE):
                    taches.append((g, c["id"], 24, args.relire, permis))
        r = lance(taches, args.processus)
        dit(f"rejeu au pas 1/24 : {len(r)} unite(s) tenue(s) ou qui manque(nt) nettement ; {sum(x[1] for x in r)} tirs faits, "
            f"{sum(x[2] for x in r)} relus ; {sum(x[3] for x in r):.0f} s")
    if "issues" in etapes:
        cas, unites, issues = assemble(grilles, dit)
        suff = "" if args.grille == "AB" else f"_grille_{args.grille}"
        json.dump(ch.propre(dict(empreintes=emp, archive=motif if permis else None, cas=cas)),
                  open(os.path.join(ICI, f"etape4_cas{suff}.json"), "w"), indent=1, ensure_ascii=False)
        json.dump(ch.propre(unites), open(os.path.join(ICI, f"etape4_unites{suff}.json"), "w"), indent=1, ensure_ascii=False)
        json.dump(ch.propre(issues), open(os.path.join(ICI, f"etape4_issues{suff}.json"), "w"), indent=1, ensure_ascii=False)
        dit("")
        dit(f"duree : {time.time() - t_debut:.0f} s")
        open(os.path.join(ICI, f"etape4_sortie{suff}.txt"), "w").write("\n".join(S) + "\n")


if __name__ == "__main__":
    main()
