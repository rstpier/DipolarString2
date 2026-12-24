#!/usr/bin/env python3
"""Equipe S1 -- regle d'ensemble (complement version 2, sections 9, 10.1 point 4, 10.3 et fin de la section 4).

Une unite (configuration realiste : loi, echelon, Qb, pertes en racine) est un dict :
    nom, m, r, Qb
    etat           None | 'pas de bord' | 'pas d'horizon' | 'bord non mesure'
    n_lisibles     nombre de frequences lisibles (0 a 3)
    stricte, toleree : dict(a, b, c, d) de statuts parmi
                   'tenue' | 'non tenue' | 'manque nettement' | 'non evaluable' ;
                   toleree peut porter au_bord=True : elle ne tient alors aucune condition et n'en manque
                   aucune nettement (section 7.4, version 2)
    controle3      liste de trois valeurs : True (tenu), False (non tenu), None (sans objet : pas de fenetre)
    R              liste des trois rapports R (lecture stricte, moyenne des deux phases), None si non lu
    pas_moitie     None (non rejouee), ou la meme unite au pas 1/24 (memes cles : etat, n_lisibles, stricte,
                   toleree, controle3, R)
    mentions       donnees des mentions : niveau_de_la_loi_tenu (bool), basse_sur_residu_min (nombre),
                   part_translation_au_denominateur_min (nombre), ecart_U_moities (nombre)

Categories : 'tenue', 'manque nettement', 'indeterminee'.
"""

TENUE, MANQUE, INDET = "tenue", "manque nettement", "indeterminee"
MENTION_DERIVE = "bord qui derive : une lecture a frequences fixes peut manquer des raies presentes"
MENTION_NON_DISCRIMINANTE = "lecture non discriminante dans une zone d'oscillations"


def _tient(lect, cond):
    return lect is not None and not lect.get("au_bord", False) and lect.get(cond) == "tenue"


def _manque(lect, cond):
    # une lecture toleree « au bord » ne manque aucune condition nettement (section 14, 7.4)
    return lect is not None and not lect.get("au_bord", False) and lect.get(cond) == "manque nettement"


def categorie_a_un_pas(u):
    """Categorie de l'unite a un pas de temps donne, controle 4 et rejeu non comptes.
    Renvoie (categorie, motif, par) ; par : 'etat', 'a', 'b' ou None."""
    etat = u.get("etat")
    if etat in ("pas de bord", "pas d'horizon"):
        return MANQUE, etat, "etat"
    if etat == "bord non mesure":
        return INDET, "bord non mesure", None
    s, t = u.get("stricte"), u.get("toleree")
    c3 = u.get("controle3") or []
    n = u.get("n_lisibles", 0)
    if n == 3 and all(_tient(t, c) for c in "abcd") and len(c3) == 3 and all(x is True for x in c3):
        return TENUE, "a, b, c, d tenues dans la lecture toleree ; controle 3 tenu aux trois frequences", None
    for c in "ab":
        if _manque(s, c) and _manque(t, c):
            return MANQUE, f"{c} manque nettement dans la lecture stricte et dans la lecture toleree", c
    manquent = []
    if n < 3:
        manquent.append(f"lisibilite : {n} frequence(s) lisible(s) sur 3")
    if t is None:
        manquent.append("lecture toleree non faite")
    elif t.get("au_bord"):
        manquent.append("lecture toleree au bord : aucune condition tenue ni manquee")
    else:
        for c in "abcd":
            if t.get(c) != "tenue":
                manquent.append(f"{c} : {t.get(c)}")
    for c in "ab":
        if (_manque(s, c) or _manque(t, c)) and not (_manque(s, c) and _manque(t, c)):
            manquent.append(f"{c} ne manque nettement que dans la lecture {'stricte' if _manque(s, c) else 'toleree'}")
    if any(x is False for x in c3):
        manquent.append("non lineaire a 1e-3 (controle 3 non tenu)")
    elif n == 3 and not (len(c3) == 3 and all(x is True for x in c3)):
        manquent.append("controle 3 sans objet a une frequence")
    return INDET, " ; ".join(manquent), None


def mouvement_R(u):
    """Plus grand |R(1/24)/R(1/12) - 1| sur les frequences, ou None si un R manque."""
    pm = u.get("pas_moitie")
    R12, R24 = u.get("R"), (pm or {}).get("R")
    if not R12 or not R24 or len(R12) != len(R24) or any(x is None or not x > 0 for x in list(R12) + list(R24)):
        return None
    return max(abs(b / a - 1.0) for a, b in zip(R12, R24))


def categorie(u):
    """Categorie finale (section 9 et 10.1 point 4). L'etat, les conditions et la categorie sont ceux du pas
    1/12 ; toute unite tenue ou qui manque nettement est rejouee au pas 1/24 :
      tenue           le reste si elle l'est aussi au pas 1/24 et si R y bouge de moins de 2 % a chaque frequence ;
      manque nettement le reste si elle manque aussi nettement au pas 1/24 (le mouvement de R n'y entre pas) ;
      sinon indeterminee, « pas de temps non converge ».
    Renvoie dict(categorie, motif, par, categorie_au_pas_1_12, categorie_au_pas_1_24, mouvement_R,
                 categorie_si_l_etat_dispense_du_rejeu)."""
    cat, motif, par = categorie_a_un_pas(u)
    out = dict(categorie=cat, motif=motif, par=par, categorie_au_pas_1_12=cat, categorie_au_pas_1_24=None,
               mouvement_R=None)
    if cat == INDET:
        return out
    pm = u.get("pas_moitie")
    if pm is None:
        out.update(categorie=INDET, motif=motif + " ; non rejouee au pas 1/24 (controle 4 non fait)")
        if par == "etat":
            out["categorie_si_l_etat_dispense_du_rejeu"] = MANQUE
        return out
    cat24, motif24, _ = categorie_a_un_pas(pm)
    out["categorie_au_pas_1_24"] = cat24
    if cat == TENUE:
        mv = mouvement_R(u)
        out["mouvement_R"] = mv
        if cat24 == TENUE and mv is not None and mv < 0.02:
            out["motif"] = motif + " ; tenue aussi au pas 1/24, R bouge de moins de 2 % (controle 4 tenu)"
            return out
        out.update(categorie=INDET, motif="pas de temps non converge (tenue au pas 1/12 ; au pas 1/24 : "
                   f"{cat24}{'' if mv is None else f', mouvement de R {100*mv:.2f} %'})")
        return out
    # manque nettement au pas 1/12
    if par == "etat":
        out["categorie_si_l_etat_dispense_du_rejeu"] = MANQUE
    if cat24 == MANQUE:
        out["motif"] = motif + f" ; manque aussi nettement au pas 1/24 ({motif24})"
        return out
    out.update(categorie=INDET, motif=f"pas de temps non converge (manque nettement au pas 1/12 par {motif} ; "
                                      f"au pas 1/24 : {cat24}, {motif24})")
    return out


def mentions_oui(u, temoin_negatif_trois_lisibles):
    """Mentions d'un OUI pour l'unite qui le fonde (section 9)."""
    m = []
    mm = u.get("mentions") or {}
    if not mm.get("niveau_de_la_loi_tenu", False):
        m.append("niveau de la loi non tenu")
    b = mm.get("basse_sur_residu_min")
    if b is None or b < 1.0:
        m.append("raie basse non distincte du residu")
    p = mm.get("part_translation_au_denominateur_min")
    if p is not None and p < 0.50:
        m.append("a tenue grace a la colonne de translation")
    if not temoin_negatif_trois_lisibles:
        m.append("non eprouve par le temoin negatif")
    return m


def mention_non(u, c):
    """Mention d'un NON : pour une unite qui manque par a ou b, l'ecart de U entre les deux moities de la ligne
    est rapporte ; au-dela de 0,1 %, la mention « bord qui derive » (le complement H3 est alors a donner a cote)."""
    if c.get("par") not in ("a", "b"):
        return None
    e = (u.get("mentions") or {}).get("ecart_U_moities")
    d = dict(nom=u.get("nom"), manque_par=c["par"], ecart_U_moities=e)
    if e is not None and abs(e) > 1e-3:
        d["mention"] = MENTION_DERIVE
        d["complement_H3"] = "a donner a cote (etape 5)"
    return d


def issue(unites, garde_fous=None, temoin_negatif=None):
    """unites : liste d'unites (16 pour une grille, 8 pour un echelon).
    garde_fous : dict nom -> bool (controles 1, 2, 5 ; temoin positif ; controles 3 et 4 du temoin).
    temoin_negatif : None, ou dict(trois_lisibles=bool, tient_abc_toleree=bool) (a l'un au moins des echelons).
    Renvoie dict(issue, sans_mention, decompte, unites, n_unites_trois_lisibles, mentions, ...)."""
    if garde_fous is not None and not all(garde_fous.values()):
        return dict(issue="pas d'issue", sans_mention=False, motif=[k for k, v in garde_fous.items() if not v])
    cats = [categorie(u) for u in unites]
    decompte = {c: sum(1 for k in cats if k["categorie"] == c) for c in (TENUE, MANQUE, INDET)}
    out = dict(decompte=decompte,
               unites=[dict(nom=u.get("nom"), n_lisibles=u.get("n_lisibles"), etat=u.get("etat"), **c)
                       for u, c in zip(unites, cats)],
               n_unites_trois_lisibles=sum(1 for u in unites if u.get("n_lisibles") == 3),
               mentions=[], mentions_des_unites_qui_manquent=[], sans_mention=False)
    for u, c in zip(unites, cats):
        if c["categorie"] == MANQUE or c["categorie_au_pas_1_12"] == MANQUE:
            mn = mention_non(u, c)
            if mn:
                out["mentions_des_unites_qui_manquent"].append(mn)
    tn3 = bool(temoin_negatif and temoin_negatif.get("trois_lisibles"))
    if decompte[TENUE] >= 1:
        out["issue"] = "OUI"
        par_unite = []
        for u, c in zip(unites, cats):
            if c["categorie"] == TENUE:
                par_unite.append(dict(nom=u.get("nom"), mentions=mentions_oui(u, tn3)))
        out["mentions"] = par_unite
        # le OUI est « sans mention » si une unite au moins le fonde sans porter de mention
        out["sans_mention"] = any(len(p["mentions"]) == 0 for p in par_unite)
        if tn3 and temoin_negatif.get("tient_abc_toleree"):
            out["issue"] = "CONDITIONNEL"
            out["issue_avant_garde_fou"] = "OUI"
            out["mention_d_ensemble"] = MENTION_NON_DISCRIMINANTE
            out["sans_mention"] = False
            out["garde_fou_temoin_negatif"] = "applique"
        elif not tn3:
            out["garde_fou_temoin_negatif"] = "sans objet"
        else:
            out["garde_fou_temoin_negatif"] = "eprouve, non declenche"
    elif decompte[MANQUE] == len(unites):
        out["issue"] = "NON"
    else:
        out["issue"] = "CONDITIONNEL"
        out["ce_qui_manque"] = [dict(nom=u.get("nom"), n_lisibles=u.get("n_lisibles"), categorie=c["categorie"],
                                     motif=c["motif"]) for u, c in zip(unites, cats) if c["categorie"] != TENUE]
    return out


def issues_grille(unites, garde_fous=None, temoin_negatif=None):
    """Issue d'ensemble et issues partielles par echelon (cle 'r' de chaque unite)."""
    out = dict(ensemble=issue(unites, garde_fous, temoin_negatif))
    for r in sorted({u["r"] for u in unites if "r" in u}, reverse=False):
        out[f"echelon_{r:.4f}"] = issue([u for u in unites if u.get("r") == r], garde_fous, temoin_negatif)
    return out


def reglement_attendu(issues):
    """Fin de la section 4. issues : sortie de issues_grille pour une grille.
    La loi « sort » si l'issue est OUI sans mention ; l'attendu « non » est confirme si l'issue partielle de
    l'echelon 4/9 est NON ; non tranche dans tout autre cas, CONDITIONNEL compris."""
    ens = issues["ensemble"]
    cle49 = f"echelon_{4/9:.4f}"
    p49 = issues.get(cle49, {})
    return dict(la_loi_sort=bool(ens.get("issue") == "OUI" and ens.get("sans_mention")),
                issue_d_ensemble=ens.get("issue"), sans_mention=bool(ens.get("sans_mention")),
                issue_partielle_echelon_4_9=p49.get("issue"),
                attendu_non="confirme" if p49.get("issue") == "NON" else "non tranche")


def raison_2(unites):
    """10.1 point 5, pour l'echelon : a echelon et Qb egaux, la raison 2 est confirmee si l'unite m = 1 n'est pas
    tenue alors qu'une voisine (m = 0,75 ou 1,5) l'est ; dementie si l'unite m = 1 est tenue ; non tranchee sinon."""
    out = []
    cats = {(u.get("m"), u.get("r"), u.get("Qb")): categorie(u)["categorie"] for u in unites}
    for (r, Qb) in sorted({(k[1], k[2]) for k in cats}):
        c1 = cats.get((1, r, Qb))
        voisines = [cats.get((mm, r, Qb)) for mm in (0.75, 1.5)]
        if c1 == TENUE:
            v = "dementie"
        elif c1 is not None and TENUE in voisines:
            v = "confirmee"
        else:
            v = "non tranchee"
        out.append(dict(r=r, Qb=Qb, unite_m_1=c1, voisines=voisines, raison_2=v))
    return out
