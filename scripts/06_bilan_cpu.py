# -*- coding: utf-8 -*-
# =====================================================================
#  06 - Bilan des temps de calcul de l'etude parametrique
#  Dans le dossier de travail :  abaqus python 06_bilan_cpu.py
#  (ou n'importe quel Python)
#  Lit etude_param.csv + les .dat/.sta de chaque job
#  -> ecrit bilan_cpu.csv (ouvrable dans Excel, separateur ;)
# =====================================================================
import os, re

def lire_dat(nom):
    res = dict(cpu='', wall='', noeuds='', elements='')
    fic = 'results/' + nom + '.dat'
    if not os.path.exists(fic):
        return res
    for ligne in open(fic):
        u = ligne.upper()
        nb = re.findall(r'[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?', ligne)
        if not nb:
            continue
        if 'TOTAL CPU TIME' in u:
            res['cpu'] = nb[-1]
        elif 'WALLCLOCK TIME' in u:
            res['wall'] = nb[-1]
        elif 'NUMBER OF NODES IS' in u and res['noeuds'] == '':
            res['noeuds'] = nb[-1]
        elif 'NUMBER OF ELEMENTS IS' in u and res['elements'] == '':
            res['elements'] = nb[-1]
    return res

def lire_sta(nom):
    fic = 'results/' + nom + '.sta'
    if not os.path.exists(fic):
        return '', ''
    n, statut = 0, 'inconnu'
    for ligne in open(fic):
        champs = ligne.split()
        if len(champs) > 2 and champs[0].isdigit() and champs[1].isdigit():
            n += 1
        if 'COMPLETED SUCCESSFULLY' in ligne.upper():
            statut = 'OK'
        elif 'HAS NOT BEEN COMPLETED' in ligne.upper():
            statut = 'ECHEC'
    return str(n), statut

lignes = open('param_study.csv').read().strip().split('\n')
entete = lignes[0]
out = open('cpu_study.csv', 'w')
out.write(entete + ';noeuds;elements_dat;increments;statut;cpu_s;wall_s\n')
print('%-18s %8s %10s %10s %8s' % ('job', 'elem', 'incr', 'CPU(s)', 'statut'))
for l in lignes[1:]:
    nom = l.split(';')[0]
    d = lire_dat(nom)
    ninc, statut = lire_sta(nom)
    out.write('%s;%s;%s;%s;%s;%s;%s\n' % (
        l, d['noeuds'], d['elements'], ninc, statut, d['cpu'], d['wall']))
    print('%-18s %8s %10s %10s %8s' % (nom, d['elements'], ninc,
                                       d['cpu'], statut))
out.close()
print('-> cpu_study.csv')
