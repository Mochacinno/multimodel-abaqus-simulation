# -*- coding: utf-8 -*-
# =====================================================================
#  03 - Post-traitement : k_eff et (rho c)_eff
#  Dans le terminal Abaqus, dossier de travail :
#      abaqus python 03_post_keff.py
# =====================================================================
from odbAccess import openOdb

Lc, R, N, f = [float(x) for x in open('ver_params.txt').read().split()]
dT = 1.0
k_au, k_os = 317.0, 0.4

odb  = openOdb('VER_HOMOG.odb', readOnly=True)
inst = odb.rootAssembly.instances['VER-1']

ks = []
for d in ('X', 'Y', 'Z'):
    fr  = odb.steps['SS_'+d].frames[-1]
    sub = fr.fieldOutputs['RFL'].getSubset(region=inst.nodeSets[d+'1'])
    Q = 0.0
    for v in sub.values:
        try:
            Q += float(v.data[0])
        except TypeError:
            Q += float(v.data)
    # k = Q*Lc/(Lc^2*dT) ; unites internes -> W/m/K directement
    ks.append(abs(Q)/(Lc*dT))
odb.close()

k_eff = (ks[0] + ks[1] + ks[2])/3.0
# Verification : Maxwell-Garnett (spheres diluees, contact parfait)
dk = k_au - k_os
k_mg = k_os*(k_au + 2*k_os + 2*f*dk)/(k_au + 2*k_os - f*dk)
rc = f*19300*129 + (1-f)*1900*1300

print("f = %.4f, N = %d" % (f, int(N)))
print("k_xx, k_yy, k_zz = %.4f  %.4f  %.4f W/m/K" % tuple(ks))
print("k_eff (moyenne)  = %.4f W/m/K   | Maxwell-Garnett : %.4f"
      % (k_eff, k_mg))
print("(rho c)_eff      = %.4e J/m3/K (loi des melanges, exacte)" % rc)

fp = open('keff.txt', 'w')
fp.write('%g\n' % k_eff)
fp.close()
