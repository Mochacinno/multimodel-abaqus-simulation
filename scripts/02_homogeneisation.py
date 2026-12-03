# -*- coding: utf-8 -*-
# =====================================================================
#  02 - Homogeneisation thermique du VER (k_eff)
#  Copie le modele VER_TTM, remplace l'or TTM par de l'or classique
#  et lance 3 calculs stationnaires : dT = 1 K impose selon X, Y, Z,
#  autres faces adiabatiques.
#  A lancer dans Abaqus/CAE apres 01_ver_ttm.py
# =====================================================================
from abaqus import *
from abaqusConstants import *

SRC, NOM = 'VER_TTM', 'VER_HOMOG'

L_U, T_U = 1e-6, 1e-12
E_U = T_U*L_U
M_U = E_U*T_U**2/L_U**2
def k_(v):   return v*T_U*L_U/E_U
def rho_(v): return v*L_U**3/M_U
def c_(v):   return v*M_U/E_U

if NOM in mdb.models.keys():
    del mdb.models[NOM]
m = mdb.Model(name=NOM, objectToCopy=mdb.models[SRC])
a = m.rootAssembly
inst = a.instances['VER-1']

# Nettoyage : steps transitoires et temperature initiale
for st in ('DIFFUSION', 'TTM'):
    if st in m.steps.keys():
        del m.steps[st]
if 'T0' in m.predefinedFields.keys():
    del m.predefinedFields['T0']

# Or "classique" (pas de UMATHT en stationnaire)
au = m.Material(name='GOLD')
au.Density(table=((rho_(19300.),),))
au.Conductivity(table=((k_(317.),),))
au.SpecificHeat(table=((c_(129.),),))
m.sections['Sec_Or'].setValues(material='GOLD')

# 3 steps stationnaires
dirs = (('X', 'X0', 'X1'), ('Y', 'Y0', 'Y1'), ('Z', 'Z0', 'Z1'))
prev = 'Initial'
for i, (d, f0, f1) in enumerate(dirs):
    st = 'SS_' + d
    m.HeatTransferStep(name=st, previous=prev, response=STEADY_STATE,
                       timePeriod=1.0, initialInc=1.0, minInc=1e-5,
                       maxInc=1.0, maxNumInc=100)
    m.TemperatureBC(name='T_'+f0, createStepName=st,
                    region=inst.sets[f0], magnitude=1.0)
    m.TemperatureBC(name='T_'+f1, createStepName=st,
                    region=inst.sets[f1], magnitude=0.0)
    if i > 0:
        _, p0, p1 = dirs[i-1]
        m.boundaryConditions['T_'+p0].deactivate(st)
        m.boundaryConditions['T_'+p1].deactivate(st)
    prev = st

for k in list(m.fieldOutputRequests.keys()):
    del m.fieldOutputRequests[k]
m.FieldOutputRequest(name='F-Homog', createStepName='SS_X',
                     variables=('NT', 'HFL', 'RFL'))

if NOM in mdb.jobs.keys():
    del mdb.jobs[NOM]
mdb.Job(name=NOM, model=NOM, description='Homogeneisation k_eff')
print("Modele %s pret : lancer le job puis 03_post_keff.py" % NOM)
