# -*- coding: utf-8 -*-
# =====================================================================
#  05 - Etude parametrique sur le VER TTM (rayon / fraction volumique)
#  Geometrie en nm ; unites internes : nm, ps, energie 1e-21 J
#  (k [W/m/K] garde la meme valeur numerique)
#
#  A lancer dans Abaqus/CAE : File > Run Script
#  Cree un modele + un job par cas. Si LANCER = True, les jobs sont
#  soumis l'un apres l'autre (CAE reste bloque pendant les calculs).
#  Ensuite : abaqus python 06_bilan_cpu.py
#
#  NB : pas de sum()/max()/min()/all() ici, Abaqus les remplace.
# =====================================================================
from abaqus import *
from abaqusConstants import *
import mesh, random, math

# ======================= PARAMETRES =======================
RAYONS   = [5.0, 10.0, 25.0, 50.0]      # [nm]
FRACTIONS = [0.05, 0.075, 0.10]         # fraction volumique d'or

# Taille du VER :
#   'N_FIXE'  : meme nombre de particules N_CIBLE pour tous les cas
#               (Lc deduit de R et f)
#   'LC_FIXE' : meme cote LC_NM pour tous les cas (N deduit de R et f)
MODE     = 'N_FIXE'
N_CIBLE  = 30
LC_NM    = 200.0

GAP_R    = 0.3      # distance mini entre surfaces = GAP_R * R
SEED     = 42
NCPU     = 1        # garder 1 pour comparer les temps CPU
LANCER   = False    # True : soumet tous les jobs a la suite
FORTRAN  = r'H:\PRI\umatht_ttm.for'    # <-- a verifier

T_INI    = 310.0
F_LAS    = 10.0     # fluence locale [J/m2]
Q_ABS    = 1.0      # efficacite d'absorption (depend de R et lambda !)
TAU      = 100e-15  # [s]
T0_PIC   = 500e-15  # [s]

AU = dict(rho=19300., c=129., k=317., gam=66., G=2.2e16)
OS = dict(rho=1900.,  c=1300., k=0.4)
# ==========================================================

L_U, T_U = 1e-9, 1e-12
E_U = T_U*L_U
M_U = E_U*T_U**2/L_U**2
def k_(v):   return v*T_U*L_U/E_U
def rho_(v): return v*L_U**3/M_U
def c_(v):   return v*M_U/E_U
def vol_(v): return v*L_U**3/E_U
def pv_(v):  return v*T_U*L_U**3/E_U
def t_(v):   return v/T_U

alpha_os = OS['k']/(OS['rho']*OS['c'])          # [m2/s]


def construire_ver(nom, R, f):
    Vp = 4.0/3.0*math.pi*R**3
    if MODE == 'N_FIXE':
        N  = N_CIBLE
        Lc = (N*Vp/f)**(1.0/3.0)
    else:
        Lc = LC_NM
        N  = int(round(f*Lc**3/Vp))
        if N < 1:
            N = 1
    gap = GAP_R*R

    if nom in mdb.models.keys():
        del mdb.models[nom]
    m = mdb.Model(name=nom)
    a = m.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)

    s = m.ConstrainedSketch(name='sk_cube', sheetSize=4*Lc)
    s.rectangle(point1=(0.0, 0.0), point2=(Lc, Lc))
    pC = m.Part(name='Cube', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    pC.BaseSolidExtrude(sketch=s, depth=Lc)

    s = m.ConstrainedSketch(name='sk_sph', sheetSize=8*R)
    s.ConstructionLine(point1=(0.0, -2*R), point2=(0.0, 2*R))
    s.ArcByCenterEnds(center=(0.0, 0.0), point1=(0.0, R),
                      point2=(0.0, -R), direction=CLOCKWISE)
    s.Line(point1=(0.0, R), point2=(0.0, -R))
    pS = m.Part(name='Sphere', dimensionality=THREE_D,
                type=DEFORMABLE_BODY)
    pS.BaseSolidRevolve(sketch=s, angle=360.0, flipRevolveDirection=OFF)

    # --- tirage aleatoire sans chevauchement
    random.seed(SEED)
    centres, essais = [], 0
    lo, hi = R + gap, Lc - R - gap
    while len(centres) < N:
        essais += 1
        if essais > 500000:
            raise Exception("%s : impossible de placer %d particules"
                            % (nom, N))
        c = [random.uniform(lo, hi), random.uniform(lo, hi),
             random.uniform(lo, hi)]
        ok = True
        for pc in centres:
            d = math.sqrt((c[0]-pc[0])**2 + (c[1]-pc[1])**2
                          + (c[2]-pc[2])**2)
            if d < 2*R + gap:
                ok = False
                break
        if ok:
            centres.append(c)
    f_reel = N*Vp/Lc**3

    # --- fusion cube + spheres
    insts = [a.Instance(name='Cube-1', part=pC, dependent=ON)]
    for i, c in enumerate(centres):
        nm = 'S-%d' % (i+1)
        insts.append(a.Instance(name=nm, part=pS, dependent=ON))
        a.translate(instanceList=(nm,), vector=tuple(c))
    a.InstanceFromBooleanMerge(name='VER', instances=tuple(insts),
                               keepIntersections=ON,
                               originalInstances=SUPPRESS,
                               domain=GEOMETRY)
    p = m.parts['VER']
    inst = a.instances['VER-1']

    cOr = p.cells.findAt(*[((c[0], c[1], c[2]),) for c in centres])
    iOr = set([cc.index for cc in cOr])
    cMat = None
    for cc in p.cells:
        if cc.index not in iOr:
            sq = p.cells[cc.index:cc.index+1]
            cMat = sq if cMat is None else cMat + sq
    p.Set(name='OR', cells=cOr)
    p.Set(name='MATRICE', cells=cMat)
    p.Set(name='ALL', cells=p.cells)

    # --- materiaux
    S_vol = 3.0*Q_ABS*F_LAS/(4.0*R*L_U)      # J/m3 absorbes
    S0 = S_vol/(1.0645*TAU)

    au = m.Material(name='GOLD_TTM')
    au.Density(table=((rho_(AU['rho']),),))
    au.UserMaterial(type=THERMAL, thermalConstants=(
        vol_(AU['gam']), pv_(AU['G']), c_(AU['c']), k_(AU['k']),
        pv_(S0), t_(T0_PIC), t_(TAU), rho_(AU['rho']), 50.0))
    au.Depvar(n=3)

    bo = m.Material(name='BONE')
    bo.Density(table=((rho_(OS['rho']),),))
    bo.Conductivity(table=((k_(OS['k']),),))
    bo.SpecificHeat(table=((c_(OS['c']),),))

    m.HomogeneousSolidSection(name='Sec_Or', material='GOLD_TTM')
    m.HomogeneousSolidSection(name='Sec_Os', material='BONE')
    p.SectionAssignment(region=p.sets['OR'], sectionName='Sec_Or')
    p.SectionAssignment(region=p.sets['MATRICE'], sectionName='Sec_Os')

    # --- maillage (tailles relatives -> comparables entre cas)
    p.setMeshControls(regions=p.cells, elemShape=TET, technique=FREE)
    p.setElementType(regions=(p.cells,), elemTypes=(
        mesh.ElemType(elemCode=DC3D10, elemLibrary=STANDARD),))
    p.seedPart(size=Lc/20.0, deviationFactor=0.1, minSizeFactor=0.1)
    p.generateMesh()
    a.regenerate()
    nel = len(p.elements)

    m.Temperature(name='T0', createStepName='Initial',
                  region=inst.sets['ALL'], distributionType=UNIFORM,
                  crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
                  magnitudes=(T_INI,))

    # --- steps : TTM (50 ps) puis diffusion sur ~3 Lc^2/alpha
    t_diff = 3.0*(Lc*L_U)**2/alpha_os
    m.HeatTransferStep(name='TTM', previous='Initial', response=TRANSIENT,
                       timePeriod=t_(50e-12), maxNumInc=1000000,
                       initialInc=t_(1e-15), minInc=t_(1e-19),
                       maxInc=t_(TAU/5.0), deltmx=20.0)
    m.HeatTransferStep(name='DIFFUSION', previous='TTM',
                       response=TRANSIENT, timePeriod=t_(t_diff),
                       maxNumInc=1000000, initialInc=t_(1e-12),
                       minInc=t_(1e-18), maxInc=t_(t_diff/50.0),
                       deltmx=2.0)

    vars_ = ('NT', 'HFL', 'SDV')
    if 'F-Output-1' in m.fieldOutputRequests.keys():
        m.fieldOutputRequests['F-Output-1'].setValues(variables=vars_,
                                                      frequency=10)
    else:
        m.FieldOutputRequest(name='F-Output-1', createStepName='TTM',
                             variables=vars_, frequency=10)

    if nom in mdb.jobs.keys():
        del mdb.jobs[nom]
    mdb.Job(name=nom, model=nom, userSubroutine=FORTRAN,
            numCpus=NCPU, description='VER TTM R=%g f=%g' % (R, f))

    return dict(N=N, Lc=Lc, f=f_reel, nel=nel, dT=S_vol/(AU['rho']*AU['c']),
                t_diff=t_diff)


# ======================= BOUCLE =======================
fp = open('etude_param.csv', 'w')
fp.write('job;R_nm;f_vise;f_reel;N;Lc_nm;n_elements;dT_or_K;t_diff_s\n')
noms = []
for R in RAYONS:
    for f in FRACTIONS:
        nom = 'VER_R%g_f%g' % (R, f*100)
        nom = nom.replace('.', 'p')
        info = construire_ver(nom, R, f)
        noms.append(nom)
        fp.write('%s;%g;%g;%.4f;%d;%.1f;%d;%.3g;%.3g\n' % (
            nom, R, f, info['f'], info['N'], info['Lc'], info['nel'],
            info['dT'], info['t_diff']))
        print("%s : N=%d  Lc=%.1f nm  %d elements" % (
            nom, info['N'], info['Lc'], info['nel']))
fp.close()

if LANCER:
    for nom in noms:
        print("Calcul de %s ..." % nom)
        mdb.jobs[nom].submit(consistencyChecking=OFF)
        mdb.jobs[nom].waitForCompletion()

print("Termine : %d modeles. Resume dans etude_param.csv" % len(noms))
