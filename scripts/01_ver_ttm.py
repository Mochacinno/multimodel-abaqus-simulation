# -*- coding: utf-8 -*-
# =====================================================================
#  01 - VER micro : cube d'os + N particules d'or, TTM via UMATHT
#  A lancer dans Abaqus/CAE : File > Run Script
#  Geometrie en um ; unites internes : um, ps, energie 1e-18 J
# =====================================================================
from abaqus import *
from abaqusConstants import *
import mesh, random, math

# ======================= PARAMETRES =======================
NOM     = 'VER_TTM'
Lc      = 10.0      # cote du VER [um]
R       = 0.5       # rayon des particules [um]
f_vis   = 0.02      # fraction volumique visee
gap     = 0.3       # distance mini entre surfaces / aux faces [um]
seed    = 42
FORTRAN = r'C:\chemin\vers\umatht_ttm.for'     # <-- a adapter

T_ini   = 310.0     # [K]
# Laser (SI) - une impulsion
F_las   = 10.0      # fluence locale [J/m2]  (10 J/m2 = 1 mJ/cm2)
Q_abs   = 0.05      # efficacite d'absorption de la particule (a ajuster)
tau     = 100e-15   # largeur a mi-hauteur [s]
t0      = 500e-15   # instant du pic [s]

# Or / os (SI)
AU  = dict(rho=19300., c=129., k=317., gam=66., G=2.2e16)
OS  = dict(rho=1900.,  c=1300., k=0.4)
# ==========================================================

# ---------- Systeme d'unites (k et W/m/K gardent la meme valeur) ----
L_U, T_U = 1e-6, 1e-12
E_U = T_U*L_U
M_U = E_U*T_U**2/L_U**2
def k_(v):   return v*T_U*L_U/E_U          # W/m/K
def rho_(v): return v*L_U**3/M_U           # kg/m3
def c_(v):   return v*M_U/E_U              # J/kg/K
def vol_(v): return v*L_U**3/E_U           # J/m3/K, J/m3/K2
def pv_(v):  return v*T_U*L_U**3/E_U       # W/m3, W/m3/K
def t_(v):   return v/T_U                  # s

# ---------- Modele ----------
if NOM in mdb.models.keys():
    del mdb.models[NOM]
m = mdb.Model(name=NOM)
a = m.rootAssembly
a.DatumCsysByDefault(CARTESIAN)

# ---------- Parts ----------
s = m.ConstrainedSketch(name='sk_cube', sheetSize=4*Lc)
s.rectangle(point1=(0.0, 0.0), point2=(Lc, Lc))
pC = m.Part(name='Cube', dimensionality=THREE_D, type=DEFORMABLE_BODY)
pC.BaseSolidExtrude(sketch=s, depth=Lc)

s = m.ConstrainedSketch(name='sk_sph', sheetSize=8*R)
s.ConstructionLine(point1=(0.0, -2*R), point2=(0.0, 2*R))
s.ArcByCenterEnds(center=(0.0, 0.0), point1=(0.0, R), point2=(0.0, -R),
                  direction=CLOCKWISE)
s.Line(point1=(0.0, R), point2=(0.0, -R))
pS = m.Part(name='Sphere', dimensionality=THREE_D, type=DEFORMABLE_BODY)
pS.BaseSolidRevolve(sketch=s, angle=360.0, flipRevolveDirection=OFF)

# ---------- Tirage aleatoire (RSA) ----------
Vp = 4.0/3.0*math.pi*R**3
N  = max(1, int(round(f_vis*Lc**3/Vp)))
random.seed(seed)
centres, essais = [], 0
lo, hi = R + gap, Lc - R - gap
while len(centres) < N:
    essais += 1
    if essais > 200000:
        raise Exception("Impossible de placer %d particules" % N)
    c = [random.uniform(lo, hi), random.uniform(lo, hi),
         random.uniform(lo, hi)]
    ok = True
    for pc in centres:
        d = math.sqrt((c[0]-pc[0])**2 + (c[1]-pc[1])**2 + (c[2]-pc[2])**2)
        if d < 2*R + gap:
            ok = False
            break
    if ok:
        centres.append(c)
f_reel = N*Vp/Lc**3

# ---------- Assemblage + fusion (interfaces conformes, contact parfait)
insts = [a.Instance(name='Cube-1', part=pC, dependent=ON)]
for i, c in enumerate(centres):
    nm = 'S-%d' % (i+1)
    insts.append(a.Instance(name=nm, part=pS, dependent=ON))
    a.translate(instanceList=(nm,), vector=tuple(c))
a.InstanceFromBooleanMerge(name='VER', instances=tuple(insts),
                           keepIntersections=ON,
                           originalInstances=SUPPRESS, domain=GEOMETRY)
p    = m.parts['VER']
inst = a.instances['VER-1']

# ---------- Sets de cellules ----------
cOr  = p.cells.findAt(*[((c[0], c[1], c[2]),) for c in centres])
iOr  = set([cc.index for cc in cOr])
cMat = None
for cc in p.cells:
    if cc.index not in iOr:
        sq = p.cells[cc.index:cc.index+1]
        cMat = sq if cMat is None else cMat + sq
p.Set(name='OR', cells=cOr)
p.Set(name='MATRICE', cells=cMat)
p.Set(name='ALL', cells=p.cells)

# ---------- Sets des faces du cube (pour l'homogeneisation) ----------
tol = 1e-3*Lc
def faces_plan(axe, val):
    b = dict(xMin=-tol, xMax=Lc+tol, yMin=-tol, yMax=Lc+tol,
             zMin=-tol, zMax=Lc+tol)
    b[axe+'Min'], b[axe+'Max'] = val-tol, val+tol
    return p.faces.getByBoundingBox(**b)
for ax in ('x', 'y', 'z'):
    p.Set(name=ax.upper()+'0', faces=faces_plan(ax, 0.0))
    p.Set(name=ax.upper()+'1', faces=faces_plan(ax, Lc))

# ---------- Materiaux ----------
S_vol = 3.0*Q_abs*F_las/(4.0*R*L_U)       # energie absorbee [J/m3]
S0    = S_vol/(1.0645*tau)                # puissance crete [W/m3]

au = m.Material(name='GOLD_TTM')
au.Density(table=((rho_(AU['rho']),),))
au.UserMaterial(type=THERMAL, thermalConstants=(
    vol_(AU['gam']), pv_(AU['G']), c_(AU['c']), k_(AU['k']),
    pv_(S0), t_(t0), t_(tau), rho_(AU['rho']), 50.0))
au.Depvar(n=3)

bo = m.Material(name='BONE')
bo.Density(table=((rho_(OS['rho']),),))
bo.Conductivity(table=((k_(OS['k']),),))
bo.SpecificHeat(table=((c_(OS['c']),),))

m.HomogeneousSolidSection(name='Sec_Or', material='GOLD_TTM')
m.HomogeneousSolidSection(name='Sec_Os', material='BONE')
p.SectionAssignment(region=p.sets['OR'], sectionName='Sec_Or')
p.SectionAssignment(region=p.sets['MATRICE'], sectionName='Sec_Os')

# ---------- Maillage DC3D10 ----------
p.setMeshControls(regions=p.cells, elemShape=TET, technique=FREE)
p.setElementType(regions=(p.cells,), elemTypes=(
    mesh.ElemType(elemCode=DC3D10, elemLibrary=STANDARD),))
p.seedPart(size=Lc/20.0, deviationFactor=0.1, minSizeFactor=0.1)
p.generateMesh()
a.regenerate()

# ---------- Temperature initiale ----------
m.Temperature(name='T0', createStepName='Initial', region=inst.sets['ALL'],
              distributionType=UNIFORM,
              crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
              magnitudes=(T_ini,))
# Faces exterieures adiabatiques (defaut) = symetrie : les VER voisins
# chauffent de la meme facon sous un eclairement uniforme.

# ---------- Steps ----------
m.HeatTransferStep(name='TTM', previous='Initial', response=TRANSIENT,
                   timePeriod=t_(50e-12), maxNumInc=1000000,
                   initialInc=t_(1e-15), minInc=t_(1e-19),
                   maxInc=t_(tau/5.0), deltmx=20.0)
m.HeatTransferStep(name='DIFFUSION', previous='TTM', response=TRANSIENT,
                   timePeriod=t_(10e-6), maxNumInc=1000000,
                   initialInc=t_(1e-12), minInc=t_(1e-18),
                   maxInc=t_(1e-7), deltmx=2.0)

vars_ = ('NT', 'HFL', 'SDV')
if 'F-Output-1' in m.fieldOutputRequests.keys():
    m.fieldOutputRequests['F-Output-1'].setValues(variables=vars_,
                                                  frequency=5)
else:
    m.FieldOutputRequest(name='F-Output-1', createStepName='TTM',
                         variables=vars_, frequency=5)

# ---------- Job ----------
if NOM in mdb.jobs.keys():
    del mdb.jobs[NOM]
mdb.Job(name=NOM, model=NOM, userSubroutine=FORTRAN,
        description='VER TTM or/os')

# ---------- Parametres pour les scripts suivants ----------
fp = open('ver_params.txt', 'w')
fp.write('%g %g %d %g\n' % (Lc, R*L_U, N, f_reel))
fp.close()

print("VER cree : N = %d particules, f = %.4f" % (N, f_reel))
print("Energie absorbee par impulsion = %.3e J/m3 -> dT_or ~ %.2f K"
      % (S_vol, S_vol/(AU['rho']*AU['c'])))
