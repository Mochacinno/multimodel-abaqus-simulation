# -*- coding: utf-8 -*-
# =====================================================================
#  04 - Modele macro : cube d'os charge homogeneise (1 cm)
#  Materiau homogene (k_eff, rho_eff, c_eff) + source laser volumique
#  q = mu_abs * I0 * exp(-2 r^2/w^2) * exp(-mu_tot * z)
#  A lancer dans Abaqus/CAE (dossier contenant ver_params.txt, keff.txt)
#  Unites : mm, s, tonne, mJ, mW, K
# =====================================================================
from abaqus import *
from abaqusConstants import *
import mesh, os

# ======================= PARAMETRES =======================
NOM    = 'MACRO'
Lm     = 10.0       # cote du cube [mm]
h_mesh = 0.2        # taille d'element [mm]
w      = 2.0        # rayon du faisceau (1/e^2) [mm]
F_las  = 10.0       # fluence par impulsion [J/m2] (meme que le VER)
f_rep  = 1000.0     # cadence [Hz] -> I0 = F*f_rep
Q_abs  = 0.05       # efficacite d'absorption (meme que le VER)
mu_os  = 300.0      # attenuation propre de l'os [1/m] (a ajuster)
t_on   = 60.0       # duree d'irradiation [s]
t_off  = 120.0      # refroidissement [s]
h_conv = 10.0       # convection face eclairee [W/m2/K]
T_air  = 298.0
T_core = 310.0
# ==========================================================

# Donnees du VER
if os.path.exists('ver_params.txt'):
    Lc, R, N, f = [float(x) for x in open('ver_params.txt').read().split()]
else:
    R, f = 0.5e-6, 0.02
dk = 317.0 - 0.4
k_mg = 0.4*(317.0 + 0.8 + 2*f*dk)/(317.0 + 0.8 - f*dk)
k_eff = float(open('keff.txt').read()) if os.path.exists('keff.txt') \
        else k_mg
rho_eff = f*19300. + (1-f)*1900.
c_eff   = (f*19300.*129. + (1-f)*1900.*1300.)/rho_eff

mu_abs = 3.0*f*Q_abs/(4.0*R)       # [1/m]
mu_tot = mu_abs + mu_os
I0     = F_las*f_rep               # [W/m2] puissance moyenne
q0     = mu_abs*I0                 # [W/m3] en surface, au centre

# ---------- Unites mm / s / t / mJ ----------
L_U, T_U = 1e-3, 1.0
E_U = T_U*L_U
M_U = E_U*T_U**2/L_U**2
def k_(v):   return v*T_U*L_U/E_U
def rho_(v): return v*L_U**3/M_U
def c_(v):   return v*M_U/E_U
def pv_(v):  return v*T_U*L_U**3/E_U
def h_(v):   return v*T_U*L_U**2/E_U

# ---------- Modele et part ----------
if NOM in mdb.models.keys():
    del mdb.models[NOM]
m = mdb.Model(name=NOM)
a = m.rootAssembly
a.DatumCsysByDefault(CARTESIAN)

s = m.ConstrainedSketch(name='sk', sheetSize=4*Lm)
s.rectangle(point1=(0.0, 0.0), point2=(Lm, Lm))
p = m.Part(name='Os', dimensionality=THREE_D, type=DEFORMABLE_BODY)
p.BaseSolidExtrude(sketch=s, depth=Lm)       # z de 0 a Lm, laser en z=0

tol = 1e-3*Lm
p.Set(name='ALL', cells=p.cells)
p.Surface(name='Z0', side1Faces=p.faces.getByBoundingBox(
    -tol, -tol, -tol, Lm+tol, Lm+tol, tol))
p.Set(name='Z1', faces=p.faces.getByBoundingBox(
    -tol, -tol, Lm-tol, Lm+tol, Lm+tol, Lm+tol))

# ---------- Materiau homogeneise ----------
mat = m.Material(name='OS_CHARGE')
mat.Density(table=((rho_(rho_eff),),))
mat.Conductivity(table=((k_(k_eff),),))
mat.SpecificHeat(table=((c_(c_eff),),))
m.HomogeneousSolidSection(name='Sec', material='OS_CHARGE')
p.SectionAssignment(region=p.sets['ALL'], sectionName='Sec')

# ---------- Maillage DC3D8 ----------
p.setMeshControls(regions=p.cells, elemShape=HEX, technique=STRUCTURED)
p.setElementType(regions=(p.cells,), elemTypes=(
    mesh.ElemType(elemCode=DC3D8, elemLibrary=STANDARD),))
p.seedPart(size=h_mesh, deviationFactor=0.1, minSizeFactor=0.1)
p.generateMesh()
inst = a.Instance(name='Os-1', part=p, dependent=ON)

# ---------- Etat initial et CL ----------
m.Temperature(name='T0', createStepName='Initial', region=inst.sets['ALL'],
              distributionType=UNIFORM,
              crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
              magnitudes=(T_core,))
m.TemperatureBC(name='Coeur', createStepName='Initial',
                region=inst.sets['Z1'], magnitude=T_core)

# ---------- Steps ----------
m.HeatTransferStep(name='Chauffe', previous='Initial', response=TRANSIENT,
                   timePeriod=t_on, maxNumInc=100000, initialInc=0.01,
                   minInc=1e-6, maxInc=1.0, deltmx=2.0)
m.HeatTransferStep(name='Refroid', previous='Chauffe', response=TRANSIENT,
                   timePeriod=t_off, maxNumInc=100000, initialInc=0.01,
                   minInc=1e-6, maxInc=2.0, deltmx=2.0)

# ---------- Source laser (champ analytique, X Y Z en mm) ----------
c0 = Lm/2.0
expr = 'exp(-2.0*((X-%g)**2+(Y-%g)**2)/%g)*exp(-%g*Z)' % (
    c0, c0, w**2, mu_tot*L_U)
m.ExpressionField(name='Profil', localCsys=None, description='',
                  expression=expr)
m.BodyHeatFlux(name='Laser', createStepName='Chauffe',
               region=inst.sets['ALL'], magnitude=pv_(q0),
               distributionType=FIELD, field='Profil')
m.loads['Laser'].deactivate('Refroid')

m.FilmCondition(name='Conv', createStepName='Chauffe',
                surface=inst.surfaces['Z0'], definition=EMBEDDED_COEFF,
                filmCoeff=h_(h_conv), sinkTemperature=T_air)

# ---------- Sorties et job ----------
if 'F-Output-1' in m.fieldOutputRequests.keys():
    m.fieldOutputRequests['F-Output-1'].setValues(variables=('NT', 'HFL'))
else:
    m.FieldOutputRequest(name='F-Output-1', createStepName='Chauffe',
                         variables=('NT', 'HFL'))
if NOM in mdb.jobs.keys():
    del mdb.jobs[NOM]
mdb.Job(name=NOM, model=NOM, description='Macro os charge or')

print("k_eff = %.4f W/m/K, rho_eff = %.0f, c_eff = %.0f" %
      (k_eff, rho_eff, c_eff))
print("mu_abs = %.1f 1/m, I0 = %.3g W/m2, q0 = %.3g W/m3" %
      (mu_abs, I0, q0))
