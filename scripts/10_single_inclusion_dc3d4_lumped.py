# -*- coding: utf-8 -*-
# =====================================================================
#  10 - Single-Inclusion RVE Study with Linear Lumped-Capacitance Elements (DC3D4):
#       Direct comparison against DC3D10 consistent-capacitance baseline (07)
#       at uniform seed size (Lc / REF_DIV):
#         1) TTM (with electron diffusion) vs. Fourier
#         2) Perfect interface vs. Kapitza thermal resistance
#         3) Optional mesh convergence sweep (RUN_MESH_SWEEP = True)
#
#  Run in Abaqus/CAE: File > Run Script
#  Or: abaqus cae noGUI=10_single_inclusion_dc3d4_lumped.py
# =====================================================================
from __future__ import print_function
from abaqus import *
from abaqusConstants import *
import mesh
import math
import os

# ======================= PARAMETERS =======================
R_NM           = 25.0        # inclusion radius [nm]
F_VOL          = 0.05        # inclusion volume fraction
MESH_DIVS      = [10, 16, 24]  # optional DC3D4 mesh convergence divisions
REF_DIV        = 10          # uniform seed division matching 07 baseline (Lc / div)
RUN_MESH_SWEEP = False       # True: also build LIN_MESH_D10/D16/D24

NCPU           = 1
LANCER         = False       # True: submit all jobs sequentially
WRITE_INP      = True        # True: write .inp files into RESULTS_DIR
# Adapt path to your local/cluster copy of umatht_ttm_ediff.for:
FORTRAN        = r'H:\PRI\multimodel-abaqus-simulation\scripts\umatht_ttm_ediff.for'

T_INI          = 310.0       # initial temperature [K]
F_LAS          = 10.0        # local fluence [J/m2]
Q_ABS          = 1.0         # absorption efficiency
TAU            = 100e-15     # laser pulse FWHM [s]
T0_PIC         = 500e-15     # laser pulse peak time [s]
G_KAPITZA      = 1.0e8       # Kapitza interfacial conductance [W/m2/K]

AU = dict(rho=19300., c=129., k_tot=317., k_l=2.0, k_e0=315.0, gam=66., G=2.2e16)
OS = dict(rho=1900.,  c=1300., k=0.4)

RESULTS_DIR    = 'results_dc3d4'
# ==========================================================

# Internal units: nm, ps, energy 1e-21 J (zJ), mass 1e-27 kg
L_U, T_U = 1e-9, 1e-12
E_U = T_U * L_U
M_U = E_U * T_U**2 / L_U**2
def k_(v):   return v * T_U * L_U / E_U
def rho_(v): return v * L_U**3 / M_U
def c_(v):   return v * M_U / E_U
def vol_(v): return v * L_U**3 / E_U
def pv_(v):  return v * T_U * L_U**3 / E_U
def t_(v):   return v / T_U
def gk_(v):  return v * T_U * L_U**2 / E_U  # W/m2/K -> internal

alpha_os = OS['k'] / (OS['rho'] * OS['c'])
Vp = 4.0 / 3.0 * math.pi * R_NM**3
Lc = (Vp / F_VOL)**(1.0 / 3.0)
print('Lc = %.4f nm (R = %.2f nm, f_vol = %.4f)' % (Lc, R_NM, F_VOL))

if not os.path.exists(RESULTS_DIR):
    os.makedirs(RESULTS_DIR)


def build_dc3d4_uniform_model(nom, div, use_ttm=True, use_kapitza=False):
    if nom in mdb.models.keys():
        del mdb.models[nom]
    m = mdb.Model(name=nom)
    a = m.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)

    center = (Lc / 2.0, Lc / 2.0, Lc / 2.0)

    # --- Cube part
    s_c = m.ConstrainedSketch(name='sk_cube', sheetSize=4.0 * Lc)
    s_c.rectangle(point1=(0.0, 0.0), point2=(Lc, Lc))
    pC = m.Part(name='Cube', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    pC.BaseSolidExtrude(sketch=s_c, depth=Lc)

    # --- Sphere part
    s_s = m.ConstrainedSketch(name='sk_sph', sheetSize=8.0 * R_NM)
    s_s.ConstructionLine(point1=(0.0, -2.0 * R_NM), point2=(0.0, 2.0 * R_NM))
    s_s.ArcByCenterEnds(center=(0.0, 0.0), point1=(0.0, R_NM),
                        point2=(0.0, -R_NM), direction=CLOCKWISE)
    s_s.Line(point1=(0.0, R_NM), point2=(0.0, -R_NM))
    pS = m.Part(name='Sphere', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    pS.BaseSolidRevolve(sketch=s_s, angle=360.0, flipRevolveDirection=OFF)

    # --- Materials
    S_vol = 3.0 * Q_ABS * F_LAS / (4.0 * R_NM * L_U)
    S0 = S_vol / (1.0645 * TAU)

    if use_ttm:
        au = m.Material(name='GOLD_TTM')
        au.Density(table=((rho_(AU['rho']),),))
        au.UserMaterial(type=THERMAL, thermalConstants=(
            vol_(AU['gam']), pv_(AU['G']), c_(AU['c']), k_(AU['k_l']),
            pv_(S0), t_(T0_PIC), t_(TAU), rho_(AU['rho']), 50.0,
            k_(AU['k_e0'])))
        au.Depvar(n=4)
        au_mat_name = 'GOLD_TTM'
    else:
        au = m.Material(name='GOLD_FOURIER')
        au.Density(table=((rho_(AU['rho']),),))
        au.Conductivity(table=((k_(AU['k_tot']),),))
        au.SpecificHeat(table=((c_(AU['c']),),))
        au_mat_name = 'GOLD_FOURIER'

    bo = m.Material(name='BONE')
    bo.Density(table=((rho_(OS['rho']),),))
    bo.Conductivity(table=((k_(OS['k']),),))
    bo.SpecificHeat(table=((c_(OS['c']),),))

    m.HomogeneousSolidSection(name='Sec_Or', material=au_mat_name)
    m.HomogeneousSolidSection(name='Sec_Os', material='BONE')

    seed_size = Lc / float(div)

    if not use_kapitza:
        # Conforming mesh via BooleanMerge
        instC = a.Instance(name='Cube-1', part=pC, dependent=ON)
        instS = a.Instance(name='Sphere-1', part=pS, dependent=ON)
        a.translate(instanceList=('Sphere-1',), vector=center)
        a.InstanceFromBooleanMerge(
            name='VER', instances=(instC, instS),
            keepIntersections=ON, originalInstances=SUPPRESS, domain=GEOMETRY)
        p = m.parts['VER']
        inst = a.instances['VER-1']

        cOr = p.cells.findAt((center,))
        iOr = set([cc.index for cc in cOr])
        cMat = None
        for cc in p.cells:
            if cc.index not in iOr:
                sq = p.cells[cc.index:cc.index + 1]
                cMat = sq if cMat is None else cMat + sq
        p.Set(name='OR', cells=cOr)
        p.Set(name='MATRICE', cells=cMat)
        p.Set(name='ALL', cells=p.cells)

        p.SectionAssignment(region=p.sets['OR'], sectionName='Sec_Or')
        p.SectionAssignment(region=p.sets['MATRICE'], sectionName='Sec_Os')

        # Linear lumped-capacitance tetrahedra: DC3D4
        p.setMeshControls(regions=p.cells, elemShape=TET, technique=FREE)
        p.setElementType(regions=(p.cells,), elemTypes=(
            mesh.ElemType(elemCode=DC3D4, elemLibrary=STANDARD),))
        p.seedPart(size=seed_size, deviationFactor=0.1, minSizeFactor=0.1)
        p.generateMesh()
        a.regenerate()

        nel = len(p.elements)
        nnod = len(p.nodes)
        all_set = inst.sets['ALL']
        or_set = inst.sets['OR']
        x0_faces = inst.faces.getByBoundingBox(xMin=-1e-3, xMax=1e-3)
        x1_faces = inst.faces.getByBoundingBox(xMin=Lc - 1e-3, xMax=Lc + 1e-3)
        a.Set(name='X0', faces=x0_faces)
        a.Set(name='X1', faces=x1_faces)
    else:
        # Separate instances for Kapitza thermal contact
        instC_tmp = a.Instance(name='Cube-tmp', part=pC, dependent=ON)
        instS_tmp = a.Instance(name='Sph-tmp', part=pS, dependent=ON)
        a.translate(instanceList=('Sph-tmp',), vector=center)
        a.InstanceFromBooleanCut(
            name='Matrix', instanceToBeCut=instC_tmp,
            cuttingInstances=(instS_tmp,), originalInstances=SUPPRESS)
        pM = m.parts['Matrix']
        pM.Set(name='MATRICE', cells=pM.cells)
        pM.SectionAssignment(region=pM.sets['MATRICE'], sectionName='Sec_Os')

        pS.Set(name='OR', cells=pS.cells)
        pS.SectionAssignment(region=pS.sets['OR'], sectionName='Sec_Or')

        for pp in (pM, pS):
            pp.setMeshControls(regions=pp.cells, elemShape=TET, technique=FREE)
            pp.setElementType(regions=(pp.cells,), elemTypes=(
                mesh.ElemType(elemCode=DC3D4, elemLibrary=STANDARD),))
            pp.seedPart(size=seed_size, deviationFactor=0.1, minSizeFactor=0.1)
            pp.generateMesh()

        instM = a.instances['Matrix-1']
        instS = a.Instance(name='Inclusion-1', part=pS, dependent=ON)
        a.translate(instanceList=('Inclusion-1',), vector=center)
        a.regenerate()

        nel = len(pM.elements) + len(pS.elements)
        nnod = len(pM.nodes) + len(pS.nodes)
        a.Set(name='ALL', cells=instM.cells[:] + instS.cells[:])
        all_set = a.sets['ALL']
        or_set = instS.sets['OR']

        # Kapitza contact surfaces
        sph_faces_m = instM.faces.getByBoundingSphere(center=center, radius=R_NM + 0.5)
        sph_faces_s = instS.faces[:]
        a.Surface(name='Surf_Mat_Int', side1Faces=sph_faces_m)
        a.Surface(name='Surf_Inc_Int', side1Faces=sph_faces_s)

        cp = m.ContactProperty('Kapitza_Prop')
        cp.ThermalConductance(
            definition=TABULAR,
            clearanceDependency=ON,
            clearanceDepTable=((gk_(G_KAPITZA), 0.0), (gk_(G_KAPITZA), 0.5), (0.0, 1.0)))
        m.SurfaceToSurfaceContactStd(
            name='Kapitza_Int', createStepName='Initial',
            master=a.surfaces['Surf_Mat_Int'],
            slave=a.surfaces['Surf_Inc_Int'],
            sliding=SMALL, interactionProperty='Kapitza_Prop',
            adjustMethod=NONE, enforcement=SURFACE_TO_SURFACE,
            thickness=OFF)

        x0_faces = instM.faces.getByBoundingBox(xMin=-1e-3, xMax=1e-3)
        x1_faces = instM.faces.getByBoundingBox(xMin=Lc - 1e-3, xMax=Lc + 1e-3)
        a.Set(name='X0', faces=x0_faces)
        a.Set(name='X1', faces=x1_faces)

    # --- Initial temperature
    m.Temperature(name='T0', createStepName='Initial',
                  region=all_set, distributionType=UNIFORM,
                  crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
                  magnitudes=(T_INI,))

    # --- Steps: TTM (50 ps), DIFFUSION (resolved over R -> Lc/2), and steady-state HOMOG_X
    d_diff = max(Lc / 2.0 - R_NM, 0.25 * Lc)
    t_diff = 3.0 * (d_diff * L_U)**2 / alpha_os
    m.HeatTransferStep(name='TTM', previous='Initial', response=TRANSIENT,
                       timePeriod=t_(50e-12), maxNumInc=1000000,
                       initialInc=t_(1e-15), minInc=t_(1e-19),
                       maxInc=t_(TAU / 5.0), deltmx=20.0)
    m.HeatTransferStep(name='DIFFUSION', previous='TTM', response=TRANSIENT,
                       timePeriod=t_(t_diff), maxNumInc=1000000,
                       initialInc=t_(1e-12), minInc=t_(1e-18),
                       maxInc=t_(t_diff / 40.0), deltmx=2.0)
    m.HeatTransferStep(name='HOMOG_X', previous='DIFFUSION',
                       response=STEADY_STATE, timePeriod=1.0,
                       maxNumInc=10, initialInc=1.0,
                       minInc=1e-5, maxInc=1.0)

    # --- Gaussian BodyHeatFlux for non-TTM (Fourier) cases
    # n_pts = 61 over 1.5 ps -> 25 fs spacing; index 20 hits t0 = 500 fs exactly
    if not use_ttm:
        amp_data = []
        n_pts = 61
        t_max_pulse = 1.5e-12
        for i in range(n_pts):
            t_s = i * t_max_pulse / (n_pts - 1)
            arg = 4.0 * math.log(2.0) * ((t_s - T0_PIC) / TAU)**2
            val = math.exp(-arg) if arg < 200.0 else 0.0
            amp_data.append((t_(t_s), val))
        amp_data.append((t_(50e-12), 0.0))
        m.TabularAmplitude(name='Laser_Pulse', timeSpan=STEP,
                           smooth=SOLVER_DEFAULT, data=tuple(amp_data))
        m.BodyHeatFlux(name='Laser_Fourier', createStepName='TTM',
                       region=or_set, magnitude=pv_(S0),
                       amplitude='Laser_Pulse')
        m.loads['Laser_Fourier'].deactivate('DIFFUSION')

    # --- Steady-state BCs for k_eff in HOMOG_X
    m.TemperatureBC(name='BC_X0', createStepName='HOMOG_X',
                    region=a.sets['X0'], fixed=OFF,
                    distributionType=UNIFORM, fieldName='',
                    magnitude=T_INI)
    m.TemperatureBC(name='BC_X1', createStepName='HOMOG_X',
                    region=a.sets['X1'], fixed=OFF,
                    distributionType=UNIFORM, fieldName='',
                    magnitude=T_INI + 1.0)

    # --- Field outputs: 0.5 ps intervals in TTM (100 intervals), every 2nd adaptive inc in DIFFUSION
    vars_ = ('NT', 'HFL', 'RFL', 'SDV') if use_ttm else ('NT', 'HFL', 'RFL')
    if 'F-Output-1' in m.fieldOutputRequests.keys():
        m.fieldOutputRequests['F-Output-1'].setValues(
            variables=vars_, numIntervals=100)
    else:
        m.FieldOutputRequest(name='F-Output-1', createStepName='TTM',
                             variables=vars_, numIntervals=100)
    m.fieldOutputRequests['F-Output-1'].setValuesInStep(
        stepName='DIFFUSION', frequency=2)
    m.fieldOutputRequests['F-Output-1'].setValuesInStep(
        stepName='HOMOG_X', frequency=1)

    # --- Job
    if nom in mdb.jobs.keys():
        del mdb.jobs[nom]
    sub_file = FORTRAN if use_ttm else ''
    mdb.Job(name=nom, model=nom, userSubroutine=sub_file,
            numCpus=NCPU, description='DC3D4 Uniform Lumped %s' % nom)
    if WRITE_INP:
        mdb.jobs[nom].writeInput(consistencyChecking=OFF)

    return dict(nel=nel, nnod=nnod, h_int=seed_size, Lc=Lc, t_diff=t_diff)


# ======================= RUN MATRIX =======================
cases = []
if RUN_MESH_SWEEP:
    for div in MESH_DIVS:
        cases.append(('LIN_MESH_D%d' % div, div, True, False))

cases.extend([
    ('LIN_TTM_PERF',  REF_DIV, True,  False),
    ('LIN_FOUR_PERF', REF_DIV, False, False),
    ('LIN_TTM_KAP',   REF_DIV, True,  True),
    ('LIN_FOUR_KAP',  REF_DIV, False, True),
])

orig_dir = os.getcwd()
abs_results_dir = os.path.abspath(RESULTS_DIR)
summary_path = os.path.join(abs_results_dir, 'study_summary.csv')
fp = open(summary_path, 'w')
fp.write('job;elem_type;mesh_strategy;div;h_int_nm;use_ttm;use_kapitza;R_nm;f_vol;Lc_nm;n_elements;n_nodes;t_diff_s\n')

try:
    os.chdir(abs_results_dir)
    for nom, div, use_ttm, use_kap in cases:
        info = build_dc3d4_uniform_model(nom, div, use_ttm, use_kap)
        fp.write('%s;DC3D4;uniform;%d;%.4f;%d;%d;%.2f;%.4f;%.2f;%d;%d;%.3e\n' % (
            nom, div, info['h_int'], int(use_ttm), int(use_kap), R_NM, F_VOL,
            info['Lc'], info['nel'], info['nnod'], info['t_diff']))
        print('%s : %d DC3D4 elements, %d nodes, h=%.2f nm, Lc=%.2f nm' % (
            nom, info['nel'], info['nnod'], info['h_int'], info['Lc']))
        if LANCER:
            mdb.jobs[nom].submit(consistencyChecking=OFF)
            mdb.jobs[nom].waitForCompletion()
finally:
    fp.close()
    os.chdir(orig_dir)

print('Done: %d DC3D4 uniform models built. Summary in %s/study_summary.csv' % (
    len(cases), RESULTS_DIR))
