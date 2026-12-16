# -*- coding: utf-8 -*-
# =====================================================================
#  11b - Single-Inclusion RVE Study with Linear Lumped-Capacitance Elements (DC3D4)
#        and MODERATE Local Mesh Refinement at the Au / Bone Interface:
#          - Isothermal gold core (Bi_p = 0.0079 << 1): coarse interior (H_AU_CORE_NM = 9.0)
#          - Matrix thermal boundary layer (Bi_m = 6.25 >> 1): concentric buffer shell
#            R_BUF_NM = R_NM + 10 nm with moderate interface seed (H_INT_NM = 4.5 nm)
#          - Far-field bone matrix: coarse seed (H_FAR_NM = Lc / 10)
#        Targets ~15k-22k elements (lower NDOF & faster CPU than DC3D10 while
#        preserving spherical volume and boundary-layer accuracy).
#
#  Run in Abaqus/CAE: File > Run Script
#  Or: abaqus cae noGUI=11b_single_inclusion_dc3d4_moderate_interface.py
# =====================================================================
from __future__ import print_function
from abaqus import *
from abaqusConstants import *
import mesh
import math
import os

# ======================= PARAMETERS =======================
R_NM                 = 25.0        # inclusion radius [nm]
F_VOL                = 0.05        # inclusion volume fraction
R_BUF_NM             = R_NM + 10.0 # concentric boundary-layer shell radius [nm]

H_INT_NM             = 4.5         # moderate seed on spherical Au/Bone interface [nm]
H_BL_NM              = 6.0         # seed on outer BL shell (r = R_BUF_NM) & radial BL edges [nm]
H_AU_CORE_NM         = 9.0         # coarse core seed inside isothermal Au (Bi_p << 1) [nm]

RUN_REFINEMENT_SWEEP = False       # True: also build MOD_H55_TTM_KAP (5.5 nm) & MOD_H35_TTM_KAP (3.5 nm)

NCPU                 = 1
LANCER               = False       # True: submit all jobs sequentially
WRITE_INP            = True        # True: write .inp files into RESULTS_DIR
# Adapt path to your local/cluster copy of umatht_ttm_ediff.for:
FORTRAN              = r'H:\PRI\multimodel-abaqus-simulation\scripts\umatht_ttm_ediff.for'

T_INI                = 310.0       # initial temperature [K]
F_LAS                = 10.0        # local fluence [J/m2]
Q_ABS                = 1.0         # absorption efficiency
TAU                  = 100e-15     # laser pulse FWHM [s]
T0_PIC               = 500e-15     # laser pulse peak time [s]
G_KAPITZA            = 1.0e8       # Kapitza interfacial conductance [W/m2/K]

AU = dict(rho=19300., c=129., k_tot=317., k_l=2.0, k_e0=315.0, gam=66., G=2.2e16)
OS = dict(rho=1900.,  c=1300., k=0.4)

RESULTS_DIR          = 'results_dc3d4_moderate'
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
H_FAR_NM = Lc / 10.0
print('Lc = %.4f nm, R = %.2f nm, R_buf = %.2f nm, h_int = %.2f nm, h_far = %.2f nm' % (
    Lc, R_NM, R_BUF_NM, H_INT_NM, H_FAR_NM))

if not os.path.exists(RESULTS_DIR):
    os.makedirs(RESULTS_DIR)


# ======================= GEOMETRY & MESH HELPERS =======================
def _dist(pt, center_pt):
    return math.sqrt(
        (pt[0] - center_pt[0])**2 +
        (pt[1] - center_pt[1])**2 +
        (pt[2] - center_pt[2])**2)


def _partition_octants(part, cx, cy, cz):
    """Split part by 3 orthogonal datum planes through (cx, cy, cz) so
    spherical interfaces have 12 clean arc edges for uniform edge seeding."""
    planes = (
        (YZPLANE, cx),
        (XZPLANE, cy),
        (XYPLANE, cz),
    )
    for ptype, offset in planes:
        dp = part.DatumPlaneByPrincipalPlane(principalPlane=ptype, offset=offset)
        datum = part.datums[dp.id]
        try:
            part.PartitionCellByDatumPlane(datumPlane=datum, cells=part.cells[:])
        except Exception:
            for c_idx in range(len(part.cells)):
                try:
                    part.PartitionCellByDatumPlane(
                        datumPlane=datum, cells=part.cells[c_idx:c_idx + 1])
                except Exception:
                    pass


def _make_sphere_part(model, name, radius):
    sk = model.ConstrainedSketch(name='sk_' + name, sheetSize=8.0 * radius)
    sk.ConstructionLine(point1=(0.0, -2.0 * radius), point2=(0.0, 2.0 * radius))
    sk.ArcByCenterEnds(center=(0.0, 0.0), point1=(0.0, radius),
                       point2=(0.0, -radius), direction=CLOCKWISE)
    sk.Line(point1=(0.0, radius), point2=(0.0, -radius))
    part = model.Part(name=name, dimensionality=THREE_D, type=DEFORMABLE_BODY)
    part.BaseSolidRevolve(sketch=sk, angle=360.0, flipRevolveDirection=OFF)
    return part


def _append_edge(edge_arr, part_edges, idx):
    sq = part_edges[idx:idx + 1]
    return sq if edge_arr is None else edge_arr + sq


def _seed_radial_regions(part, center_pt, h_int, h_bl, h_core=None, tol=0.5):
    """Classify and seed edges around center_pt:
       - Spherical arcs at r = R_NM        -> h_int (FIXED)
       - Spherical arcs at r = R_BUF_NM    -> h_bl  (FIXED)
       - Radial BL edges (R_NM -> R_BUF)   -> h_bl  (FIXED)
       - Optional internal Au core radials -> h_core (FREE)
    """
    e_int = None
    e_bl = None
    e_core = None

    for e in part.edges:
        r_mid = _dist(e.pointOn[0], center_pt)
        v_ids = e.getVertices()
        r_vs = [_dist(part.vertices[v].pointOn[0], center_pt) for v in v_ids]
        r_min = min(r_vs)
        r_max = max(r_vs)

        # Spherical arc lying on interface r = R_NM
        if abs(r_mid - R_NM) <= tol and abs(r_min - R_NM) <= tol and abs(r_max - R_NM) <= tol:
            e_int = _append_edge(e_int, part.edges, e.index)
        # Spherical arc lying on outer boundary-layer shell r = R_BUF_NM
        elif abs(r_mid - R_BUF_NM) <= tol and abs(r_min - R_BUF_NM) <= tol and abs(r_max - R_BUF_NM) <= tol:
            e_bl = _append_edge(e_bl, part.edges, e.index)
        # Radial segment spanning the boundary-layer annulus [R_NM, R_BUF_NM]
        elif (r_min >= R_NM - tol and r_max <= R_BUF_NM + tol
              and r_min <= R_NM + tol and r_max >= R_BUF_NM - tol):
            e_bl = _append_edge(e_bl, part.edges, e.index)
        # Internal radial edge inside isothermal gold sphere [0, R_NM]
        elif h_core is not None and r_max <= R_NM + tol and r_min < R_NM - tol:
            e_core = _append_edge(e_core, part.edges, e.index)

    if e_int is not None:
        part.seedEdgeBySize(edges=e_int, size=h_int,
                            deviationFactor=0.05, constraint=FIXED)
    if e_bl is not None:
        part.seedEdgeBySize(edges=e_bl, size=h_bl,
                            deviationFactor=0.08, constraint=FIXED)
    if e_core is not None:
        part.seedEdgeBySize(edges=e_core, size=h_core,
                            deviationFactor=0.1, constraint=FREE)


def _faces_at_radius(faces, center_pt, target_r, tol=0.5):
    """Select only spherical faces whose interior point lies at target_r,
    excluding internal planar octant partition faces."""
    sel = None
    for f in faces:
        if abs(_dist(f.pointOn[0], center_pt) - target_r) <= tol:
            sq = faces[f.index:f.index + 1]
            sel = sq if sel is None else sel + sq
    return sel


# ======================= MODEL BUILDER =======================
def build_dc3d4_moderate_model(nom, h_int, h_bl=H_BL_NM, use_ttm=True, use_kapitza=False):
    if nom in mdb.models.keys():
        del mdb.models[nom]
    m = mdb.Model(name=nom)
    a = m.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)

    cx = cy = cz = Lc / 2.0
    center = (cx, cy, cz)

    # --- Base parts: Cube, Au sphere (R_NM), and BL buffer sphere (R_BUF_NM)
    s_c = m.ConstrainedSketch(name='sk_cube', sheetSize=4.0 * Lc)
    s_c.rectangle(point1=(0.0, 0.0), point2=(Lc, Lc))
    pC = m.Part(name='Cube', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    pC.BaseSolidExtrude(sketch=s_c, depth=Lc)

    pS_au = _make_sphere_part(m, 'Sphere_Au', R_NM)
    pS_buf = _make_sphere_part(m, 'Sphere_Buf', R_BUF_NM)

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

    if not use_kapitza:
        # Conforming mesh via BooleanMerge of Cube + Sphere_Buf + Sphere_Au
        instC = a.Instance(name='Cube-1', part=pC, dependent=ON)
        instB = a.Instance(name='Buf-1', part=pS_buf, dependent=ON)
        instS = a.Instance(name='Sph-1', part=pS_au, dependent=ON)
        a.translate(instanceList=('Buf-1', 'Sph-1'), vector=center)
        a.InstanceFromBooleanMerge(
            name='VER', instances=(instC, instB, instS),
            keepIntersections=ON, originalInstances=SUPPRESS, domain=GEOMETRY)
        p = m.parts['VER']
        inst = a.instances['VER-1']

        _partition_octants(p, cx, cy, cz)

        cOr = None
        cMat = None
        cBL = None
        for cc in p.cells:
            r_cell = _dist(cc.pointOn[0], center)
            sq = p.cells[cc.index:cc.index + 1]
            if r_cell < R_NM:
                cOr = sq if cOr is None else cOr + sq
            else:
                cMat = sq if cMat is None else cMat + sq
                if r_cell < R_BUF_NM:
                    cBL = sq if cBL is None else cBL + sq

        p.Set(name='OR', cells=cOr)
        p.Set(name='MATRICE', cells=cMat)
        if cBL is not None:
            p.Set(name='BL_MAT', cells=cBL)
        p.Set(name='ALL', cells=p.cells)

        p.SectionAssignment(region=p.sets['OR'], sectionName='Sec_Or')
        p.SectionAssignment(region=p.sets['MATRICE'], sectionName='Sec_Os')

        p.setMeshControls(regions=p.cells, elemShape=TET, technique=FREE)
        p.setElementType(regions=(p.cells,), elemTypes=(
            mesh.ElemType(elemCode=DC3D4, elemLibrary=STANDARD),))
        p.seedPart(size=H_FAR_NM, deviationFactor=0.08, minSizeFactor=0.02)
        _seed_radial_regions(p, center, h_int, h_bl, h_core=H_AU_CORE_NM)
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
        # Separate instances for Kapitza thermal contact:
        # 1) Merge Cube + Sphere_Buf -> CubeBuf, then cut out Sphere_Au -> Matrix
        instC_tmp = a.Instance(name='Cube-tmp', part=pC, dependent=ON)
        instB_tmp = a.Instance(name='Buf-tmp', part=pS_buf, dependent=ON)
        a.translate(instanceList=('Buf-tmp',), vector=center)
        a.InstanceFromBooleanMerge(
            name='CubeBuf', instances=(instC_tmp, instB_tmp),
            keepIntersections=ON, originalInstances=SUPPRESS, domain=GEOMETRY)

        instCB = a.instances['CubeBuf-1']
        instS_cut = a.Instance(name='Sph-cut', part=pS_au, dependent=ON)
        a.translate(instanceList=('Sph-cut',), vector=center)
        a.InstanceFromBooleanCut(
            name='Matrix', instanceToBeCut=instCB,
            cuttingInstances=(instS_cut,), originalInstances=SUPPRESS)

        pM = m.parts['Matrix']
        _partition_octants(pM, cx, cy, cz)

        cBL = None
        for cc in pM.cells:
            if _dist(cc.pointOn[0], center) < R_BUF_NM:
                sq = pM.cells[cc.index:cc.index + 1]
                cBL = sq if cBL is None else cBL + sq
        pM.Set(name='MATRICE', cells=pM.cells)
        if cBL is not None:
            pM.Set(name='BL_MAT', cells=cBL)
        pM.SectionAssignment(region=pM.sets['MATRICE'], sectionName='Sec_Os')

        # 2) Dedicated partitioned Sphere_Inc part (centered at origin)
        pS = _make_sphere_part(m, 'Sphere_Inc', R_NM)
        _partition_octants(pS, 0.0, 0.0, 0.0)
        pS.Set(name='OR', cells=pS.cells)
        pS.SectionAssignment(region=pS.sets['OR'], sectionName='Sec_Or')

        # 3) Graded DC3D4 seeding and meshing on Matrix and Sphere_Inc
        pM.setMeshControls(regions=pM.cells, elemShape=TET, technique=FREE)
        pM.setElementType(regions=(pM.cells,), elemTypes=(
            mesh.ElemType(elemCode=DC3D4, elemLibrary=STANDARD),))
        pM.seedPart(size=H_FAR_NM, deviationFactor=0.08, minSizeFactor=0.02)
        _seed_radial_regions(pM, center, h_int, h_bl, h_core=None)
        pM.generateMesh()

        pS.setMeshControls(regions=pS.cells, elemShape=TET, technique=FREE)
        pS.setElementType(regions=(pS.cells,), elemTypes=(
            mesh.ElemType(elemCode=DC3D4, elemLibrary=STANDARD),))
        pS.seedPart(size=H_AU_CORE_NM, deviationFactor=0.08, minSizeFactor=0.02)
        _seed_radial_regions(pS, (0.0, 0.0, 0.0), h_int, h_bl, h_core=None)
        pS.generateMesh()

        instM = a.instances['Matrix-1']
        instS = a.Instance(name='Inclusion-1', part=pS, dependent=ON)
        a.translate(instanceList=('Inclusion-1',), vector=center)
        a.regenerate()

        nel = len(pM.elements) + len(pS.elements)
        nnod = len(pM.nodes) + len(pS.nodes)
        a.Set(name='ALL', cells=instM.cells[:] + instS.cells[:])
        all_set = a.sets['ALL']
        or_set = instS.sets['OR']

        # Kapitza contact surfaces: select ONLY spherical faces at r = R_NM
        sph_faces_m = _faces_at_radius(instM.faces, center, R_NM, tol=0.5)
        sph_faces_s = _faces_at_radius(instS.faces, center, R_NM, tol=0.5)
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
    # Note: Kept at 50 ps here for direct apples-to-apples CPU comparison with results2.
    # For production >=10% PBC RVE campaigns, cutting TTM to 20 ps saves ~55% CPU once Te = Tl.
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
            numCpus=NCPU, description='DC3D4 Moderate-Interface %s' % nom)
    if WRITE_INP:
        mdb.jobs[nom].writeInput(consistencyChecking=OFF)

    return dict(nel=nel, nnod=nnod, h_int=h_int, Lc=Lc, t_diff=t_diff)


# ======================= RUN MATRIX =======================
cases = [
    ('MOD_TTM_PERF',  H_INT_NM, H_BL_NM, True,  False),
    ('MOD_FOUR_PERF', H_INT_NM, H_BL_NM, False, False),
    ('MOD_TTM_KAP',   H_INT_NM, H_BL_NM, True,  True),
    ('MOD_FOUR_KAP',  H_INT_NM, H_BL_NM, False, True),
]
if RUN_REFINEMENT_SWEEP:
    cases.extend([
        ('MOD_H55_TTM_KAP', 5.5, 7.0, True, True),
        ('MOD_H35_TTM_KAP', 3.5, 5.0, True, True),
    ])

orig_dir = os.getcwd()
abs_results_dir = os.path.abspath(RESULTS_DIR)
summary_path = os.path.join(abs_results_dir, 'study_summary.csv')
fp = open(summary_path, 'w')
fp.write('job;elem_type;mesh_strategy;div;h_int_nm;use_ttm;use_kapitza;R_nm;f_vol;Lc_nm;n_elements;n_nodes;t_diff_s\n')

try:
    os.chdir(abs_results_dir)
    for nom, h_int, h_bl, use_ttm, use_kap in cases:
        info = build_dc3d4_moderate_model(nom, h_int, h_bl, use_ttm, use_kap)
        fp.write('%s;DC3D4;moderate_interface;10;%.4f;%d;%d;%.2f;%.4f;%.2f;%d;%d;%.3e\n' % (
            nom, h_int, int(use_ttm), int(use_kap), R_NM, F_VOL,
            info['Lc'], info['nel'], info['nnod'], info['t_diff']))
        print('%s : %d DC3D4 elements, %d nodes, h_int=%.2f nm, Lc=%.2f nm' % (
            nom, info['nel'], info['nnod'], h_int, info['Lc']))
        if LANCER:
            mdb.jobs[nom].submit(consistencyChecking=OFF)
            mdb.jobs[nom].waitForCompletion()
finally:
    fp.close()
    os.chdir(orig_dir)

print('Done: %d DC3D4 moderate-interface models built. Summary in %s/study_summary.csv' % (
    len(cases), RESULTS_DIR))
