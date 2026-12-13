# -*- coding: utf-8 -*-
# =====================================================================
#  09 - Fourier Heat Transfer Refresher Study (SI Units: m, kg, s, K, W, J)
#
#  Three simple textbook cases illustrating Fourier's law and FEA analogies:
#    1) CASE1_COMPOSITE_WALL      : Steady-state 1D series thermal resistance
#    2) CASE2_TRANSIENT_DIFFUSION : Transient 1D conduction & thermal diffusivity
#    3) CASE3_CONVECTION_COOLING  : Newton's law of cooling, FilmCondition & Biot #
#
#  Structural FEA  <--->  Thermal FEA (Fourier)
#    Displacement u [m]        <--->  Temperature T [K]           (NT11)
#    Strain eps = grad(u)      <--->  Temp. gradient grad(T) [K/m]
#    Stress sigma = E*eps      <--->  Heat flux q = -k*grad(T)    (HFL)
#    Stiffness K = E*A/L       <--->  Conductance G = k*A/L [W/K]
#    Reaction force RF [N]     <--->  Reaction heat flux RFL [W]
#    Spring / Robin BC         <--->  Convection h*(T - T_inf)    (FilmCondition)
#
#  Run in Abaqus/CAE: File > Run Script
#  Or: abaqus cae noGUI=09_fourier_refresher_study.py
# =====================================================================
from abaqus import *
from abaqusConstants import *
import mesh, math, os

# ======================= PARAMETERS (SI UNITS) =======================
L1        = 0.05        # length of layer 1 [m]
L2        = 0.05        # length of layer 2 [m]
L_TOT     = L1 + L2     # total bar length [m]
W_BAR     = 0.02        # bar width [m]
H_BAR     = 0.02        # bar height [m]
AREA      = W_BAR * H_BAR

SEED_SIZE = 0.005       # structured hex mesh size [m] (4x4x20 elements)
LANCER    = False       # True: submit jobs sequentially
WRITE_INP = True        # True: write .inp files into results/

T_COLD    = 300.0       # cold / initial / ambient temperature [K]
T_HOT     = 400.0       # hot boundary / initial temperature [K]
H_CONV    = 50.0        # convective heat transfer coefficient [W/(m^2*K)]

# Material properties (SI)
COPPER = dict(rho=8960.0, c=385.0, k=400.0)   # high conductivity
STEEL  = dict(rho=7850.0, c=490.0, k=50.0)    # moderate conductivity
# =====================================================================

RESULTS_DIR = 'results'
if not os.path.exists(RESULTS_DIR):
    os.makedirs(RESULTS_DIR)


def _add_fourier_material(m, name, props):
    mat = m.Material(name=name)
    mat.Density(table=((props['rho'],),))
    mat.Conductivity(table=((props['k'],),))
    mat.SpecificHeat(table=((props['c'],),))
    return mat


def _create_bar_part(m, partition_x=None):
    """Create a 3D rectangular bar [0, L_TOT] x [0, W_BAR] x [0, H_BAR]."""
    s = m.ConstrainedSketch(name='sk_bar', sheetSize=4.0 * L_TOT)
    # Sketch in X-Y plane (W_BAR along Y, L_TOT along X), extrude H_BAR along Z
    s.rectangle(point1=(0.0, 0.0), point2=(L_TOT, W_BAR))
    p = m.Part(name='Bar', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    p.BaseSolidExtrude(sketch=s, depth=H_BAR)

    if partition_x is not None:
        dp = p.DatumPlaneByPrincipalPlane(principalPlane=YZPLANE, offset=partition_x)
        p.PartitionCellByDatumPlane(datumPlane=p.datums[dp.id], cells=p.cells[:])

    p.setMeshControls(regions=p.cells, elemShape=HEX, technique=STRUCTURED)
    p.setElementType(regions=(p.cells,), elemTypes=(
        mesh.ElemType(elemCode=DC3D8, elemLibrary=STANDARD),))
    p.seedPart(size=SEED_SIZE, deviationFactor=0.1, minSizeFactor=0.1)
    p.generateMesh()
    return p


def _set_field_output(m, step_name, variables, num_intervals=None):
    kwargs = {'variables': variables}
    if num_intervals is not None:
        kwargs['numIntervals'] = num_intervals
    if 'F-Output-1' in m.fieldOutputRequests.keys():
        m.fieldOutputRequests['F-Output-1'].setValues(**kwargs)
    else:
        m.FieldOutputRequest(name='F-Output-1', createStepName=step_name, **kwargs)


def _finalize_job(nom):
    if nom in mdb.jobs.keys():
        del mdb.jobs[nom]
    mdb.Job(name=nom, model=nom, numCpus=1, description='Fourier Refresher: %s' % nom)
    if WRITE_INP:
        mdb.jobs[nom].writeInput(consistencyChecking=OFF)
    if LANCER:
        mdb.jobs[nom].submit(consistencyChecking=OFF)
        mdb.jobs[nom].waitForCompletion()


# ---------------------------------------------------------------------
#  CASE 1: Steady-State 1D Composite Wall (Thermal Resistance in Series)
# ---------------------------------------------------------------------
def build_case1_composite_wall():
    nom = 'CASE1_COMPOSITE_WALL'
    if nom in mdb.models.keys():
        del mdb.models[nom]
    m = mdb.Model(name=nom)
    a = m.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)

    _add_fourier_material(m, 'COPPER', COPPER)
    _add_fourier_material(m, 'STEEL', STEEL)
    m.HomogeneousSolidSection(name='Sec_Copper', material='COPPER')
    m.HomogeneousSolidSection(name='Sec_Steel', material='STEEL')

    p = _create_bar_part(m, partition_x=L1)
    c_cu = p.cells.findAt(((0.5 * L1, 0.5 * W_BAR, 0.5 * H_BAR),))
    c_st = p.cells.findAt(((L1 + 0.5 * L2, 0.5 * W_BAR, 0.5 * H_BAR),))
    p.Set(name='REG_COPPER', cells=c_cu)
    p.Set(name='REG_STEEL', cells=c_st)
    p.Set(name='ALL', cells=p.cells[:])
    p.SectionAssignment(region=p.sets['REG_COPPER'], sectionName='Sec_Copper')
    p.SectionAssignment(region=p.sets['REG_STEEL'], sectionName='Sec_Steel')

    inst = a.Instance(name='Bar-1', part=p, dependent=ON)
    x0_faces = inst.faces.getByBoundingBox(xMin=-1e-5, xMax=1e-5)
    x1_faces = inst.faces.getByBoundingBox(xMin=L_TOT - 1e-5, xMax=L_TOT + 1e-5)
    a.Set(name='X0', faces=x0_faces)
    a.Set(name='X1', faces=x1_faces)

    m.Temperature(name='T_INIT', createStepName='Initial',
                  region=inst.sets['ALL'], distributionType=UNIFORM,
                  crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
                  magnitudes=(T_COLD,))

    m.HeatTransferStep(name='STEADY', previous='Initial', response=STEADY_STATE,
                       maxNumInc=50, initialInc=1.0, minInc=1e-5, maxInc=1.0)

    # Enforce Delta T = T_HOT - T_COLD across the bar (analogous to prescribed u)
    m.TemperatureBC(name='BC_HOT', createStepName='STEADY', region=a.sets['X0'],
                    fixed=OFF, distributionType=UNIFORM, fieldName='', magnitude=T_HOT)
    m.TemperatureBC(name='BC_COLD', createStepName='STEADY', region=a.sets['X1'],
                    fixed=OFF, distributionType=UNIFORM, fieldName='', magnitude=T_COLD)

    _set_field_output(m, 'STEADY', ('NT', 'HFL', 'RFL'))
    _finalize_job(nom)

    # Analytical reference (thermal resistances in series: R = L / (k * A))
    R1 = L1 / (COPPER['k'] * AREA)
    R2 = L2 / (STEEL['k'] * AREA)
    Q_ana = (T_HOT - T_COLD) / (R1 + R2)
    q_flux = Q_ana / AREA
    T_int = T_HOT - Q_ana * R1
    print('[%s] Analytical: R_Cu=%.2f K/W, R_St=%.2f K/W, Q=%.2f W, q=%.0f W/m2, T_int=%.2f K'
          % (nom, R1, R2, Q_ana, q_flux, T_int))


# ---------------------------------------------------------------------
#  CASE 2: Transient 1D Diffusion (Thermal Diffusivity & Time Scale)
# ---------------------------------------------------------------------
def build_case2_transient_diffusion():
    nom = 'CASE2_TRANSIENT_DIFFUSION'
    if nom in mdb.models.keys():
        del mdb.models[nom]
    m = mdb.Model(name=nom)
    a = m.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)

    _add_fourier_material(m, 'STEEL', STEEL)
    m.HomogeneousSolidSection(name='Sec_Steel', material='STEEL')

    p = _create_bar_part(m, partition_x=None)
    p.Set(name='ALL', cells=p.cells[:])
    p.SectionAssignment(region=p.sets['ALL'], sectionName='Sec_Steel')

    inst = a.Instance(name='Bar-1', part=p, dependent=ON)
    x0_faces = inst.faces.getByBoundingBox(xMin=-1e-5, xMax=1e-5)
    a.Set(name='X0', faces=x0_faces)

    # Uniform initial temperature T_COLD; X1 and sides are adiabatic (zero flux)
    m.Temperature(name='T_INIT', createStepName='Initial',
                  region=inst.sets['ALL'], distributionType=UNIFORM,
                  crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
                  magnitudes=(T_COLD,))

    alpha = STEEL['k'] / (STEEL['rho'] * STEEL['c'])
    tau_diff = (L_TOT ** 2) / alpha  # characteristic diffusion time L^2 / alpha

    m.HeatTransferStep(name='DIFFUSE', previous='Initial', response=TRANSIENT,
                       timePeriod=2.0 * tau_diff, maxNumInc=1000,
                       initialInc=0.01 * tau_diff, minInc=1e-6 * tau_diff,
                       maxInc=0.05 * tau_diff, deltmx=5.0)

    m.TemperatureBC(name='BC_HOT_END', createStepName='DIFFUSE', region=a.sets['X0'],
                    fixed=OFF, distributionType=UNIFORM, fieldName='', magnitude=T_HOT)

    _set_field_output(m, 'DIFFUSE', ('NT', 'HFL', 'RFL'), num_intervals=20)
    _finalize_job(nom)

    print('[%s] Analytical: alpha=%.3e m2/s, tau_diff=L^2/alpha=%.1f s, t_end=%.1f s'
          % (nom, alpha, tau_diff, 2.0 * tau_diff))


# ---------------------------------------------------------------------
#  CASE 3: Convective Cooling (Newton's Law of Cooling & Biot Number)
# ---------------------------------------------------------------------
def build_case3_convection_cooling():
    nom = 'CASE3_CONVECTION_COOLING'
    if nom in mdb.models.keys():
        del mdb.models[nom]
    m = mdb.Model(name=nom)
    a = m.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)

    _add_fourier_material(m, 'STEEL', STEEL)
    m.HomogeneousSolidSection(name='Sec_Steel', material='STEEL')

    p = _create_bar_part(m, partition_x=None)
    p.Set(name='ALL', cells=p.cells[:])
    p.SectionAssignment(region=p.sets['ALL'], sectionName='Sec_Steel')

    inst = a.Instance(name='Bar-1', part=p, dependent=ON)
    x0_faces = inst.faces.getByBoundingBox(xMin=-1e-5, xMax=1e-5)
    a.Surface(name='SURF_CONV', side1Faces=x0_faces)

    # Bar starts hot at T_HOT; cools via convection at x = 0 into air at T_COLD
    m.Temperature(name='T_INIT', createStepName='Initial',
                  region=inst.sets['ALL'], distributionType=UNIFORM,
                  crossSectionDistribution=CONSTANT_THROUGH_THICKNESS,
                  magnitudes=(T_HOT,))

    # Lumped-capacitance time constant: tau_lump = (rho * c * V) / (h * A_conv)
    vol = AREA * L_TOT
    tau_lump = (STEEL['rho'] * STEEL['c'] * vol) / (H_CONV * AREA)
    biot = H_CONV * L_TOT / STEEL['k']  # Bi << 0.1 => nearly uniform T(x)

    m.HeatTransferStep(name='COOLING', previous='Initial', response=TRANSIENT,
                       timePeriod=3.0 * tau_lump, maxNumInc=1000,
                       initialInc=0.01 * tau_lump, minInc=1e-6 * tau_lump,
                       maxInc=0.05 * tau_lump, deltmx=5.0)

    m.FilmCondition(name='CONV_X0', createStepName='COOLING',
                    surface=a.surfaces['SURF_CONV'], definition=EMBEDDED_COEFF,
                    filmCoeff=H_CONV, filmCoeffAmplitude='',
                    sinkTemperature=T_COLD, sinkAmplitude='')

    _set_field_output(m, 'COOLING', ('NT', 'HFL'), num_intervals=20)
    _finalize_job(nom)

    T_3tau = T_COLD + (T_HOT - T_COLD) * math.exp(-3.0)
    print('[%s] Analytical: Bi=%.3f, tau_lump=%.0f s, T_lump(3*tau)=%.2f K'
          % (nom, biot, tau_lump, T_3tau))


if __name__ == '__main__':
    build_case1_composite_wall()
    build_case2_transient_diffusion()
    build_case3_convection_cooling()
    print('Done: 3 Fourier refresher models built.')
