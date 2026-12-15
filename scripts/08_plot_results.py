# -*- coding: utf-8 -*-
"""
08 - Post-processing, Quantitative Comparison & Visualization for
     07_single_inclusion_study.py (Single-Inclusion RVE Study).

Reads results/study_summary.csv plus .sta, .msg, .dat, and .odb files
from results/, extracts phase-resolved thermal & TTM quantities, compares
all 4 physics regimes (TTM vs. Fourier; Perfect vs. Kapitza) and mesh
convergence against analytical homogenization benchmarks (Maxwell-Garnett /
Mori-Tanaka & Hasselman-Johnson), writes summary tables, and generates
diagnostic figures.

Two-step workflow (Abaqus Python often lacks matplotlib):
  1) abaqus python 08_plot_results.py --extract
  2) python3 08_plot_results.py --plot [--no-show]
"""
from __future__ import print_function
import argparse
import csv
import glob
import io
import json
import math
import os
import re

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PRI_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, '..', '..'))
RESULTS_DIR = os.path.join(PRI_DIR, 'results')
SUMMARY_CSV = os.path.join(RESULTS_DIR, 'study_summary.csv')
EXTRACTED_JSON = os.path.join(RESULTS_DIR, 'extracted_odb.json')
COMPARISON_CSV = os.path.join(RESULTS_DIR, 'comparison_summary.csv')
REPORT_TXT = os.path.join(RESULTS_DIR, 'comparison_report.txt')

# Reference physical parameters matching 07_single_inclusion_study.py
DEFAULT_PARAMS = {
    'R_nm': 25.0,
    'f_vol': 0.05,
    'T_ini': 310.0,
    'F_las': 10.0,       # J/m2
    'Q_abs': 1.0,
    'G_kapitza': 1.0e8,  # W/m2/K
    'k_au': 317.0,       # W/m/K (k_l + k_e0)
    'rho_au': 19300.0,   # kg/m3
    'c_au': 129.0,       # J/kg/K
    'k_os': 0.4,         # W/m/K
    'rho_os': 1900.0,    # kg/m3
    'c_os': 1300.0,      # J/kg/K
}


# =====================================================================
#  LOG FILE PARSERS (.sta, .msg, .dat, study_summary.csv)
# =====================================================================
def _open_text(path):
    """Open Abaqus text logs safely across Python 2/3 and Latin-1 characters (e.g. Systèmes)."""
    return io.open(path, 'r', encoding='latin-1', errors='replace')


def parse_sta(sta_path):
    """Return increment counts (total & per-step), cutbacks, and completion status from .sta."""
    info = {
        'completed': False,
        'increments': 0,
        'cutbacks': 0,
        'inc_by_step': {},
    }
    if not os.path.exists(sta_path):
        return info
    with _open_text(sta_path) as f:
        for line in f:
            if 'COMPLETED SUCCESSFULLY' in line:
                info['completed'] = True
            # Format: STEP  INC  ATT  SEVERE_DISCON  EQUIL  TOTAL_ITERS ...
            m = re.match(r'^\s*(\d+)\s+(\d+)\s+(\d+)(U?)\s+', line)
            if m:
                step_num = int(m.group(1))
                is_cutback = (m.group(4) == 'U')
                if is_cutback:
                    info['cutbacks'] += 1
                else:
                    info['increments'] += 1
                    key = str(step_num)
                    info['inc_by_step'][key] = info['inc_by_step'].get(key, 0) + 1
    return info


def parse_msg(msg_path):
    """Return total CPU time [s], wallclock time [s], equations (NDOF), and warnings from .msg."""
    info = {'cpu_s': None, 'wall_s': None, 'ndof': None, 'warnings': 0}
    if not os.path.exists(msg_path):
        return info
    with _open_text(msg_path) as f:
        for line in f:
            if '***WARNING' in line:
                info['warnings'] += 1
            m = re.search(r'(?<!ELAPSED\s)TOTAL CPU TIME \(SEC\)\s*=\s*([0-9.E+-]+)', line)
            if m:
                info['cpu_s'] = float(m.group(1))
            mw = re.search(r'(?<!ELAPSED\s)WALLCLOCK TIME \(SEC\)\s*=\s*([0-9.E+-]+)', line)
            if mw:
                info['wall_s'] = float(mw.group(1))
            meq = re.search(r'NUMBER OF EQUATIONS\s*=\s*(\d+)', line)
            if meq:
                info['ndof'] = int(meq.group(1))
    return info


def parse_dat(dat_path):
    """Return node count, element count, NDOF (variables), and timing from .dat."""
    info = {
        'nodes': None,
        'elements': None,
        'ndof': None,
        'cpu_s': None,
        'wall_s': None,
    }
    if not os.path.exists(dat_path):
        return info
    with _open_text(dat_path) as f:
        for line in f:
            m_n = re.search(r'NUMBER OF NODES(?:\s+IS)?\s+(\d+)', line)
            if m_n:
                info['nodes'] = int(m_n.group(1))
            m_e = re.search(r'NUMBER OF ELEMENTS(?:\s+IS)?\s+(\d+)', line)
            if m_e:
                info['elements'] = int(m_e.group(1))
            m_v = re.search(
                r'TOTAL NUMBER OF VARIABLES IN THE MODEL(?:\s+IS)?\s+(\d+)', line)
            if m_v:
                info['ndof'] = int(m_v.group(1))
            m_c = re.search(r'TOTAL CPU TIME \(SEC\)\s*=\s*([0-9.E+-]+)', line)
            if m_c:
                info['cpu_s'] = float(m_c.group(1))
            m_w = re.search(r'WALLCLOCK TIME \(SEC\)\s*=\s*([0-9.E+-]+)', line)
            if m_w:
                info['wall_s'] = float(m_w.group(1))
    return info


def load_study_summary(csv_path):
    """Load metadata written by 07_single_inclusion_study.py if present."""
    meta = {}
    if not os.path.exists(csv_path):
        return meta
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f, delimiter=';')
        for row in reader:
            job = row.get('job', '').strip()
            if not job:
                continue
            meta[job] = {
                'div': int(row['div']),
                'use_ttm': bool(int(row['use_ttm'])),
                'use_kapitza': bool(int(row['use_kapitza'])),
                'R_nm': float(row['R_nm']),
                'f_vol': float(row['f_vol']),
                'Lc_nm': float(row['Lc_nm']),
                'n_elements': int(row['n_elements']),
                't_diff_s': float(row['t_diff_s']),
            }
    return meta


# =====================================================================
#  STEP 1: EXTRACT FROM ODBs (run inside `abaqus python`)
# =====================================================================
def _scalar_val(val):
    if hasattr(val.data, '__len__'):
        return float(val.data[0])
    return float(val.data)


def _index_odb_geometry(odb, r_nm):
    """
    Pre-index all node coordinates and classify nodes into:
      - inc_nodes: nodes belonging to inclusion (OR / INCLUSION-1)
      - mat_nodes: nodes belonging to matrix (MATRICE / MATRIX-1)
      - int_inc_nodes / int_mat_nodes: nodes near sphere surface r ~ r_nm
      - center_key: (inst_name, nodeLabel) closest to sphere center
      - centerline_inc / centerline_mat: nodes near (y=mid, z=mid)
    Returns (lc, mid, idx_dict).
    """
    node_coords = {}
    xs = []
    for inst_name, inst in odb.rootAssembly.instances.items():
        for nd in inst.nodes:
            c = (float(nd.coordinates[0]),
                 float(nd.coordinates[1]),
                 float(nd.coordinates[2]))
            node_coords[(inst_name, nd.label)] = c
            xs.append(c[0])

    lc = (max(xs) - min(xs)) if xs else 100.0
    mid = lc / 2.0

    # Determine phase membership from element sets OR / MATRICE
    inc_nodes = set()
    mat_nodes = set()
    for inst_name, inst in odb.rootAssembly.instances.items():
        if 'OR' in inst.elementSets.keys():
            for el in inst.elementSets['OR'].elements:
                for lbl in el.connectivity:
                    inc_nodes.add((inst_name, lbl))
        if 'MATRICE' in inst.elementSets.keys():
            for el in inst.elementSets['MATRICE'].elements:
                for lbl in el.connectivity:
                    mat_nodes.add((inst_name, lbl))

    # Fallback by instance name if element sets weren't found
    if not inc_nodes and not mat_nodes:
        for key in node_coords.keys():
            iname = key[0].upper()
            if 'INCLUSION' in iname or 'SPHERE' in iname:
                inc_nodes.add(key)
            else:
                mat_nodes.add(key)

    # Tolerance for centerline and spherical interface detection
    tol_line = max(lc * 0.045, r_nm * 0.12)
    tol_int = max(r_nm * 0.08, 1.0)

    center_key = None
    best_r = 1e30
    int_inc = set()
    int_mat = set()
    far_mat = set()
    line_inc = set()
    line_mat = set()

    for key, (x, y, z) in node_coords.items():
        dx, dy, dz = x - mid, y - mid, z - mid
        r = math.sqrt(dx * dx + dy * dy + dz * dz)

        in_inc = key in inc_nodes
        in_mat = key in mat_nodes

        if in_inc and r < best_r:
            best_r = r
            center_key = key

        if abs(r - r_nm) <= tol_int:
            if in_inc:
                int_inc.add(key)
            if in_mat:
                int_mat.add(key)

        if in_mat and (not in_inc) and r >= 0.45 * lc:
            far_mat.add(key)

        if abs(dy) <= tol_line and abs(dz) <= tol_line:
            # For conforming meshes, shared boundary nodes go into both
            # phase profiles so each curve reaches x = mid +/- R cleanly.
            if in_inc:
                line_inc.add(key)
            if in_mat:
                line_mat.add(key)

    return lc, mid, {
        'coords': node_coords,
        'inc_nodes': inc_nodes,
        'mat_nodes': mat_nodes,
        'int_inc': int_inc,
        'int_mat': int_mat,
        'far_mat': far_mat,
        'center_key': center_key,
        'line_inc': line_inc,
        'line_mat': line_mat,
    }


def _extract_sdv_stats(frame, sdv_name):
    """Return (mean, max) of an integration-point SDV field, or (None, None)."""
    if sdv_name not in frame.fieldOutputs.keys():
        return None, None
    vals = [_scalar_val(v) for v in frame.fieldOutputs[sdv_name].values]
    if not vals:
        return None, None
    return sum(vals) / float(len(vals)), max(vals)


def _extract_frame_nt(frame, geom):
    """Extract phase-resolved temperature summary and centerline profiles."""
    if 'NT11' not in frame.fieldOutputs.keys():
        return None

    coords = geom['coords']
    inc_nodes = geom['inc_nodes']
    mat_nodes = geom['mat_nodes']
    int_inc = geom['int_inc']
    int_mat = geom['int_mat']
    far_mat = geom['far_mat']
    center_key = geom['center_key']
    line_inc = geom['line_inc']
    line_mat = geom['line_mat']

    t_inc_vals = []
    t_mat_vals = []
    t_int_inc_vals = []
    t_int_mat_vals = []
    t_far_vals = []
    t_center = None
    prof_inc = []
    prof_mat = []

    for val in frame.fieldOutputs['NT11'].values:
        inst_name = val.instance.name if val.instance else None
        if not inst_name:
            continue
        key = (inst_name, val.nodeLabel)
        temp = _scalar_val(val)

        if key in inc_nodes:
            t_inc_vals.append(temp)
        if key in mat_nodes:
            t_mat_vals.append(temp)
        if key in int_inc:
            t_int_inc_vals.append(temp)
        if key in int_mat:
            t_int_mat_vals.append(temp)
        if key in far_mat:
            t_far_vals.append(temp)
        if key == center_key:
            t_center = temp
        if key in line_inc:
            prof_inc.append((coords[key][0], temp))
        if key in line_mat:
            prof_mat.append((coords[key][0], temp))

    prof_inc.sort(key=lambda p: p[0])
    prof_mat.sort(key=lambda p: p[0])

    def _mean(arr):
        return (sum(arr) / float(len(arr))) if arr else None

    def _min(arr):
        return min(arr) if arr else None

    def _max(arr):
        return max(arr) if arr else None

    t_inc_min = _min(t_inc_vals)
    t_inc_max = _max(t_inc_vals)
    t_mat_min = _min(t_mat_vals)
    t_ii = _mean(t_int_inc_vals)
    t_im = _mean(t_int_mat_vals)
    t_far = _mean(t_far_vals)
    dt_kap = (t_ii - t_im) if (t_ii is not None and t_im is not None) else None
    dt_inc_spread = (t_inc_max - t_inc_min) if (t_inc_max is not None and t_inc_min is not None) else None
    t_mat_bl_drop = (t_im - t_far) if (t_im is not None and t_far is not None) else None

    return {
        't_inc_mean': _mean(t_inc_vals),
        't_inc_min': t_inc_min,
        't_inc_max': t_inc_max,
        'dt_inc_spread': dt_inc_spread,
        't_inc_center': t_center,
        't_mat_mean': _mean(t_mat_vals),
        't_mat_min': t_mat_min,
        't_mat_max': _max(t_mat_vals),
        't_mat_far': t_far,
        't_int_inc': t_ii,
        't_int_mat': t_im,
        't_mat_bl_drop': t_mat_bl_drop,
        'dt_kapitza': dt_kap,
        'profile_inc': prof_inc,
        'profile_mat': prof_mat,
    }


def _paths(results_dir):
    return {
        'dir': results_dir,
        'summary': os.path.join(results_dir, 'study_summary.csv'),
        'json': os.path.join(results_dir, 'extracted_odb.json'),
        'csv': os.path.join(results_dir, 'comparison_summary.csv'),
        'report': os.path.join(results_dir, 'comparison_report.txt'),
    }


def extract_odb_data(results_dir=RESULTS_DIR):
    """Run inside `abaqus python` to extract ODB fields into JSON."""
    from odbAccess import openOdb

    p = _paths(results_dir)
    summary_meta = load_study_summary(p['summary'])
    data = {}

    for odb_path in sorted(glob.glob(os.path.join(results_dir, '*.odb'))):
        job = os.path.splitext(os.path.basename(odb_path))[0]
        print('Extracting %s ...' % job)
        odb = openOdb(odb_path, readOnly=True)

        meta = summary_meta.get(job, {})
        r_nm = meta.get('R_nm', DEFAULT_PARAMS['R_nm'])
        lc, mid, geom = _index_odb_geometry(odb, r_nm)

        # Direct ODB mesh counts (reliable fallback even if .dat format varies)
        odb_nodes = sum(len(inst.nodes) for inst in odb.rootAssembly.instances.values())
        odb_elems = sum(len(inst.elements) for inst in odb.rootAssembly.instances.values())
        odb_elems_inc = 0
        odb_elems_mat = 0
        for inst in odb.rootAssembly.instances.values():
            if 'OR' in inst.elementSets.keys():
                odb_elems_inc += len(inst.elementSets['OR'].elements)
            if 'MATRICE' in inst.elementSets.keys():
                odb_elems_mat += len(inst.elementSets['MATRICE'].elements)

        job_data = {
            'lc': lc,
            'r_nm': r_nm,
            'meta': meta,
            'odb_mesh': {
                'nodes': odb_nodes,
                'elements': odb_elems,
                'elements_inc': odb_elems_inc,
                'elements_mat': odb_elems_mat,
            },
            'sta': parse_sta(os.path.join(results_dir, job + '.sta')),
            'msg': parse_msg(os.path.join(results_dir, job + '.msg')),
            'dat': parse_dat(os.path.join(results_dir, job + '.dat')),
            'k_eff': None,
            'q_x0': None,
            'q_x1': None,
            'homog_profile_inc': [],
            'homog_profile_mat': [],
            'steps': {},
        }

        # --- Steady-state homogenization (HOMOG_X)
        if 'HOMOG_X' in odb.steps.keys():
            fr = odb.steps['HOMOG_X'].frames[-1]
            rfl_key = None
            for cand in ('RFL11', 'RFL'):
                if cand in fr.fieldOutputs.keys():
                    rfl_key = cand
                    break

            if rfl_key is not None:
                nsets = odb.rootAssembly.nodeSets
                for sname, out_k in (('X0', 'q_x0'), ('X1', 'q_x1')):
                    if sname in nsets.keys():
                        sub = fr.fieldOutputs[rfl_key].getSubset(
                            region=nsets[sname])
                        q_tot = sum(_scalar_val(v) for v in sub.values)
                        job_data[out_k] = q_tot
                if job_data['q_x1'] is not None:
                    job_data['k_eff'] = abs(job_data['q_x1']) / (lc * 1.0)
                elif job_data['q_x0'] is not None:
                    job_data['k_eff'] = abs(job_data['q_x0']) / (lc * 1.0)

            h_nt = _extract_frame_nt(fr, geom)
            if h_nt is not None:
                job_data['homog_profile_inc'] = h_nt['profile_inc']
                job_data['homog_profile_mat'] = h_nt['profile_mat']

        # --- Transient steps: TTM and DIFFUSION (with cumulative time)
        t_offset = 0.0
        for sname in ('TTM', 'DIFFUSION'):
            if sname not in odb.steps.keys():
                continue
            step = odb.steps[sname]
            frames_out = []
            last_step_t = 0.0
            for fr in step.frames:
                nt_stats = _extract_frame_nt(fr, geom)
                if nt_stats is None:
                    continue
                t_step = float(fr.frameValue)
                last_step_t = t_step
                te_mean, te_max = _extract_sdv_stats(fr, 'SDV1')
                g_mean, g_max = _extract_sdv_stats(fr, 'SDV2')
                s_mean, s_max = _extract_sdv_stats(fr, 'SDV3')
                ke_mean, ke_max = _extract_sdv_stats(fr, 'SDV4')

                rec = {
                    'time': t_step,
                    'time_total': t_offset + t_step,
                    'te_mean': te_mean,
                    'te_max': te_max,
                    'g_ep_mean': g_mean,
                    'g_ep_max': g_max,
                    's_laser_mean': s_mean,
                    'ke_mean': ke_mean,
                    'ke_max': ke_max,
                }
                rec.update(nt_stats)
                frames_out.append(rec)
            job_data['steps'][sname] = frames_out
            t_offset += last_step_t

        odb.close()
        data[job] = job_data

    if not os.path.exists(results_dir):
        os.makedirs(results_dir)
    with open(p['json'], 'w') as f:
        json.dump(data, f, indent=2)
    print('Extracted %d ODBs to %s' % (len(data), p['json']))


# =====================================================================
#  ANALYTICAL BENCHMARKS & QUANTITATIVE METRICS
# =====================================================================
def analytical_benchmarks(params):
    """Compute Maxwell-Garnett (Mori-Tanaka) and Hasselman-Johnson k_eff."""
    km = params['k_os']
    kp = params['k_au']
    f = params['f_vol']
    r_m = params['R_nm'] * 1e-9
    gk = params['G_kapitza']

    # 1) Perfect interface: Maxwell-Garnett / Mori-Tanaka (3D spheres)
    k_mg = km * (kp + 2.0 * km + 2.0 * f * (kp - km)) / (
        kp + 2.0 * km - f * (kp - km))

    # 2) Kapitza interface: Hasselman-Johnson / Modified Mori-Tanaka
    #    Effective inclusion conductivity k_p^eff = kp / (1 + kp / (G_K * R))
    kp_eff = kp / (1.0 + kp / (gk * r_m))
    k_hj = km * (kp_eff + 2.0 * km + 2.0 * f * (kp_eff - km)) / (
        kp_eff + 2.0 * km - f * (kp_eff - km))

    # Kapitza radius a_K = k_m / G_K and dimensionless Biot number G_K*R/k_m
    a_k_nm = (km / gk) * 1e9
    bi_m = gk * r_m / km
    bi_p = gk * r_m / kp

    # Adiabatic temperature rise estimates for laser pulse
    # E_abs = Q_abs * F_las * pi * R^2; V_p = 4/3 pi R^3
    e_vol_au = 3.0 * params['Q_abs'] * params['F_las'] / (4.0 * r_m)
    dt_ad_au = e_vol_au / (params['rho_au'] * params['c_au'])
    cp_rve = (f * params['rho_au'] * params['c_au']
              + (1.0 - f) * params['rho_os'] * params['c_os'])
    dt_eq_rve = (f * e_vol_au) / cp_rve

    return {
        'k_mg': k_mg,
        'k_hj': k_hj,
        'kp_eff': kp_eff,
        'a_k_nm': a_k_nm,
        'bi_m': bi_m,
        'bi_p': bi_p,
        'dt_ad_au': dt_ad_au,
        'dt_eq_rve': dt_eq_rve,
    }


def _stitch_transient(job_data):
    """Return list of frames across TTM + DIFFUSION in chronological order."""
    frames = []
    for sname in ('TTM', 'DIFFUSION'):
        sframes = job_data.get('steps', {}).get(sname, [])
        if sname == 'DIFFUSION' and frames and sframes:
            # Skip duplicate t=0 frame of DIFFUSION (same state as end of TTM)
            sframes = sframes[1:]
        frames.extend(sframes)
    return frames


def compute_job_metrics(job, jdata, bench, t_ini=310.0):
    """Compute scalar comparison metrics for one simulation job."""
    frames = _stitch_transient(jdata)
    meta = jdata.get('meta', {})
    use_kap = meta.get('use_kapitza', 'KAP' in job)
    use_ttm = meta.get('use_ttm', 'FOUR' not in job)

    k_eff = jdata.get('k_eff')
    k_ref = bench['k_hj'] if use_kap else bench['k_mg']
    k_err_pct = (100.0 * (k_eff - k_ref) / k_ref) if (k_eff is not None) else None

    # Flux balance check in HOMOG_X
    q0, q1 = jdata.get('q_x0'), jdata.get('q_x1')
    flux_bal_pct = None
    if q0 is not None and q1 is not None and abs(q1) > 1e-30:
        flux_bal_pct = 100.0 * abs(q0 + q1) / abs(q1)

    # Peak electron temperature (TTM only)
    te_pts = [(fr['time_total'], fr['te_max'])
              for fr in frames if fr.get('te_max') is not None]
    te_max, t_te_max = (None, None)
    if te_pts:
        t_te_max, te_max = max(te_pts, key=lambda p: p[1])

    # Peak dynamic electron conductivity SDV4
    ke_pts = [fr['ke_max'] for fr in frames if fr.get('ke_max') is not None]
    ke_max = max(ke_pts) if ke_pts else None

    # Peak inclusion lattice temperature & time of peak
    tl_pts = [(fr['time_total'], fr['t_inc_max'])
              for fr in frames if fr.get('t_inc_max') is not None]
    tl_max, t_tl_max = (None, None)
    if tl_pts:
        t_tl_max, tl_max = max(tl_pts, key=lambda p: p[1])

    # Peak inclusion mean temperature & cooling half-time tau_1/2
    tmean_pts = [(fr['time_total'], fr['t_inc_mean'])
                 for fr in frames if fr.get('t_inc_mean') is not None]
    tau_half = None
    t_end_inc = None
    if tmean_pts:
        t_peak_m, val_peak_m = max(tmean_pts, key=lambda p: p[1])
        t_end_inc = tmean_pts[-1][1]
        target = t_ini + 0.5 * (val_peak_m - t_ini)
        after = [p for p in tmean_pts if p[0] >= t_peak_m]
        for i in range(1, len(after)):
            t0, y0 = after[i - 1]
            t1, y1 = after[i]
            if y0 >= target >= y1 and (y0 - y1) > 1e-12:
                frac = (y0 - target) / (y0 - y1)
                tau_half = (t0 + frac * (t1 - t0)) - t_peak_m
                break

    # Peak matrix interface temperature & peak Kapitza jump
    tmat_int_pts = [fr['t_int_mat'] for fr in frames
                    if fr.get('t_int_mat') is not None]
    t_int_mat_max = max(tmat_int_pts) if tmat_int_pts else None

    dtk_pts = [(fr['time_total'], fr['dt_kapitza'])
               for fr in frames if fr.get('dt_kapitza') is not None]
    dt_kap_max, t_dt_kap_max = (None, None)
    if dtk_pts:
        t_dt_kap_max, dt_kap_max = max(dtk_pts, key=lambda p: abs(p[1]))

    undershoot_pts = [max(0.0, t_ini - fr['t_mat_min'])
                      for fr in frames if fr.get('t_mat_min') is not None]
    undershoot_max = max(undershoot_pts) if undershoot_pts else None

    spread_pts = [fr['dt_inc_spread'] for fr in frames if fr.get('dt_inc_spread') is not None]
    dt_au_spread_max = max(spread_pts) if spread_pts else None

    bl_pts = [fr['t_mat_bl_drop'] for fr in frames if fr.get('t_mat_bl_drop') is not None]
    bl_drop_max = max(bl_pts) if bl_pts else None

    odb_mesh = jdata.get('odb_mesh', {})
    nel = (jdata['dat'].get('elements')
           or odb_mesh.get('elements')
           or meta.get('n_elements'))
    nel_inc = odb_mesh.get('elements_inc') or None
    nel_mat = odb_mesh.get('elements_mat') or None
    nnod = jdata['dat'].get('nodes') or odb_mesh.get('nodes')
    # For DC3D10 heat transfer (1 DOF/node = NT11), fallback to msg equations or nnod
    ndof = (jdata['dat'].get('ndof')
            or jdata['msg'].get('ndof')
            or nnod)

    cpu_s = jdata['msg'].get('cpu_s') or jdata['dat'].get('cpu_s')
    wall_s = jdata['msg'].get('wall_s') or jdata['dat'].get('wall_s')
    incs = jdata['sta'].get('increments') or 0
    cutbacks = jdata['sta'].get('cutbacks') or 0
    inc_by_step = jdata['sta'].get('inc_by_step', {})
    inc_ttm = inc_by_step.get('1')
    inc_diff = inc_by_step.get('2')
    inc_homog = inc_by_step.get('3')

    cpu_ms_per_inc = (1000.0 * cpu_s / float(incs)) if (cpu_s and incs > 0) else None
    cpu_us_per_dof_inc = (
        1e6 * cpu_s / float(ndof * incs)
        if (cpu_s and ndof and incs > 0) else None
    )

    return {
        'job': job,
        'use_ttm': use_ttm,
        'use_kapitza': use_kap,
        'elements': nel,
        'elements_inc': nel_inc,
        'elements_mat': nel_mat,
        'nodes': nnod,
        'ndof': ndof,
        'increments': incs,
        'inc_ttm': inc_ttm,
        'inc_diff': inc_diff,
        'inc_homog': inc_homog,
        'cutbacks': cutbacks,
        'completed': jdata['sta'].get('completed'),
        'cpu_s': cpu_s,
        'wall_s': wall_s,
        'cpu_ms_per_inc': cpu_ms_per_inc,
        'cpu_us_per_dof_inc': cpu_us_per_dof_inc,
        'warnings': jdata['msg'].get('warnings'),
        'k_eff': k_eff,
        'k_ref': k_ref,
        'k_err_pct': k_err_pct,
        'flux_bal_pct': flux_bal_pct,
        'te_max': te_max,
        't_te_max_ps': t_te_max,
        'ke_max': ke_max,
        'tl_inc_max': tl_max,
        't_tl_max_ps': t_tl_max,
        't_int_mat_max': t_int_mat_max,
        'dt_kap_max': dt_kap_max,
        't_dt_kap_max_ps': t_dt_kap_max,
        'undershoot_max': undershoot_max,
        'dt_au_spread_max': dt_au_spread_max,
        'bl_drop_max': bl_drop_max,
        'tau_half_ps': tau_half,
        't_end_inc': t_end_inc,
    }


def _fmt(val, fmt='%.3f', dash='-'):
    if val is None:
        return dash
    return fmt % val


def write_comparison_report(metrics_map, bench, results_dir=RESULTS_DIR):
    """Print and save quantitative comparison table and phenomenon deltas."""
    p = _paths(results_dir)
    ordered = sorted(metrics_map.keys())
    lines = []
    lines.append('=' * 108)
    lines.append('SINGLE-INCLUSION RVE STUDY - QUANTITATIVE COMPARISON REPORT')
    lines.append('=' * 108)
    lines.append(
        'Analytical benchmarks: '
        'Maxwell-Garnett (Mori-Tanaka, perfect) k_eff = %.4f W/m/K | '
        'Hasselman-Johnson (Kapitza) k_eff = %.4f W/m/K'
        % (bench['k_mg'], bench['k_hj']))
    lines.append(
        'Kapitza scales: a_K = k_m/G_K = %.2f nm | '
        'Bi_m = G_K*R/k_m = %.2f | Bi_p = G_K*R/k_p = %.4f | '
        'k_p^eff = %.2f W/m/K'
        % (bench['a_k_nm'], bench['bi_m'], bench['bi_p'], bench['kp_eff']))
    lines.append(
        'Energy scales: adiabatic Au dT = %.1f K | '
        'equilibrated RVE dT = %.2f K'
        % (bench['dt_ad_au'], bench['dt_eq_rve']))
    lines.append('-' * 124)
    hdr = (
        '%-15s %7s %7s %8s %7s %8s %8s %8s %8s %8s %8s %8s %8s'
        % ('Job', 'Elems', 'CPU[s]', 'k_eff', 'Err[%]',
           'Te_max', 'Tl_max', 't_Tl[ps]', 'dTK_max', 'UndSh[K]', 'dTAu[K]', 'tau1/2', 'Done'))
    lines.append(hdr)
    lines.append('-' * 124)

    for job in ordered:
        m = metrics_map[job]
        lines.append(
            '%-15s %7s %7s %8s %7s %8s %8s %8s %8s %8s %8s %8s %8s'
            % (
                job,
                _fmt(m['elements'], '%d'),
                _fmt(m['cpu_s'], '%.1f'),
                _fmt(m['k_eff'], '%.4f'),
                _fmt(m['k_err_pct'], '%+.2f'),
                _fmt(m['te_max'], '%.1f'),
                _fmt(m['tl_inc_max'], '%.1f'),
                _fmt(m['t_tl_max_ps'], '%.2f'),
                _fmt(m['dt_kap_max'], '%.2f'),
                _fmt(m['undershoot_max'], '%.2f'),
                _fmt(m['dt_au_spread_max'], '%.2f'),
                _fmt(m['tau_half_ps'], '%.1f'),
                'YES' if m['completed'] else 'NO',
            ))

    # Computational cost & mesh summary table
    lines.append('-' * 108)
    lines.append('COMPUTATIONAL COST & MESH SUMMARY:')
    hdr_c = (
        '%-15s %8s %8s %8s %8s %7s %8s %8s %8s %9s %9s'
        % ('Job', 'Elems', 'IncEl', 'Nodes', 'NDOF',
           'Incs', 'Cutbks', 'CPU[s]', 'Wall[s]', 'ms/Inc', 'us/DOF*I'))
    lines.append(hdr_c)
    lines.append('-' * 108)
    for job in ordered:
        m = metrics_map[job]
        lines.append(
            '%-15s %8s %8s %8s %8s %7s %8s %8s %8s %9s %9s'
            % (
                job,
                _fmt(m['elements'], '%d'),
                _fmt(m['elements_inc'], '%d'),
                _fmt(m['nodes'], '%d'),
                _fmt(m['ndof'], '%d'),
                _fmt(m['increments'], '%d'),
                _fmt(m['cutbacks'], '%d'),
                _fmt(m['cpu_s'], '%.1f'),
                _fmt(m['wall_s'], '%.1f'),
                _fmt(m['cpu_ms_per_inc'], '%.1f'),
                _fmt(m['cpu_us_per_dof_inc'], '%.2f'),
            ))

    # Pairwise phenomenon comparisons
    lines.append('-' * 108)
    lines.append('KEY PHENOMENON & COMPUTATIONAL COMPARISONS:')

    def _pair(name, k1, k2):
        if k1 not in metrics_map or k2 not in metrics_map:
            return
        m1, m2 = metrics_map[k1], metrics_map[k2]
        lines.append('  [%s] %s vs %s:' % (name, k1, k2))
        if m1['k_eff'] and m2['k_eff']:
            dk = 100.0 * (m2['k_eff'] - m1['k_eff']) / m1['k_eff']
            lines.append('    k_eff: %.4f -> %.4f W/m/K (%+.2f%%)'
                         % (m1['k_eff'], m2['k_eff'], dk))
        if m1['tl_inc_max'] and m2['tl_inc_max']:
            lines.append('    Peak inclusion Tl: %.2f K (at %.2f ps) -> %.2f K (at %.2f ps)'
                         % (m1['tl_inc_max'], m1['t_tl_max_ps'] or 0.0,
                            m2['tl_inc_max'], m2['t_tl_max_ps'] or 0.0))
        if m1['tau_half_ps'] and m2['tau_half_ps']:
            ratio = m2['tau_half_ps'] / m1['tau_half_ps']
            lines.append('    Cooling half-time tau_1/2: %.1f ps -> %.1f ps (%.2fx)'
                         % (m1['tau_half_ps'], m2['tau_half_ps'], ratio))
        if m2['dt_kap_max'] is not None:
            lines.append('    Peak Kapitza jump dT_K: %.2f K (vs %.2f K)'
                         % (m2['dt_kap_max'], m1['dt_kap_max'] or 0.0))
        if m1['elements'] and m2['elements']:
            de = 100.0 * (m2['elements'] - m1['elements']) / float(m1['elements'])
            lines.append('    Elements: %d -> %d (%+d, %+.2f%%)'
                         % (m1['elements'], m2['elements'],
                            m2['elements'] - m1['elements'], de))
        if m1['ndof'] and m2['ndof']:
            dd = 100.0 * (m2['ndof'] - m1['ndof']) / float(m1['ndof'])
            lines.append('    NDOF: %d -> %d (%+d, %+.2f%%)'
                         % (m1['ndof'], m2['ndof'],
                            m2['ndof'] - m1['ndof'], dd))
        if m1['increments'] and m2['increments']:
            di = 100.0 * (m2['increments'] - m1['increments']) / float(m1['increments'])
            lines.append('    Increments: %d -> %d (%+d, %+.2f%%)'
                         % (m1['increments'], m2['increments'],
                            m2['increments'] - m1['increments'], di))
        if m1['cpu_s'] and m2['cpu_s']:
            dc = 100.0 * (m2['cpu_s'] - m1['cpu_s']) / m1['cpu_s']
            lines.append('    CPU time: %.1f s -> %.1f s (%+.1f s, %+.2f%%, %.2fx)'
                         % (m1['cpu_s'], m2['cpu_s'],
                            m2['cpu_s'] - m1['cpu_s'], dc, m2['cpu_s'] / m1['cpu_s']))
        if m1['cpu_ms_per_inc'] and m2['cpu_ms_per_inc']:
            dm = 100.0 * (m2['cpu_ms_per_inc'] - m1['cpu_ms_per_inc']) / m1['cpu_ms_per_inc']
            lines.append('    CPU per increment: %.1f -> %.1f ms/inc (%+.2f%%)'
                         % (m1['cpu_ms_per_inc'], m2['cpu_ms_per_inc'], dm))

    _pair('TTM vs Fourier (Perfect)', 'PHYS_FOUR_PERF', 'PHYS_TTM_PERF')
    _pair('TTM vs Fourier (Kapitza)', 'PHYS_FOUR_KAP', 'PHYS_TTM_KAP')
    _pair('Perfect vs Kapitza (TTM)', 'PHYS_TTM_PERF', 'PHYS_TTM_KAP')
    _pair('Perfect vs Kapitza (Fourier)', 'PHYS_FOUR_PERF', 'PHYS_FOUR_KAP')
    lines.append('=' * 108)

    report = '\n'.join(lines)
    print(report)
    with open(p['report'], 'w') as f:
        f.write(report + '\n')

    # Also write machine-readable CSV
    fields = [
        'job', 'use_ttm', 'use_kapitza', 'elements', 'elements_inc',
        'elements_mat', 'nodes', 'ndof', 'increments', 'inc_ttm',
        'inc_diff', 'inc_homog', 'cutbacks', 'completed', 'cpu_s', 'wall_s',
        'cpu_ms_per_inc', 'cpu_us_per_dof_inc', 'warnings', 'k_eff', 'k_ref',
        'k_err_pct', 'flux_bal_pct', 'te_max', 't_te_max_ps', 'ke_max',
        'tl_inc_max', 't_tl_max_ps', 't_int_mat_max', 'dt_kap_max',
        't_dt_kap_max_ps', 'undershoot_max', 'dt_au_spread_max', 'bl_drop_max',
        'tau_half_ps', 't_end_inc',
    ]
    with open(p['csv'], 'w') as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter=';')
        writer.writeheader()
        for job in ordered:
            writer.writerow(metrics_map[job])
    print('Saved report to %s and %s' % (p['report'], p['csv']))


# =====================================================================
#  STEP 2: PLOT FIGURES (run in standard Python 3 with matplotlib)
# =====================================================================
def plot_all(results_dir=RESULTS_DIR, show=True):
    """Generate all comparison figures from extracted_odb.json."""
    import matplotlib.pyplot as plt

    p = _paths(results_dir)
    if not os.path.exists(p['json']):
        raise IOError(
            'Missing %s. Run `abaqus python 08_plot_results.py --extract --dir %s` first.'
            % (p['json'], results_dir))

    with open(p['json'], 'r') as f:
        data = json.load(f)

    # Refresh plain-text logs (.dat, .msg, .sta, study_summary.csv) locally
    # if present in results_dir, so users don't have to re-run --extract
    # on the cluster just to pick up newly parsed mesh/NDOF/timing fields.
    summary_meta = load_study_summary(p['summary'])
    for job, jdata in data.items():
        if job in summary_meta and not jdata.get('meta'):
            jdata['meta'] = summary_meta[job]
        dat_path = os.path.join(results_dir, job + '.dat')
        if os.path.exists(dat_path):
            jdata['dat'] = parse_dat(dat_path)
        msg_path = os.path.join(results_dir, job + '.msg')
        if os.path.exists(msg_path):
            jdata['msg'] = parse_msg(msg_path)
        sta_path = os.path.join(results_dir, job + '.sta')
        if os.path.exists(sta_path):
            jdata['sta'] = parse_sta(sta_path)

    # Infer parameters from first available job metadata
    params = dict(DEFAULT_PARAMS)
    for jv in data.values():
        m = jv.get('meta', {})
        if 'R_nm' in m:
            params['R_nm'] = m['R_nm']
        if 'f_vol' in m:
            params['f_vol'] = m['f_vol']
        break

    bench = analytical_benchmarks(params)
    metrics_map = {
        job: compute_job_metrics(job, jdata, bench, params['T_ini'])
        for job, jdata in data.items()
    }
    write_comparison_report(metrics_map, bench, results_dir=results_dir)

    # Consistent styles for the 4 physics cases
    phys_order = [
        'PHYS_TTM_PERF',
        'PHYS_FOUR_PERF',
        'PHYS_TTM_KAP',
        'PHYS_FOUR_KAP',
    ]
    styles = {
        'PHYS_TTM_PERF':  dict(color='#1f77b4', ls='-',  label='TTM + Perfect'),
        'PHYS_FOUR_PERF': dict(color='#ff7f0e', ls='--', label='Fourier + Perfect'),
        'PHYS_TTM_KAP':   dict(color='#2ca02c', ls='-',  label='TTM + Kapitza'),
        'PHYS_FOUR_KAP':  dict(color='#d62728', ls='--', label='Fourier + Kapitza'),
    }

    # -----------------------------------------------------------------
    # FIG 1: Mesh Convergence (k_eff, relative error, peak Tl & CPU)
    # -----------------------------------------------------------------
    mesh_jobs = sorted(
        [(k, v) for k, v in data.items() if k.startswith('MESH_D')],
        key=lambda kv: metrics_map[kv[0]]['elements'] or 0)
    if mesh_jobs:
        nels = [metrics_map[k]['elements'] or 0 for k, _ in mesh_jobs]
        keffs = [metrics_map[k]['k_eff'] or 0.0 for k, _ in mesh_jobs]
        tlmax = [metrics_map[k]['tl_inc_max'] or 0.0 for k, _ in mesh_jobs]
        cpus = [metrics_map[k]['cpu_s'] or 0.0 for k, _ in mesh_jobs]
        k_finest = keffs[-1] if keffs[-1] > 0 else 1.0
        rel_err = [100.0 * abs(k - k_finest) / k_finest for k in keffs]

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))

        ax1.plot(nels, keffs, 'o-', color='tab:blue', lw=2, label=r'FEM $k_{\mathrm{eff}}$')
        ax1.axhline(bench['k_mg'], color='black', ls=':', lw=1.5,
                    label=r'Maxwell-Garnett (%.4f)' % bench['k_mg'])
        ax1.set_xlabel('Number of Elements')
        ax1.set_ylabel(r'$k_{\mathrm{eff}}$ [W/m/K]', color='tab:blue')
        ax1.grid(True, alpha=0.3)
        ax1b = ax1.twinx()
        ax1b.plot(nels, rel_err, '^--', color='tab:purple', lw=1.5,
                  label='Rel. diff vs finest [%]')
        ax1b.set_ylabel('Rel. diff vs finest [%]', color='tab:purple')
        h1, l1 = ax1.get_legend_handles_labels()
        h2, l2 = ax1b.get_legend_handles_labels()
        ax1.legend(h1 + h2, l1 + l2, loc='best', fontsize=8)
        ax1.set_title('Mesh Convergence: $k_{\\mathrm{eff}}$')

        ax2.plot(nels, tlmax, 'o-', color='tab:green', lw=2, label=r'Peak $T_l$ [K]')
        ax2.set_xlabel('Number of Elements')
        ax2.set_ylabel(r'Peak Inclusion $T_l$ [K]', color='tab:green')
        ax2.grid(True, alpha=0.3)
        ax2b = ax2.twinx()
        ax2b.plot(nels, cpus, 's--', color='tab:red', lw=1.8, label='CPU Time [s]')
        ax2b.set_ylabel('CPU Time [s]', color='tab:red')
        h1, l1 = ax2.get_legend_handles_labels()
        h2, l2 = ax2b.get_legend_handles_labels()
        ax2.legend(h1 + h2, l1 + l2, loc='best', fontsize=8)
        ax2.set_title('Mesh Convergence: Peak $T_l$ & CPU Cost')

        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig1_mesh_convergence.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG 2: Physics Comparison — k_eff vs Analytical MG & HJ
    # -----------------------------------------------------------------
    phys_present = [k for k in phys_order if k in data]
    if phys_present:
        fig, ax = plt.subplots(figsize=(8, 4.8))
        vals = [metrics_map[k]['k_eff'] or 0.0 for k in phys_present]
        colors = [styles[k]['color'] for k in phys_present]
        labels = [styles[k]['label'] for k in phys_present]
        bars = ax.bar(labels, vals, color=colors, alpha=0.85, edgecolor='black')

        ax.axhline(bench['k_mg'], color='#1f77b4', ls='--', lw=1.6,
                   label='Maxwell-Garnett / Mori-Tanaka (Perfect): %.4f' % bench['k_mg'])
        ax.axhline(bench['k_hj'], color='#2ca02c', ls=':', lw=1.8,
                   label='Hasselman-Johnson (Kapitza): %.4f' % bench['k_hj'])

        for bar, k in zip(bars, phys_present):
            v = bar.get_height()
            err = metrics_map[k]['k_err_pct']
            txt = '%.4f\n(%+.1f%%)' % (v, err) if err is not None else '%.4f' % v
            ax.text(bar.get_x() + bar.get_width() / 2.0, v, txt,
                    ha='center', va='bottom', fontsize=8.5)

        ax.set_ylabel(r'$k_{\mathrm{eff}}$ [W/m/K]')
        ax.set_title('Effective Conductivity: FEM vs. Analytical Homogenization')
        ax.set_ylim(0, max(vals + [bench['k_mg']]) * 1.18)
        ax.grid(True, axis='y', alpha=0.3)
        ax.legend(loc='lower right', fontsize=8.5)
        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig2_physics_keff.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG 3: TTM vs. Fourier Ultrafast Dynamics (TTM step: 0 - 50 ps)
    # -----------------------------------------------------------------
    if phys_present:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8))

        # Left: Electron Te(t) (dotted/secondary) and Lattice Tl(t)
        ax1_e = ax1.twinx()
        for k in phys_present:
            st = styles[k]
            sframes = data[k]['steps'].get('TTM', [])
            if not sframes:
                continue
            ts = [fr['time'] for fr in sframes]
            tl = [fr['t_inc_mean'] for fr in sframes]
            ax1.plot(ts, tl, color=st['color'], ls=st['ls'], lw=2.0,
                     label=st['label'] + r' ($T_l$)')
            te = [fr['te_mean'] for fr in sframes]
            if any(v is not None for v in te):
                ax1_e.plot(ts, te, color=st['color'], ls=':', lw=1.6,
                           alpha=0.85, label=st['label'] + r' ($T_e$)')

        ax1.set_xlabel('Time $t$ [ps]')
        ax1.set_ylabel(r'Inclusion Lattice Temp $T_l$ [K]')
        ax1_e.set_ylabel(r'Electron Temp $T_e$ [K] (dotted)', color='dimgray')
        ax1.set_title('Ultrafast Heating: TTM Lag vs. Fourier (0–50 ps)')
        ax1.grid(True, alpha=0.3)
        h1, l1 = ax1.get_legend_handles_labels()
        h2, l2 = ax1_e.get_legend_handles_labels()
        ax1.legend(h1 + h2, l1 + l2, loc='best', fontsize=7.5)

        # Right: Dynamic electron conductivity k_e(t) & e-ph coupling G(Te-Tl)
        ax2_g = ax2.twinx()
        has_sdv = False
        for k in ('PHYS_TTM_PERF', 'PHYS_TTM_KAP'):
            if k not in data:
                continue
            st = styles[k]
            sframes = data[k]['steps'].get('TTM', [])
            ts = [fr['time'] for fr in sframes]
            ke = [fr['ke_mean'] for fr in sframes]
            gep = [fr['g_ep_mean'] for fr in sframes]
            if any(v is not None for v in ke):
                has_sdv = True
                ax2.plot(ts, ke, color=st['color'], ls='-', lw=2.0,
                         label=st['label'] + r' ($k_e$)')
            if any(v is not None for v in gep):
                ax2_g.plot(ts, gep, color=st['color'], ls='--', lw=1.5,
                           alpha=0.8, label=st['label'] + r' ($G(T_e-T_l)$)')

        ax2.set_xlabel('Time $t$ [ps]')
        ax2.set_ylabel(r'Dynamic Electron Conductivity $k_e$ [W/m/K]')
        ax2_g.set_ylabel(r'e-ph Transfer $G(T_e-T_l)$ [internal]')
        ax2.set_title('TTM Non-Equilibrium State Variables (SDV2 & SDV4)')
        ax2.grid(True, alpha=0.3)
        if has_sdv:
            h1, l1 = ax2.get_legend_handles_labels()
            h2, l2 = ax2_g.get_legend_handles_labels()
            ax2.legend(h1 + h2, l1 + l2, loc='best', fontsize=7.5)

        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig3_ttm_vs_fourier.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG 4: Perfect vs. Kapitza Confinement & Interfacial Jump (Log Time)
    # -----------------------------------------------------------------
    if phys_present:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8))

        for k in phys_present:
            st = styles[k]
            frames = _stitch_transient(data[k])
            if not frames:
                continue
            ts = [max(fr['time_total'], 1e-2) for fr in frames]
            t_inc = [fr['t_inc_mean'] for fr in frames]
            t_mat_i = [fr['t_int_mat'] for fr in frames]
            dt_k = [fr['dt_kapitza'] if fr['dt_kapitza'] is not None else 0.0
                    for fr in frames]

            ax1.semilogx(ts, t_inc, color=st['color'], ls=st['ls'], lw=2.0,
                         label=st['label'] + ' (Inc)')
            ax1.semilogx(ts, t_mat_i, color=st['color'], ls=':', lw=1.3,
                         alpha=0.75)
            ax2.semilogx(ts, dt_k, color=st['color'], ls=st['ls'], lw=2.0,
                         label=st['label'])

        ax1.axvline(50.0, color='gray', ls='-.', lw=1.0, alpha=0.7,
                    label='TTM -> DIFFUSION (50 ps)')
        ax1.set_xlabel('Total Time $t$ [ps] (log scale)')
        ax1.set_ylabel('Temperature $T_l$ [K]')
        ax1.set_title('Thermal Confinement: Inclusion (solid/dash) vs. Matrix Int. (dotted)')
        ax1.grid(True, which='both', alpha=0.3)
        ax1.legend(loc='best', fontsize=8)

        ax2.axvline(50.0, color='gray', ls='-.', lw=1.0, alpha=0.7,
                    label='TTM -> DIFFUSION (50 ps)')
        ax2.set_xlabel('Total Time $t$ [ps] (log scale)')
        ax2.set_ylabel(r'Interfacial Jump $\Delta T_K = T_{\mathrm{inc}}(R^-) - T_{\mathrm{mat}}(R^+)$ [K]')
        ax2.set_title('Kapitza Temperature Jump Evolution')
        ax2.grid(True, which='both', alpha=0.3)
        ax2.legend(loc='best', fontsize=8)

        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig4_kapitza_confinement.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG 5: Phase-Separated Centerline Spatial Profiles (TTM & DIFFUSION)
    # -----------------------------------------------------------------
    for target in ('PHYS_TTM_PERF', 'PHYS_TTM_KAP'):
        if target not in data:
            continue
        lc = data[target]['lc']
        r_nm = data[target].get('r_nm', params['R_nm'])
        x_lo, x_hi = lc / 2.0 - r_nm, lc / 2.0 + r_nm

        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
        cmap = plt.cm.viridis
        for ax, sname in zip(axes, ('TTM', 'DIFFUSION')):
            frames = data[target]['steps'].get(sname, [])
            if not frames:
                continue
            idxs = sorted(set([0, len(frames) // 4, len(frames) // 2,
                               3 * len(frames) // 4, len(frames) - 1]))
            ax.axvspan(x_lo, x_hi, color='gold', alpha=0.15, label='Au Inclusion')
            ax.axhline(params['T_ini'], color='black', ls=':', lw=1.0, alpha=0.7)
            for j, idx in enumerate(idxs):
                fr = frames[idx]
                col = cmap(float(j) / max(len(idxs) - 1, 1))
                p_inc = fr.get('profile_inc', [])
                p_mat = fr.get('profile_mat', [])
                # Split matrix profile into left (x <= mid) and right (x >= mid)
                p_mat_l = [p for p in p_mat if p[0] <= lc / 2.0]
                p_mat_r = [p for p in p_mat if p[0] >= lc / 2.0]
                lbl = 't = %.2g ps' % fr['time_total']
                if p_inc:
                    ax.plot([p[0] for p in p_inc], [p[1] for p in p_inc],
                            color=col, lw=2.2, label=lbl)
                if p_mat_l:
                    ax.plot([p[0] for p in p_mat_l], [p[1] for p in p_mat_l],
                            color=col, lw=1.8, ls='-')
                if p_mat_r:
                    ax.plot([p[0] for p in p_mat_r], [p[1] for p in p_mat_r],
                            color=col, lw=1.8, ls='-')
            ax.set_title('%s (%s)' % (target, sname))
            ax.set_xlabel('x [nm]')
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc='best')
        axes[0].set_ylabel(r'Lattice Temperature $T_l$ [K]')
        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig5_spatial_%s.png' % target), dpi=200)

    # -----------------------------------------------------------------
    # FIG 6: Steady-State HOMOG_X Centerline Profile (Kapitza Jump)
    # -----------------------------------------------------------------
    homog_jobs = [k for k in phys_present if data[k].get('homog_profile_mat')]
    if homog_jobs:
        lc = data[homog_jobs[0]]['lc']
        r_nm = data[homog_jobs[0]].get('r_nm', params['R_nm'])
        fig, ax = plt.subplots(figsize=(8, 4.6))
        ax.axvspan(lc / 2.0 - r_nm, lc / 2.0 + r_nm, color='gold', alpha=0.15,
                   label='Au Inclusion')
        for k in homog_jobs:
            st = styles[k]
            p_inc = data[k].get('homog_profile_inc', [])
            p_mat = data[k].get('homog_profile_mat', [])
            p_mat_l = [p for p in p_mat if p[0] <= lc / 2.0]
            p_mat_r = [p for p in p_mat if p[0] >= lc / 2.0]
            if p_mat_l:
                ax.plot([p[0] for p in p_mat_l], [p[1] for p in p_mat_l],
                        color=st['color'], ls=st['ls'], lw=2.0, label=st['label'])
            if p_inc:
                ax.plot([p[0] for p in p_inc], [p[1] for p in p_inc],
                        color=st['color'], ls=st['ls'], lw=2.4)
            if p_mat_r:
                ax.plot([p[0] for p in p_mat_r], [p[1] for p in p_mat_r],
                        color=st['color'], ls=st['ls'], lw=2.0)
        ax.set_xlabel('x [nm]')
        ax.set_ylabel('Steady-State Temperature $T$ [K]')
        ax.set_title('HOMOG_X Centerline Profile: Inclusion Isotherm & Kapitza Jump')
        ax.grid(True, alpha=0.3)
        ax.legend(loc='best', fontsize=8.5)
        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig6_homog_x_profile.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG 7: Computational Cost Comparison (Elements, NDOF, CPU, Incs)
    # -----------------------------------------------------------------
    if phys_present:
        fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
        labels = [styles[k]['label'] for k in phys_present]
        colors = [styles[k]['color'] for k in phys_present]
        xs = list(range(len(phys_present)))

        # (a) Elements & NDOF
        ax = axes[0]
        nels = [metrics_map[k]['elements'] or 0 for k in phys_present]
        ndofs = [metrics_map[k]['ndof'] or 0 for k in phys_present]
        w = 0.36
        b1 = ax.bar([i - w / 2.0 for i in xs], nels, width=w,
                    color=colors, alpha=0.85, edgecolor='black', label='Elements')
        b2 = ax.bar([i + w / 2.0 for i in xs], ndofs, width=w,
                    color=colors, alpha=0.40, edgecolor='black', hatch='//',
                    label='NDOF')
        for bar in list(b1) + list(b2):
            v = bar.get_height()
            if v > 0:
                ax.text(bar.get_x() + bar.get_width() / 2.0, v, '%d' % v,
                        ha='center', va='bottom', fontsize=7.5, rotation=20)
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, rotation=18, ha='right', fontsize=8.5)
        ax.set_ylabel('Count')
        ax.set_title('Model Size: Elements & NDOF')
        ax.set_ylim(0, max(nels + ndofs + [1]) * 1.22)
        ax.grid(True, axis='y', alpha=0.3)
        ax.legend(fontsize=8)

        # (b) CPU & Wallclock Time
        ax = axes[1]
        cpus = [metrics_map[k]['cpu_s'] or 0.0 for k in phys_present]
        bars = ax.bar(xs, cpus, color=colors, alpha=0.85, edgecolor='black')
        for bar, k in zip(bars, phys_present):
            v = bar.get_height()
            ms_i = metrics_map[k]['cpu_ms_per_inc']
            lbl = '%.0f s\n(%.0f ms/inc)' % (v, ms_i) if ms_i else '%.0f s' % v
            ax.text(bar.get_x() + bar.get_width() / 2.0, v, lbl,
                    ha='center', va='bottom', fontsize=8)
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, rotation=18, ha='right', fontsize=8.5)
        ax.set_ylabel('Total CPU Time [s]')
        ax.set_title('Calculation Time (CPU)')
        ax.set_ylim(0, max(cpus + [1.0]) * 1.22)
        ax.grid(True, axis='y', alpha=0.3)

        # (c) Solver Increments
        ax = axes[2]
        incs = [metrics_map[k]['increments'] or 0 for k in phys_present]
        bars = ax.bar(xs, incs, color=colors, alpha=0.85, edgecolor='black')
        for bar, k in zip(bars, phys_present):
            v = bar.get_height()
            cb = metrics_map[k]['cutbacks'] or 0
            lbl = '%d\n(%d cutbks)' % (v, cb) if cb else '%d' % v
            ax.text(bar.get_x() + bar.get_width() / 2.0, v, lbl,
                    ha='center', va='bottom', fontsize=8)
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, rotation=18, ha='right', fontsize=8.5)
        ax.set_ylabel('Completed Increments')
        ax.set_title('Solver Effort (Increments)')
        ax.set_ylim(0, max(incs + [1]) * 1.22)
        ax.grid(True, axis='y', alpha=0.3)

        fig.tight_layout()
        plt.savefig(os.path.join(results_dir, 'fig7_computational_cost.png'), dpi=200)

    print('All figures saved to %s/' % results_dir)
    if show:
        plt.show()
    plt.close('all')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Post-process & visualize 07_single_inclusion_study.py results.')
    parser.add_argument('--dir', default=RESULTS_DIR,
                        help='Directory containing .odb/.dat/.msg/.sta files (default: results)')
    parser.add_argument('--extract', action='store_true',
                        help='Extract ODBs to JSON (run with abaqus python)')
    parser.add_argument('--plot', action='store_true',
                        help='Analyze and plot extracted results with matplotlib')
    parser.add_argument('--no-show', action='store_true',
                        help='Save figures without opening interactive plot windows')
    args = parser.parse_args()
    if args.extract:
        extract_odb_data(results_dir=args.dir)
    if args.plot:
        plot_all(results_dir=args.dir, show=not args.no_show)
