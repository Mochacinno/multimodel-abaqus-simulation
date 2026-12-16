# -*- coding: utf-8 -*-
"""
12 - Extraction, Quantitative Comparison & Visualization for Lumped-Capacitance
     (DC3D4 Uniform) and Interface-Refined (DC3D4 Refined) Studies vs. DC3D10.

Two-step workflow (Abaqus Python often lacks matplotlib):
  1) abaqus python 12_analyze_lumped_refinement.py --extract \
         --dirs results_dc3d4 results_dc3d4_refined \
         [--baseline-dir results] [--out-dir results_analysis]
  2) python3 12_analyze_lumped_refinement.py --plot \
         [--out-dir results_analysis] [--baseline-csv path/to/comparison_summary.csv] [--no-show]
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
import shutil
import tempfile
import textwrap

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PRI_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, '..', '..'))
DEFAULT_DIRS = ['results_dc3d4', 'results_dc3d4_moderate', 'results_dc3d4_refined']
DEFAULT_OUT_DIR = 'results_analysis'
JSON_NAME = 'extracted_lumped_refinement.json'
REPORT_NAME = 'lumped_refinement_report.txt'
CSV_NAME = 'lumped_refinement_summary.csv'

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

REGIME_ORDER = ('TTM_PERF', 'FOUR_PERF', 'TTM_KAP', 'FOUR_KAP')
REGIME_LABELS = {
    'TTM_PERF':  'TTM + Perfect',
    'FOUR_PERF': 'Fourier + Perfect',
    'TTM_KAP':   'TTM + Kapitza',
    'FOUR_KAP':  'Fourier + Kapitza',
}
DISC_ORDER = ('DC3D10', 'DC3D4_UNIFORM', 'DC3D4_MODERATE', 'DC3D4_REFINED')
DISC_LABELS = {
    'DC3D10':         'DC3D10 (Consistent)',
    'DC3D4_UNIFORM':  'DC3D4 (Lumped Uniform)',
    'DC3D4_MODERATE': 'DC3D4 (Lumped Moderate)',
    'DC3D4_REFINED':  'DC3D4 (Lumped Refined)',
}
DISC_STYLES = {
    'DC3D10':         dict(color='#7f7f7f', ls='--', marker='s', lw=2.0),
    'DC3D4_UNIFORM':  dict(color='#1f77b4', ls='-.', marker='o', lw=2.0),
    'DC3D4_MODERATE': dict(color='#2ca02c', ls='-',  marker='D', lw=2.1),
    'DC3D4_REFINED':  dict(color='#d62728', ls='-',  marker='^', lw=2.2),
}


# =====================================================================
#  LOG & METADATA PARSERS
# =====================================================================
def _open_text(path):
    return io.open(path, 'r', encoding='latin-1', errors='replace')


def parse_sta(sta_path):
    info = {'completed': False, 'increments': 0, 'cutbacks': 0, 'inc_by_step': {}}
    if not os.path.exists(sta_path):
        return info
    with _open_text(sta_path) as f:
        for line in f:
            if 'COMPLETED SUCCESSFULLY' in line:
                info['completed'] = True
            m = re.match(r'^\s*(\d+)\s+(\d+)\s+(\d+)(U?)\s+', line)
            if m:
                step_num = int(m.group(1))
                if m.group(4) == 'U':
                    info['cutbacks'] += 1
                else:
                    info['increments'] += 1
                    key = str(step_num)
                    info['inc_by_step'][key] = info['inc_by_step'].get(key, 0) + 1
    return info


def parse_msg(msg_path):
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
    info = {'nodes': None, 'elements': None, 'ndof': None, 'cpu_s': None, 'wall_s': None}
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
    meta = {}
    if not os.path.exists(csv_path):
        return meta
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f, delimiter=';')
        for row in reader:
            job = (row.get('job') or '').strip()
            if not job:
                continue
            entry = {
                'div': int(row['div']) if row.get('div') else None,
                'use_ttm': bool(int(row['use_ttm'])) if row.get('use_ttm') else None,
                'use_kapitza': bool(int(row['use_kapitza'])) if row.get('use_kapitza') else None,
                'R_nm': float(row['R_nm']) if row.get('R_nm') else DEFAULT_PARAMS['R_nm'],
                'f_vol': float(row['f_vol']) if row.get('f_vol') else DEFAULT_PARAMS['f_vol'],
                'Lc_nm': float(row['Lc_nm']) if row.get('Lc_nm') else None,
                'n_elements': int(row['n_elements']) if row.get('n_elements') else None,
                't_diff_s': float(row['t_diff_s']) if row.get('t_diff_s') else None,
            }
            if row.get('elem_type'):
                entry['elem_type'] = row['elem_type'].strip()
            if row.get('mesh_strategy'):
                entry['mesh_strategy'] = row['mesh_strategy'].strip()
            if row.get('h_int_nm'):
                entry['h_int_nm'] = float(row['h_int_nm'])
            if row.get('n_nodes'):
                entry['n_nodes'] = int(row['n_nodes'])
            meta[job] = entry
    return meta


def classify_job(job_name, meta=None):
    """Return (discretization, physics_regime) for a job name."""
    meta = meta or {}
    u = job_name.upper()
    if u.startswith('REF_'):
        disc = 'DC3D4_REFINED'
    elif u.startswith('MOD_'):
        disc = 'DC3D4_MODERATE'
    elif u.startswith('LIN_'):
        disc = 'DC3D4_UNIFORM'
    elif u.startswith('PHYS_') or u.startswith('MESH_'):
        disc = 'DC3D10'
    elif meta.get('mesh_strategy') == 'refined_interface':
        disc = 'DC3D4_REFINED'
    elif meta.get('mesh_strategy') == 'moderate_interface':
        disc = 'DC3D4_MODERATE'
    elif meta.get('elem_type') == 'DC3D4':
        disc = 'DC3D4_UNIFORM'
    else:
        disc = 'DC3D10'

    if 'TTM' in u and 'KAP' in u:
        reg = 'TTM_KAP'
    elif 'TTM' in u and 'PERF' in u:
        reg = 'TTM_PERF'
    elif 'FOUR' in u and 'KAP' in u:
        reg = 'FOUR_KAP'
    elif 'FOUR' in u and 'PERF' in u:
        reg = 'FOUR_PERF'
    else:
        use_ttm = meta.get('use_ttm', True)
        use_kap = meta.get('use_kapitza', False)
        reg = ('TTM_' if use_ttm else 'FOUR_') + ('KAP' if use_kap else 'PERF')
    return disc, reg


# =====================================================================
#  STEP 1: EXTRACT FROM ODBs (run inside `abaqus python`)
# =====================================================================
def _scalar_val(val):
    if hasattr(val.data, '__len__'):
        return float(val.data[0])
    return float(val.data)


def _classify_surface_and_line_nodes(node_coords, inc_nodes, mat_nodes, lc, mid, r_nm):
    """Classify interface, far-field, center, and centerline nodes cleanly.
    - Conforming (Perfect) meshes share interface nodes (inc_nodes & mat_nodes),
      avoiding interior bone-node contamination on fine meshes.
    - Non-conforming (Kapitza) meshes use tight radial tolerance (0.25 nm for R=25)
      to select true surface nodes on r = R_NM only.
    """
    tol_line = max(lc * 0.045, r_nm * 0.12)
    shared_int = inc_nodes & mat_nodes

    center_key = None
    best_r = 1e30
    far_mat = set()
    line_inc = set()
    line_mat = set()
    radii = {}

    for key, (x, y, z) in node_coords.items():
        dx, dy, dz = x - mid, y - mid, z - mid
        r = math.sqrt(dx * dx + dy * dy + dz * dz)
        radii[key] = r

        in_inc = key in inc_nodes
        in_mat = key in mat_nodes

        if in_inc and r < best_r:
            best_r = r
            center_key = key

        if in_mat and (not in_inc) and r >= 0.45 * lc:
            far_mat.add(key)

        if abs(dy) <= tol_line and abs(dz) <= tol_line:
            if in_inc:
                line_inc.add(key)
            if in_mat:
                line_mat.add(key)

    if shared_int:
        int_inc = set(shared_int)
        int_mat = set(shared_int)
    else:
        tol_int = min(max(r_nm * 0.01, 0.15), 0.35)
        int_inc = set(k for k in inc_nodes if abs(radii[k] - r_nm) <= tol_int)
        int_mat = set(k for k in mat_nodes if abs(radii[k] - r_nm) <= tol_int)
        if not int_inc or not int_mat:
            tol_fb = 0.6
            if not int_inc:
                int_inc = set(k for k in inc_nodes if abs(radii[k] - r_nm) <= tol_fb)
            if not int_mat:
                int_mat = set(k for k in mat_nodes if abs(radii[k] - r_nm) <= tol_fb)

    return {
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


def _index_odb_geometry(odb, r_nm):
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

    if not inc_nodes and not mat_nodes:
        for key in node_coords.keys():
            iname = key[0].upper()
            if 'INCLUSION' in iname or 'SPHERE' in iname:
                inc_nodes.add(key)
            else:
                mat_nodes.add(key)

    return lc, mid, _classify_surface_and_line_nodes(
        node_coords, inc_nodes, mat_nodes, lc, mid, r_nm)


def _extract_sdv_stats(frame, sdv_name):
    if sdv_name not in frame.fieldOutputs.keys():
        return None, None
    fo = frame.fieldOutputs[sdv_name]
    try:
        blocks = getattr(fo, 'bulkDataBlocks', None)
        if blocks:
            total_sum = 0.0
            total_cnt = 0
            max_val = None
            for blk in blocks:
                arr = getattr(blk, 'data', None)
                if arr is None or arr.size == 0:
                    continue
                total_sum += float(arr.sum())
                total_cnt += int(arr.size)
                bmax = float(arr.max())
                if max_val is None or bmax > max_val:
                    max_val = bmax
            if total_cnt > 0:
                return total_sum / float(total_cnt), max_val
    except Exception:
        pass

    vals = [_scalar_val(v) for v in fo.values]
    if not vals:
        return None, None
    return sum(vals) / float(len(vals)), max(vals)


def _finalize_nt_stats(inc_sum, inc_cnt, inc_min, inc_max,
                       mat_sum, mat_cnt, mat_min, mat_max,
                       ii_sum, ii_cnt, im_sum, im_cnt,
                       far_sum, far_cnt, t_center, prof_inc, prof_mat):
    prof_inc.sort(key=lambda p: p[0])
    prof_mat.sort(key=lambda p: p[0])

    t_inc_mean = (inc_sum / float(inc_cnt)) if inc_cnt > 0 else None
    t_mat_mean = (mat_sum / float(mat_cnt)) if mat_cnt > 0 else None
    t_ii = (ii_sum / float(ii_cnt)) if ii_cnt > 0 else None
    t_im = (im_sum / float(im_cnt)) if im_cnt > 0 else None
    t_far = (far_sum / float(far_cnt)) if far_cnt > 0 else None

    dt_kap = (t_ii - t_im) if (t_ii is not None and t_im is not None) else None
    dt_inc_spread = (inc_max - inc_min) if (inc_max is not None and inc_min is not None) else None
    t_mat_bl_drop = (t_im - t_far) if (t_im is not None and t_far is not None) else None

    return {
        't_inc_mean': t_inc_mean,
        't_inc_min': inc_min,
        't_inc_max': inc_max,
        'dt_inc_spread': dt_inc_spread,
        't_inc_center': t_center,
        't_mat_mean': t_mat_mean,
        't_mat_min': mat_min,
        't_mat_max': mat_max,
        't_mat_far': t_far,
        't_int_inc': t_ii,
        't_int_mat': t_im,
        't_mat_bl_drop': t_mat_bl_drop,
        'dt_kapitza': dt_kap,
        'profile_inc': prof_inc,
        'profile_mat': prof_mat,
    }


def _extract_frame_nt(frame, geom):
    if 'NT11' not in frame.fieldOutputs.keys():
        return None

    fo = frame.fieldOutputs['NT11']
    coords = geom['coords']
    inc_nodes = geom['inc_nodes']
    mat_nodes = geom['mat_nodes']
    int_inc = geom['int_inc']
    int_mat = geom['int_mat']
    far_mat = geom['far_mat']
    center_key = geom['center_key']
    line_inc = geom['line_inc']
    line_mat = geom['line_mat']

    # Fast vectorized path via Abaqus bulkDataBlocks + NumPy
    try:
        blocks = getattr(fo, 'bulkDataBlocks', None)
        if blocks:
            import numpy as np
            cache = geom.setdefault('_blk_cache', {})

            inc_sum = mat_sum = ii_sum = im_sum = far_sum = 0.0
            inc_cnt = mat_cnt = ii_cnt = im_cnt = far_cnt = 0
            inc_min = inc_max = mat_min = mat_max = t_center = None
            prof_inc = []
            prof_mat = []
            used_blocks = False

            for blk in blocks:
                inst = getattr(blk, 'instance', None)
                inst_name = inst.name if inst is not None else None
                labels_arr = getattr(blk, 'nodeLabels', None)
                data_arr = getattr(blk, 'data', None)
                if not inst_name or labels_arr is None or data_arr is None or data_arr.size == 0:
                    continue
                used_blocks = True
                lkey = labels_arr.tobytes() if hasattr(labels_arr, 'tobytes') else labels_arr.tostring()
                ckey = (inst_name, lkey)
                entry = cache.get(ckey)
                if entry is None:
                    i_inc, i_mat, i_ii, i_im, i_far = [], [], [], [], []
                    i_center = None
                    li_pairs, lm_pairs = [], []
                    for idx, lbl in enumerate(labels_arr.tolist()):
                        key = (inst_name, int(lbl))
                        if key in inc_nodes:
                            i_inc.append(idx)
                        if key in mat_nodes:
                            i_mat.append(idx)
                        if key in int_inc:
                            i_ii.append(idx)
                        if key in int_mat:
                            i_im.append(idx)
                        if key in far_mat:
                            i_far.append(idx)
                        if key == center_key:
                            i_center = idx
                        if key in line_inc:
                            li_pairs.append((coords[key][0], idx))
                        if key in line_mat:
                            lm_pairs.append((coords[key][0], idx))
                    li_pairs.sort(key=lambda p: p[0])
                    lm_pairs.sort(key=lambda p: p[0])
                    entry = {
                        'inc': np.array(i_inc, dtype=np.int32),
                        'mat': np.array(i_mat, dtype=np.int32),
                        'int_inc': np.array(i_ii, dtype=np.int32),
                        'int_mat': np.array(i_im, dtype=np.int32),
                        'far': np.array(i_far, dtype=np.int32),
                        'center': i_center,
                        'line_inc_x': [round(p[0], 3) for p in li_pairs],
                        'line_inc_idx': np.array([p[1] for p in li_pairs], dtype=np.int32),
                        'line_mat_x': [round(p[0], 3) for p in lm_pairs],
                        'line_mat_idx': np.array([p[1] for p in lm_pairs], dtype=np.int32),
                    }
                    cache[ckey] = entry

                arr = data_arr[:, 0] if data_arr.ndim == 2 else data_arr.ravel()
                if entry['inc'].size > 0:
                    sub = arr[entry['inc']]
                    inc_sum += float(sub.sum())
                    inc_cnt += int(sub.size)
                    smin, smax = float(sub.min()), float(sub.max())
                    inc_min = smin if (inc_min is None or smin < inc_min) else inc_min
                    inc_max = smax if (inc_max is None or smax > inc_max) else inc_max
                if entry['mat'].size > 0:
                    sub = arr[entry['mat']]
                    mat_sum += float(sub.sum())
                    mat_cnt += int(sub.size)
                    smin, smax = float(sub.min()), float(sub.max())
                    mat_min = smin if (mat_min is None or smin < mat_min) else mat_min
                    mat_max = smax if (mat_max is None or smax > mat_max) else mat_max
                if entry['int_inc'].size > 0:
                    sub = arr[entry['int_inc']]
                    ii_sum += float(sub.sum())
                    ii_cnt += int(sub.size)
                if entry['int_mat'].size > 0:
                    sub = arr[entry['int_mat']]
                    im_sum += float(sub.sum())
                    im_cnt += int(sub.size)
                if entry['far'].size > 0:
                    sub = arr[entry['far']]
                    far_sum += float(sub.sum())
                    far_cnt += int(sub.size)
                if entry['center'] is not None:
                    t_center = float(arr[entry['center']])
                if entry['line_inc_idx'].size > 0:
                    ys = arr[entry['line_inc_idx']].tolist()
                    prof_inc.extend(
                        (x, round(float(y), 4)) for x, y in zip(entry['line_inc_x'], ys))
                if entry['line_mat_idx'].size > 0:
                    ys = arr[entry['line_mat_idx']].tolist()
                    prof_mat.extend(
                        (x, round(float(y), 4)) for x, y in zip(entry['line_mat_x'], ys))

            if used_blocks:
                return _finalize_nt_stats(
                    inc_sum, inc_cnt, inc_min, inc_max,
                    mat_sum, mat_cnt, mat_min, mat_max,
                    ii_sum, ii_cnt, im_sum, im_cnt,
                    far_sum, far_cnt, t_center, prof_inc, prof_mat)
    except Exception:
        pass

    # Fallback path via Python FieldValue objects
    inc_sum = mat_sum = ii_sum = im_sum = far_sum = 0.0
    inc_cnt = mat_cnt = ii_cnt = im_cnt = far_cnt = 0
    inc_min = inc_max = mat_min = mat_max = t_center = None
    prof_inc = []
    prof_mat = []

    for val in fo.values:
        inst_name = val.instance.name if val.instance else None
        if not inst_name:
            continue
        key = (inst_name, val.nodeLabel)
        temp = _scalar_val(val)

        if key in inc_nodes:
            inc_sum += temp
            inc_cnt += 1
            inc_min = temp if (inc_min is None or temp < inc_min) else inc_min
            inc_max = temp if (inc_max is None or temp > inc_max) else inc_max
        if key in mat_nodes:
            mat_sum += temp
            mat_cnt += 1
            mat_min = temp if (mat_min is None or temp < mat_min) else mat_min
            mat_max = temp if (mat_max is None or temp > mat_max) else mat_max
        if key in int_inc:
            ii_sum += temp
            ii_cnt += 1
        if key in int_mat:
            im_sum += temp
            im_cnt += 1
        if key in far_mat:
            far_sum += temp
            far_cnt += 1
        if key == center_key:
            t_center = temp
        if key in line_inc:
            prof_inc.append((round(coords[key][0], 3), round(temp, 4)))
        if key in line_mat:
            prof_mat.append((round(coords[key][0], 3), round(temp, 4)))

    return _finalize_nt_stats(
        inc_sum, inc_cnt, inc_min, inc_max,
        mat_sum, mat_cnt, mat_min, mat_max,
        ii_sum, ii_cnt, im_sum, im_cnt,
        far_sum, far_cnt, t_center, prof_inc, prof_mat)


def _resolve_dir(d):
    if os.path.exists(d):
        return os.path.abspath(d)
    alt = os.path.join(PRI_DIR, d)
    if os.path.exists(alt):
        return alt
    return os.path.abspath(d)


def _write_json_atomic(path, obj):
    """Write compact JSON via temporary file + move (Python 2.7 & 3 safe)."""
    tmp_path = path + '.tmp'
    with open(tmp_path, 'w') as f:
        json.dump(obj, f, separators=(',', ':'))
    shutil.move(tmp_path, path)


def _extract_single_odb(odb_path, rdir, job, meta, open_odb_fn):
    """Open one ODB, extract all step/mesh/SDV summaries, and always close."""
    odb = open_odb_fn(odb_path, readOnly=True)
    try:
        r_nm = meta.get('R_nm', DEFAULT_PARAMS['R_nm'])
        lc, mid, geom = _index_odb_geometry(odb, r_nm)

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
            'source': 'odb',
            'source_dir': rdir,
            'lc': lc,
            'r_nm': r_nm,
            'meta': meta,
            'odb_mesh': {
                'nodes': odb_nodes,
                'elements': odb_elems,
                'elements_inc': odb_elems_inc,
                'elements_mat': odb_elems_mat,
            },
            'sta': parse_sta(os.path.join(rdir, job + '.sta')),
            'msg': parse_msg(os.path.join(rdir, job + '.msg')),
            'dat': parse_dat(os.path.join(rdir, job + '.dat')),
            'k_eff': None,
            'q_x0': None,
            'q_x1': None,
            'homog_profile_inc': [],
            'homog_profile_mat': [],
            'steps': {},
        }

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
                        sub = fr.fieldOutputs[rfl_key].getSubset(region=nsets[sname])
                        job_data[out_k] = sum(_scalar_val(v) for v in sub.values)
                if job_data['q_x1'] is not None:
                    job_data['k_eff'] = abs(job_data['q_x1']) / (lc * 1.0)
                elif job_data['q_x0'] is not None:
                    job_data['k_eff'] = abs(job_data['q_x0']) / (lc * 1.0)

            h_nt = _extract_frame_nt(fr, geom)
            if h_nt is not None:
                job_data['homog_profile_inc'] = h_nt['profile_inc']
                job_data['homog_profile_mat'] = h_nt['profile_mat']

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

        return job_data
    finally:
        odb.close()


def _extract_via_local_copy(odb_path, rdir, job, meta, open_odb_fn):
    """Copy an ODB to local temporary storage before opening (avoids SMB timeouts)."""
    tmp_dir = tempfile.mkdtemp(prefix='odb_stage_')
    try:
        local_odb = os.path.join(tmp_dir, os.path.basename(odb_path))
        shutil.copy2(odb_path, local_odb)
        return _extract_single_odb(local_odb, rdir, job, meta, open_odb_fn)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def extract_all(dirs, baseline_dir=None, out_dir=DEFAULT_OUT_DIR,
                local_copy=False, resume=False):
    """Run inside `abaqus python` across multiple result directories."""
    from odbAccess import openOdb

    out_abs = os.path.abspath(out_dir)
    if not os.path.exists(out_abs):
        os.makedirs(out_abs)
    json_path = os.path.join(out_abs, JSON_NAME)

    data = {}
    if resume and os.path.exists(json_path):
        try:
            with open(json_path, 'r') as f:
                data = json.load(f)
            print('Resuming from %s (%d already extracted)' % (json_path, len(data)))
        except Exception as exc:
            print('WARNING: Could not load existing %s (%s); starting fresh.' % (json_path, exc))
            data = {}

    scan_dirs = list(dirs)
    if baseline_dir:
        scan_dirs.append(baseline_dir)

    extracted_now = 0
    failed_jobs = []

    for d in scan_dirs:
        rdir = _resolve_dir(d)
        if not os.path.exists(rdir):
            print('Skipping missing directory: %s' % rdir)
            continue
        summary_meta = load_study_summary(os.path.join(rdir, 'study_summary.csv'))
        odb_files = sorted(glob.glob(os.path.join(rdir, '*.odb')))
        print('Scanning %s (%d ODBs)...' % (rdir, len(odb_files)))

        for odb_path in odb_files:
            job = os.path.splitext(os.path.basename(odb_path))[0]
            if resume and job in data:
                print('  Skipping already-extracted %s (--resume)' % job)
                continue

            meta = summary_meta.get(job, {})
            job_data = None
            if local_copy:
                print('  Extracting %s (via local temp copy)...' % job)
                try:
                    job_data = _extract_via_local_copy(odb_path, rdir, job, meta, openOdb)
                except Exception as exc:
                    print('  ERROR: Failed to extract %s via local copy: %s' % (job, exc))
                    failed_jobs.append((job, str(exc)))
            else:
                print('  Extracting %s ...' % job)
                try:
                    job_data = _extract_single_odb(odb_path, rdir, job, meta, openOdb)
                except Exception as exc:
                    print('  WARNING: Direct read failed for %s (%s). Retrying via local temp copy...' % (job, exc))
                    try:
                        job_data = _extract_via_local_copy(odb_path, rdir, job, meta, openOdb)
                    except Exception as retry_exc:
                        print('  ERROR: Failed to extract %s after retry: %s' % (job, retry_exc))
                        failed_jobs.append((job, str(retry_exc)))

            if job_data is not None:
                data[job] = job_data
                extracted_now += 1
                _write_json_atomic(json_path, data)

    if not os.path.exists(json_path):
        _write_json_atomic(json_path, data)

    print('Extraction summary: %d total saved (%d newly extracted, %d failed) -> %s' % (
        len(data), extracted_now, len(failed_jobs), json_path))
    if failed_jobs:
        print('Failed ODBs: %s' % ', '.join(j for j, _ in failed_jobs))


# =====================================================================
#  ANALYTICAL BENCHMARKS & METRICS
# =====================================================================
def analytical_benchmarks(params):
    km = params['k_os']
    kp = params['k_au']
    f = params['f_vol']
    r_m = params['R_nm'] * 1e-9
    gk = params['G_kapitza']

    k_mg = km * (kp + 2.0 * km + 2.0 * f * (kp - km)) / (
        kp + 2.0 * km - f * (kp - km))
    kp_eff = kp / (1.0 + kp / (gk * r_m))
    k_hj = km * (kp_eff + 2.0 * km + 2.0 * f * (kp_eff - km)) / (
        kp_eff + 2.0 * km - f * (kp_eff - km))

    e_vol_au = 3.0 * params['Q_abs'] * params['F_las'] / (4.0 * r_m)
    dt_ad_au = e_vol_au / (params['rho_au'] * params['c_au'])
    cp_rve = (f * params['rho_au'] * params['c_au']
              + (1.0 - f) * params['rho_os'] * params['c_os'])
    dt_eq_rve = (f * e_vol_au) / cp_rve

    return {
        'k_mg': k_mg,
        'k_hj': k_hj,
        'kp_eff': kp_eff,
        'a_k_nm': (km / gk) * 1e9,
        'bi_m': gk * r_m / km,
        'bi_p': gk * r_m / kp,
        'dt_ad_au': dt_ad_au,
        'dt_eq_rve': dt_eq_rve,
    }


def _stitch_transient(job_data):
    frames = []
    for sname in ('TTM', 'DIFFUSION'):
        sframes = job_data.get('steps', {}).get(sname, [])
        if sname == 'DIFFUSION' and frames and sframes:
            sframes = sframes[1:]
        frames.extend(sframes)
    return frames


def compute_job_metrics(job, jdata, bench, t_ini=310.0):
    meta = jdata.get('meta', {})
    disc, reg = classify_job(job, meta)
    use_kap = meta.get('use_kapitza', 'KAP' in reg)
    use_ttm = meta.get('use_ttm', 'TTM' in reg)

    if jdata.get('source') == 'csv' and 'csv_metrics' in jdata:
        m = dict(jdata['csv_metrics'])
        m['disc'] = disc
        m['regime'] = reg
        m['source'] = 'csv'
        return m

    frames = _stitch_transient(jdata)
    k_eff = jdata.get('k_eff')
    k_ref = bench['k_hj'] if use_kap else bench['k_mg']
    k_err_pct = (100.0 * (k_eff - k_ref) / k_ref) if (k_eff is not None) else None

    q0, q1 = jdata.get('q_x0'), jdata.get('q_x1')
    flux_bal_pct = None
    if q0 is not None and q1 is not None and abs(q1) > 1e-30:
        flux_bal_pct = 100.0 * abs(q0 + q1) / abs(q1)

    te_pts = [(fr['time_total'], fr['te_max'])
              for fr in frames if fr.get('te_max') is not None]
    t_te_max, te_max = max(te_pts, key=lambda p: p[1]) if te_pts else (None, None)

    ke_pts = [fr['ke_max'] for fr in frames if fr.get('ke_max') is not None]
    ke_max = max(ke_pts) if ke_pts else None

    tl_pts = [(fr['time_total'], fr['t_inc_max'])
              for fr in frames if fr.get('t_inc_max') is not None]
    t_tl_max, tl_max = max(tl_pts, key=lambda p: p[1]) if tl_pts else (None, None)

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

    tmat_int_pts = [fr['t_int_mat'] for fr in frames if fr.get('t_int_mat') is not None]
    t_int_mat_max = max(tmat_int_pts) if tmat_int_pts else None

    dtk_pts = [(fr['time_total'], fr['dt_kapitza'])
               for fr in frames if fr.get('dt_kapitza') is not None]
    t_dt_kap_max, dt_kap_max = max(dtk_pts, key=lambda p: abs(p[1])) if dtk_pts else (None, None)

    # New Biot/lumped & oscillation metrics
    undershoot_pts = [max(0.0, t_ini - fr['t_mat_min'])
                      for fr in frames if fr.get('t_mat_min') is not None]
    undershoot_max = max(undershoot_pts) if undershoot_pts else None

    spread_pts = [fr['dt_inc_spread'] for fr in frames if fr.get('dt_inc_spread') is not None]
    dt_au_spread_max = max(spread_pts) if spread_pts else None

    bl_pts = [fr['t_mat_bl_drop'] for fr in frames if fr.get('t_mat_bl_drop') is not None]
    bl_drop_max = max(bl_pts) if bl_pts else None

    odb_mesh = jdata.get('odb_mesh', {})
    nel = jdata['dat'].get('elements') or odb_mesh.get('elements') or meta.get('n_elements')
    nel_inc = odb_mesh.get('elements_inc') or None
    nel_mat = odb_mesh.get('elements_mat') or None
    nnod = jdata['dat'].get('nodes') or odb_mesh.get('nodes') or meta.get('n_nodes')
    ndof = jdata['dat'].get('ndof') or jdata['msg'].get('ndof') or nnod

    cpu_s = jdata['msg'].get('cpu_s') or jdata['dat'].get('cpu_s')
    wall_s = jdata['msg'].get('wall_s') or jdata['dat'].get('wall_s')
    incs = jdata['sta'].get('increments') or 0
    cutbacks = jdata['sta'].get('cutbacks') or 0

    cpu_ms_per_inc = (1000.0 * cpu_s / float(incs)) if (cpu_s and incs > 0) else None
    cpu_us_per_dof_inc = (
        1e6 * cpu_s / float(ndof * incs) if (cpu_s and ndof and incs > 0) else None)

    return {
        'job': job,
        'disc': disc,
        'regime': reg,
        'source': 'odb',
        'use_ttm': use_ttm,
        'use_kapitza': use_kap,
        'elements': nel,
        'elements_inc': nel_inc,
        'elements_mat': nel_mat,
        'nodes': nnod,
        'ndof': ndof,
        'increments': incs,
        'cutbacks': cutbacks,
        'completed': jdata['sta'].get('completed'),
        'cpu_s': cpu_s,
        'wall_s': wall_s,
        'cpu_ms_per_inc': cpu_ms_per_inc,
        'cpu_us_per_dof_inc': cpu_us_per_dof_inc,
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


def load_baseline_csv(csv_path, data):
    """Merge scalar baseline rows (e.g. PHYS_* from 08_plot_results.py) if not in ODB JSON."""
    if not csv_path or not os.path.exists(csv_path):
        return
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f, delimiter=';')
        for row in reader:
            job = (row.get('job') or '').strip()
            if not job or job in data:
                continue

            def _flt(k):
                v = (row.get(k) or '').strip()
                return float(v) if v else None

            def _int(k):
                v = (row.get(k) or '').strip()
                return int(float(v)) if v else None

            use_ttm = (row.get('use_ttm', '').strip().lower() == 'true')
            use_kap = (row.get('use_kapitza', '').strip().lower() == 'true')
            data[job] = {
                'source': 'csv',
                'meta': {'use_ttm': use_ttm, 'use_kapitza': use_kap},
                'steps': {},
                'csv_metrics': {
                    'job': job,
                    'use_ttm': use_ttm,
                    'use_kapitza': use_kap,
                    'elements': _int('elements'),
                    'elements_inc': _int('elements_inc'),
                    'elements_mat': _int('elements_mat'),
                    'nodes': _int('nodes'),
                    'ndof': _int('ndof'),
                    'increments': _int('increments') or 0,
                    'cutbacks': _int('cutbacks') or 0,
                    'completed': (row.get('completed', '').strip().lower() == 'true'),
                    'cpu_s': _flt('cpu_s'),
                    'wall_s': _flt('wall_s'),
                    'cpu_ms_per_inc': _flt('cpu_ms_per_inc'),
                    'cpu_us_per_dof_inc': _flt('cpu_us_per_dof_inc'),
                    'k_eff': _flt('k_eff'),
                    'k_ref': _flt('k_ref'),
                    'k_err_pct': _flt('k_err_pct'),
                    'flux_bal_pct': _flt('flux_bal_pct'),
                    'te_max': _flt('te_max'),
                    't_te_max_ps': _flt('t_te_max_ps'),
                    'ke_max': _flt('ke_max'),
                    'tl_inc_max': _flt('tl_inc_max'),
                    't_tl_max_ps': _flt('t_tl_max_ps'),
                    't_int_mat_max': _flt('t_int_mat_max'),
                    'dt_kap_max': _flt('dt_kap_max'),
                    't_dt_kap_max_ps': _flt('t_dt_kap_max_ps'),
                    'undershoot_max': _flt('undershoot_max'),
                    'dt_au_spread_max': _flt('dt_au_spread_max'),
                    'bl_drop_max': _flt('bl_drop_max'),
                    'tau_half_ps': _flt('tau_half_ps'),
                    't_end_inc': _flt('t_end_inc'),
                },
            }


def _fmt(val, fmt='%.3f', dash='-'):
    if val is None:
        return dash
    return fmt % val


# =====================================================================
#  FE2 / ROM QUANTITATIVE COMPARISON & SCORECARD HELPERS
# =====================================================================
def _interp_series(ts_src, ys_src, ts_query):
    """Piecewise linear interpolation of (ts_src, ys_src) onto ts_query."""
    if not ts_src or len(ts_src) < 2:
        return []
    pairs = sorted(zip(ts_src, ys_src), key=lambda p: p[0])
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    out = []
    j = 0
    n = len(xs)
    for tq in ts_query:
        while j + 1 < n and xs[j + 1] < tq:
            j += 1
        if tq <= xs[0]:
            out.append(ys[0])
        elif tq >= xs[-1]:
            out.append(ys[-1])
        else:
            x0, x1 = xs[j], xs[j + 1]
            if x1 - x0 <= 1e-18:
                out.append(ys[j])
            else:
                frac = (tq - x0) / (x1 - x0)
                out.append(ys[j] + frac * (ys[j + 1] - ys[j]))
    return out


def compute_trajectory_nrmse(frames_cand, frames_ref, field, scale_denom):
    """Normalized RMSE [%] over the overlapping transient time window."""
    if not frames_cand or not frames_ref or abs(scale_denom) <= 1e-12:
        return None
    cand_pts = [(fr['time_total'], fr[field])
                for fr in frames_cand if fr.get(field) is not None]
    ref_pts = [(fr['time_total'], fr[field])
               for fr in frames_ref if fr.get(field) is not None]
    if len(cand_pts) < 2 or len(ref_pts) < 2:
        return None
    cand_pts.sort(key=lambda p: p[0])
    ref_pts.sort(key=lambda p: p[0])

    t_lo = max(cand_pts[0][0], ref_pts[0][0])
    t_hi = min(cand_pts[-1][0], ref_pts[-1][0])
    ref_overlap = [(t, y) for t, y in ref_pts if t_lo <= t <= t_hi]
    if len(ref_overlap) < 2:
        return None

    ts_q = [p[0] for p in ref_overlap]
    ys_ref = [p[1] for p in ref_overlap]
    ys_cand = _interp_series([p[0] for p in cand_pts], [p[1] for p in cand_pts], ts_q)
    if len(ys_cand) != len(ys_ref):
        return None

    sq_err = sum((yc - yr) ** 2 for yc, yr in zip(ys_cand, ys_ref))
    rmse = math.sqrt(sq_err / float(len(ys_ref)))
    return 100.0 * rmse / abs(scale_denom)


def _core_by_reg_disc(metrics_map):
    by_rd = {}
    for job, m in metrics_map.items():
        if m['regime'] in REGIME_ORDER and m['disc'] in DISC_ORDER:
            if job.startswith('REF_H') or job.startswith('MOD_H') or job.startswith('LIN_MESH'):
                continue
            by_rd[(m['regime'], m['disc'])] = (job, m)
    return by_rd


def compute_fe2_comparison(metrics_map, data, bench, t_ini=310.0):
    """Compute FE2/ROM accuracy errors, NRMSEs, and scaling projections."""
    by_rd = _core_by_reg_disc(metrics_map)
    fe2 = {}

    for job, m in metrics_map.items():
        reg = m['regime']
        disc = m['disc']
        base_pair = by_rd.get((reg, 'DC3D10'))
        base_job, base_m = base_pair if base_pair else (None, None)

        k_err_abs = abs(m['k_err_pct']) if m.get('k_err_pct') is not None else None
        energy_err = None
        if m.get('t_end_inc') is not None and bench.get('dt_eq_rve'):
            energy_err = (
                100.0 * abs((m['t_end_inc'] - t_ini) - bench['dt_eq_rve'])
                / max(bench['dt_eq_rve'], 1e-6)
            )

        tl_err = None
        tmat_err = None
        dtk_err = None
        tau_err = None
        speedup = None
        ndof_red = None
        nrmse_inc = None
        nrmse_mat = None
        nrmse_dtk = None

        if base_m is not None:
            if m.get('tl_inc_max') is not None and base_m.get('tl_inc_max') is not None:
                denom_tl = max(base_m['tl_inc_max'] - t_ini, 1.0)
                tl_err = 100.0 * abs(m['tl_inc_max'] - base_m['tl_inc_max']) / denom_tl
            if m.get('t_int_mat_max') is not None and base_m.get('t_int_mat_max') is not None:
                denom_tm = max(base_m['t_int_mat_max'] - t_ini, 1.0)
                tmat_err = 100.0 * abs(m['t_int_mat_max'] - base_m['t_int_mat_max']) / denom_tm
            if 'KAP' in reg and m.get('dt_kap_max') is not None and base_m.get('dt_kap_max') is not None:
                dtk_err = 100.0 * abs(m['dt_kap_max'] - base_m['dt_kap_max']) / max(abs(base_m['dt_kap_max']), 1.0)
            if m.get('tau_half_ps') is not None and base_m.get('tau_half_ps') is not None:
                tau_err = 100.0 * abs(m['tau_half_ps'] - base_m['tau_half_ps']) / max(base_m['tau_half_ps'], 1.0)
            if m.get('cpu_s') and base_m.get('cpu_s') and m['cpu_s'] > 0:
                speedup = base_m['cpu_s'] / m['cpu_s']
            if m.get('ndof') and base_m.get('ndof') and base_m['ndof'] > 0:
                ndof_red = 100.0 * (base_m['ndof'] - m['ndof']) / float(base_m['ndof'])

            if disc != 'DC3D10' and base_job in data and job in data:
                f_cand = _stitch_transient(data[job])
                f_ref = _stitch_transient(data[base_job])
                if f_cand and f_ref:
                    if base_m.get('tl_inc_max') is not None:
                        nrmse_inc = compute_trajectory_nrmse(
                            f_cand, f_ref, 't_inc_mean', max(base_m['tl_inc_max'] - t_ini, 1.0))
                    if base_m.get('t_int_mat_max') is not None:
                        nrmse_mat = compute_trajectory_nrmse(
                            f_cand, f_ref, 't_int_mat', max(base_m['t_int_mat_max'] - t_ini, 1.0))
                    if 'KAP' in reg and base_m.get('dt_kap_max') is not None:
                        nrmse_dtk = compute_trajectory_nrmse(
                            f_cand, f_ref, 'dt_kapitza', max(abs(base_m['dt_kap_max']), 1.0))

        core_errs = [v for v in (k_err_abs, tl_err, tmat_err, dtk_err) if v is not None]
        worst_fe2 = max(core_errs) if core_errs else None

        cpu_s = m.get('cpu_s')
        proj_10inc_h = ((10.0 ** 1.25) * cpu_s / 3600.0) if cpu_s else None
        proj_100_1inc_h = (100.0 * cpu_s / 3600.0) if cpu_s else None
        proj_100_10inc_h = (100.0 * proj_10inc_h) if proj_10inc_h else None

        fe2[job] = {
            'k_err_abs_pct': k_err_abs,
            'tl_peak_err_pct': tl_err,
            'tmat_int_err_pct': tmat_err,
            'dtk_err_pct': dtk_err,
            'tau_half_err_pct': tau_err,
            'energy_err_pct': energy_err,
            'nrmse_t_inc_pct': nrmse_inc,
            'nrmse_t_mat_int_pct': nrmse_mat,
            'nrmse_dtk_pct': nrmse_dtk,
            'worst_fe2_err_pct': worst_fe2,
            'speedup': speedup,
            'ndof_reduction_pct': ndof_red,
            'proj_10inc_cpu_h': proj_10inc_h,
            'proj_rom_100_cpu_h': proj_100_1inc_h,
            'proj_rom_100_10inc_cpu_h': proj_100_10inc_h,
        }
    return fe2


def _grade(val, pass_lim, warn_lim, higher_is_better=False):
    if val is None:
        return 'N/A'
    if higher_is_better:
        if val >= pass_lim:
            return 'PASS'
        if val >= warn_lim:
            return 'WARN'
        return 'FAIL'
    if val <= pass_lim:
        return 'PASS'
    if val <= warn_lim:
        return 'WARN'
    return 'FAIL'


def evaluate_fe2_scorecard(fe2_map, metrics_map):
    """Aggregate per-discretization scorecard on Primary FE2 Regime (TTM_KAP)
    when present (or worst-case across regimes otherwise) & produce recommendation."""
    criteria = [
        ('k_eff_err',    'Steady |k_eff| (HJ/MG)',  'k_err_abs_pct',    0.5, 1.5, False, '%.2f%%'),
        ('tl_err',       '|dTl vs DC3D10|',         'tl_peak_err_pct',  1.5, 3.0, False, '%.2f%%'),
        ('tmat_err',     '|Tmat vs DC3D10|',        'tmat_int_err_pct', 2.0, 4.0, False, '%.2f%%'),
        ('dtk_err',      '|dTK vs DC3D10|',         'dtk_err_pct',      2.0, 5.0, False, '%.2f%%'),
        ('undershoot',   'POD Undershoot',          'undershoot_max',   0.2, 1.0, False, '%.2f K'),
        ('energy_err',   'Energy |T_end| (dTeq)',   'energy_err_pct',   3.5, 6.0, False, '%.2f%%'),
        ('speedup',      'Offline Speedup',         'speedup',          1.5, 0.95, True, '%.2fx'),
    ]

    core_jobs = [
        (j, metrics_map[j], fe2_map[j])
        for j in metrics_map
        if not j.startswith('REF_H')
        and not j.startswith('MOD_H')
        and not j.startswith('LIN_MESH')
    ]
    has_ttm_kap = any(m['regime'] == 'TTM_KAP' for _, m, _ in core_jobs)
    scope_title = 'Primary Regime: TTM + Kapitza' if has_ttm_kap else 'Worst-Case Across Regimes'

    scorecard = {}
    for disc in DISC_ORDER:
        disc_all = [(j, m, f) for j, m, f in core_jobs if m['disc'] == disc]
        if not disc_all:
            continue
        disc_eval = [t for t in disc_all if t[1]['regime'] == 'TTM_KAP'] if has_ttm_kap else disc_all
        if not disc_eval:
            disc_eval = disc_all

        rows = {}
        for key, label, fld, p_lim, w_lim, hib, fmt_s in criteria:
            vals = []
            for _, m, f in disc_eval:
                v = m.get(fld) if fld == 'undershoot_max' else f.get(fld)
                if v is not None:
                    vals.append(v)
            if not vals:
                rows[key] = {'label': label, 'val': None, 'text': 'N/A', 'grade': 'N/A'}
                continue
            if key == 'speedup':
                agg = sum(vals) / float(len(vals))
                if disc == 'DC3D10':
                    rows[key] = {'label': label, 'val': agg, 'text': '1.00x (Ref)', 'grade': 'N/A'}
                    continue
            else:
                agg = max(vals)
            rows[key] = {
                'label': label,
                'val': agg,
                'text': fmt_s % agg,
                'grade': _grade(agg, p_lim, w_lim, higher_is_better=hib),
            }

        worst_errs = [f['worst_fe2_err_pct'] for _, _, f in disc_eval if f.get('worst_fe2_err_pct') is not None]
        ndofs = [m['ndof'] for _, m, _ in disc_eval if m.get('ndof') is not None]
        en_errs = [f['energy_err_pct'] for _, _, f in disc_eval if f.get('energy_err_pct') is not None]
        k_errs = [f['k_err_abs_pct'] for _, _, f in disc_eval if f.get('k_err_abs_pct') is not None]
        scorecard[disc] = {
            'rows': rows,
            'worst_err': max(worst_errs) if worst_errs else None,
            'k_err': max(k_errs) if k_errs else None,
            'energy_err': max(en_errs) if en_errs else None,
            'mean_speedup': rows['speedup']['val'],
            'max_undershoot': rows['undershoot']['val'],
            'mean_ndof': (sum(ndofs) / float(len(ndofs))) if ndofs else None,
            'pass_count': sum(1 for r in rows.values() if r['grade'] == 'PASS'),
            'fail_count': sum(1 for r in rows.values() if r['grade'] == 'FAIL'),
        }

    # Generate automated engineering recommendation across DC3D4 candidates
    cands = ('DC3D4_UNIFORM', 'DC3D4_MODERATE', 'DC3D4_REFINED')
    passing = []
    for d in cands:
        sc = scorecard.get(d)
        if not sc:
            continue
        w = sc['worst_err'] if sc['worst_err'] is not None else 999.0
        us = sc['max_undershoot'] if sc['max_undershoot'] is not None else 0.0
        en = sc['energy_err'] if sc['energy_err'] is not None else 0.0
        sp = sc['mean_speedup'] or 0.0
        if w <= 2.5 and us <= 0.5 and en <= 4.0 and sp >= 1.0:
            passing.append((sp, d, sc))

    sc_ref = scorecard.get('DC3D4_REFINED')
    sc_mod = scorecard.get('DC3D4_MODERATE')
    sc_uni = scorecard.get('DC3D4_UNIFORM')
    if passing:
        passing.sort(reverse=True)
        _, best_d, best_sc = passing[0]
        ndof_base = scorecard['DC3D10']['mean_ndof'] if 'DC3D10' in scorecard else None
        red_str = (
            '%.0f%% smaller POD NDOF' % (100.0 * (1.0 - best_sc['mean_ndof'] / ndof_base))
            if (ndof_base and best_sc['mean_ndof']) else 'compact POD NDOF'
        )
        rec = (
            'RECOMMENDATION (%s): Use %s for FE2 / ROM snapshots — <= %.2f%% vs DC3D10, '
            '%.2f K undershoot, %.2fx faster, and %s.'
            % (scope_title, best_d, best_sc['worst_err'],
               best_sc['max_undershoot'] or 0.0, best_sc['mean_speedup'] or 1.0, red_str)
        )
    elif sc_ref and (sc_ref['max_undershoot'] or 0.0) <= 0.5 and (sc_ref['k_err'] or 99.0) <= 0.5 and (sc_ref['energy_err'] or 99.0) <= 4.0 and (sc_ref['mean_speedup'] or 0.0) < 1.0:
        rec = (
            'RECOMMENDATION (%s): DC3D4_REFINED (h_int=2.5 nm) is clean & accurate '
            '(k_eff err %.2f%%, %.2f K undershoot) but over-refined (%.2fx vs DC3D10). '
            'Run moderate refinement (11b, H_INT_NM=4.5 nm) for faster ROM generation.'
            % (scope_title, sc_ref['k_err'], sc_ref['max_undershoot'], sc_ref['mean_speedup'])
        )
    elif sc_mod:
        rec = (
            'RECOMMENDATION (%s): Compare DC3D4_MODERATE (err %s, %.2f K undershoot, %.2fx) '
            'against DC3D4_REFINED (err %s, %.2fx).'
            % (scope_title, _fmt(sc_mod['worst_err'], '%.2f%%'),
               sc_mod['max_undershoot'] or 0.0, sc_mod['mean_speedup'] or 0.0,
               _fmt(sc_ref['worst_err'], '%.2f%%') if sc_ref else '-',
               (sc_ref['mean_speedup'] or 0.0) if sc_ref else 0.0)
        )
    elif sc_uni or sc_ref:
        u_str = '%s / %.2fx' % (_fmt(sc_uni['worst_err'], '%.2f%%'), sc_uni['mean_speedup'] or 0.0) if sc_uni else 'N/A'
        r_str = '%s / %.2fx' % (_fmt(sc_ref['worst_err'], '%.2f%%'), sc_ref['mean_speedup'] or 0.0) if sc_ref else 'N/A'
        rec = (
            'RECOMMENDATION (%s): DC3D4_UNIFORM (%s) vs DC3D4_REFINED (%s) — '
            'test moderate interface refinement (11b, H_INT_NM=4.5 nm) for optimal ROM speed & accuracy.'
            % (scope_title, u_str, r_str)
        )
    else:
        rec = 'RECOMMENDATION: Run DC3D4 uniform / moderate / refined jobs to compare against DC3D10.'

    return scorecard, rec, scope_title


# =====================================================================
#  REPORT & SUMMARY TABLE
# =====================================================================
def write_report(metrics_map, fe2_map, scorecard, recommendation, scope_title, bench, out_dir):
    # Index jobs by (regime, disc)
    by_reg_disc = {}
    for job, m in metrics_map.items():
        by_reg_disc[(m['regime'], m['disc'])] = m

    ordered = sorted(
        metrics_map.keys(),
        key=lambda j: (
            REGIME_ORDER.index(metrics_map[j]['regime'])
            if metrics_map[j]['regime'] in REGIME_ORDER else 99,
            DISC_ORDER.index(metrics_map[j]['disc'])
            if metrics_map[j]['disc'] in DISC_ORDER else 99,
            j,
        ))

    lines = []
    lines.append('=' * 132)
    lines.append('DC3D10 vs. DC3D4 LUMPED-CAPACITANCE & INTERFACE-REFINED COMPARISON REPORT')
    lines.append('=' * 132)
    lines.append(
        'Analytical benchmarks: MG k_eff = %.4f W/m/K | HJ (Kapitza) k_eff = %.4f W/m/K | '
        'Bi_p = %.4f (Au lumped) | Bi_m = %.2f (Bone BL)'
        % (bench['k_mg'], bench['k_hj'], bench['bi_p'], bench['bi_m']))
    lines.append('-' * 132)
    lines.append(
        '%-15s %-13s %7s %7s %7s %7s %8s %7s %7s %7s %7s %8s %8s %8s %8s'
        % ('Job', 'Discretiz.', 'Elems', 'NDOF', 'CPU[s]', 'Spdup',
           'k_eff', 'Err[%]', 'Tl_max', 't_Tl', 'dTK_max', 'Tmat_int',
           'UndSh[K]', 'dTAu[K]', 'tau1/2'))
    lines.append('-' * 132)

    speedup_map = {}
    for job in ordered:
        m = metrics_map[job]
        spdup = fe2_map[job].get('speedup')
        speedup_map[job] = spdup
        lines.append(
            '%-15s %-13s %7s %7s %7s %7s %8s %7s %7s %7s %7s %8s %8s %8s %8s'
            % (
                job,
                m['disc'],
                _fmt(m['elements'], '%d'),
                _fmt(m['ndof'], '%d'),
                _fmt(m['cpu_s'], '%.1f'),
                _fmt(spdup, '%.2fx'),
                _fmt(m['k_eff'], '%.4f'),
                _fmt(m['k_err_pct'], '%+.2f'),
                _fmt(m['tl_inc_max'], '%.1f'),
                _fmt(m['t_tl_max_ps'], '%.1f'),
                _fmt(m['dt_kap_max'], '%.2f'),
                _fmt(m['t_int_mat_max'], '%.1f'),
                _fmt(m['undershoot_max'], '%.2f'),
                _fmt(m['dt_au_spread_max'], '%.2f'),
                _fmt(m['tau_half_ps'], '%.1f'),
            ))

    lines.append('-' * 132)
    lines.append('PAIRWISE DISCRETIZATION DELTAS PER PHYSICS REGIME:')
    for reg in REGIME_ORDER:
        m_10 = by_reg_disc.get((reg, 'DC3D10'))
        m_uni = by_reg_disc.get((reg, 'DC3D4_UNIFORM'))
        m_mod = by_reg_disc.get((reg, 'DC3D4_MODERATE'))
        m_ref = by_reg_disc.get((reg, 'DC3D4_REFINED'))
        if not any((m_10, m_uni, m_mod, m_ref)):
            continue
        lines.append('  [%s]' % REGIME_LABELS.get(reg, reg))
        for tag, a, b in (
            ('DC3D10 -> DC3D4_UNIFORM', m_10, m_uni),
            ('DC3D10 -> DC3D4_MODERATE', m_10, m_mod),
            ('DC3D10 -> DC3D4_REFINED', m_10, m_ref),
            ('DC3D4_UNIFORM -> DC3D4_MODERATE', m_uni, m_mod),
            ('DC3D4_MODERATE -> DC3D4_REFINED', m_mod, m_ref),
            ('DC3D4_UNIFORM -> DC3D4_REFINED', m_uni, m_ref),
        ):
            if not (a and b):
                continue
            parts = []
            if a.get('ndof') and b.get('ndof'):
                parts.append('NDOF %d->%d (%+.1f%%)' % (
                    a['ndof'], b['ndof'], 100.0 * (b['ndof'] - a['ndof']) / float(a['ndof'])))
            if a.get('cpu_s') and b.get('cpu_s'):
                parts.append('CPU %.1f->%.1fs (%.2fx)' % (
                    a['cpu_s'], b['cpu_s'], a['cpu_s'] / b['cpu_s']))
            if a.get('k_eff') and b.get('k_eff'):
                parts.append('k_eff %.4f->%.4f' % (a['k_eff'], b['k_eff']))
            if a.get('undershoot_max') is not None and b.get('undershoot_max') is not None:
                parts.append('Undershoot %.2f->%.2fK' % (
                    a['undershoot_max'], b['undershoot_max']))
            lines.append('    %-32s : %s' % (tag, ' | '.join(parts)))

    lines.append('-' * 132)
    lines.append('FE2 / ROM DECISION SCORECARD & OFFLINE TRAINING PROJECTION:')
    lines.append(
        '%-15s %-13s %8s %8s %9s %8s %8s %8s %9s %9s %9s'
        % ('Job', 'Discretiz.', '|k_err|', 'dTl_err', 'Tmat_err', 'dTK_err',
           'tau_err', 'En_err', 'NRMSE_Tl', 'NRMSE_dTK', 'WorstFE2'))
    lines.append('-' * 132)
    for job in ordered:
        f2 = fe2_map[job]
        lines.append(
            '%-15s %-13s %8s %8s %9s %8s %8s %8s %9s %9s %9s'
            % (
                job,
                metrics_map[job]['disc'],
                _fmt(f2['k_err_abs_pct'], '%.2f%%'),
                _fmt(f2['tl_peak_err_pct'], '%.2f%%'),
                _fmt(f2['tmat_int_err_pct'], '%.2f%%'),
                _fmt(f2['dtk_err_pct'], '%.2f%%'),
                _fmt(f2['tau_half_err_pct'], '%.2f%%'),
                _fmt(f2['energy_err_pct'], '%.2f%%'),
                _fmt(f2['nrmse_t_inc_pct'], '%.2f%%'),
                _fmt(f2['nrmse_dtk_pct'], '%.2f%%'),
                _fmt(f2['worst_fe2_err_pct'], '%.2f%%'),
            ))

    lines.append('-' * 132)
    lines.append('OFFLINE ROM TRAINING COST PROJECTION (100 SNAPSHOTS; 10-INC PBC RVE ~ 10^1.25x SCALING):')
    lines.append(
        '%-15s %-13s %7s %9s %8s %8s %13s %16s'
        % ('Job', 'Discretiz.', 'NDOF', 'NDOF_Red', 'CPU/run', 'Spdup',
           '100x 1-Inc[h]', '100x 10-Inc[h]'))
    lines.append('-' * 132)
    for job in ordered:
        m = metrics_map[job]
        f2 = fe2_map[job]
        lines.append(
            '%-15s %-13s %7s %9s %8s %8s %13s %16s'
            % (
                job,
                m['disc'],
                _fmt(m['ndof'], '%d'),
                _fmt(f2['ndof_reduction_pct'], '%+.1f%%'),
                _fmt(m['cpu_s'], '%.1fs'),
                _fmt(f2['speedup'], '%.2fx'),
                _fmt(f2['proj_rom_100_cpu_h'], '%.1f h'),
                _fmt(f2['proj_rom_100_10inc_cpu_h'], '%.1f h'),
            ))

    lines.append('-' * 132)
    lines.append('CRITERIA SUMMARY (%s) [PASS / WARN / FAIL]:' % scope_title)
    for disc in DISC_ORDER:
        if disc not in scorecard:
            continue
        sc = scorecard[disc]
        r_str = ' | '.join(
            '%s=%s[%s]' % (k, v['text'], v['grade'])
            for k, v in sc['rows'].items()
        )
        lines.append('  %-14s : %s' % (disc, r_str))
    lines.append('')
    lines.append(recommendation)
    lines.append('=' * 132)

    report = '\n'.join(lines)
    print(report)
    with open(os.path.join(out_dir, REPORT_NAME), 'w') as f:
        f.write(report + '\n')

    fields = [
        'job', 'disc', 'regime', 'source', 'use_ttm', 'use_kapitza',
        'elements', 'nodes', 'ndof', 'increments', 'cutbacks', 'completed',
        'cpu_s', 'wall_s', 'speedup_vs_dc3d10', 'k_eff', 'k_ref', 'k_err_pct',
        'te_max', 'tl_inc_max', 't_tl_max_ps', 't_int_mat_max', 'dt_kap_max',
        'undershoot_max', 'dt_au_spread_max', 'bl_drop_max', 'tau_half_ps', 't_end_inc',
        'worst_fe2_err_pct', 'tl_peak_err_pct', 'tmat_int_err_pct', 'dtk_err_pct',
        'tau_half_err_pct', 'energy_err_pct', 'nrmse_t_inc_pct', 'nrmse_t_mat_int_pct',
        'nrmse_dtk_pct', 'ndof_reduction_pct', 'proj_rom_100_cpu_h',
    ]
    with open(os.path.join(out_dir, CSV_NAME), 'w') as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter=';')
        writer.writeheader()
        for job in ordered:
            row = {}
            for k in fields:
                if k == 'speedup_vs_dc3d10':
                    row[k] = speedup_map.get(job)
                elif k in fe2_map[job]:
                    row[k] = fe2_map[job][k]
                else:
                    row[k] = metrics_map[job].get(k)
            writer.writerow(row)
    print('Saved report and summary CSV to %s/' % out_dir)


# =====================================================================
#  STEP 2: PLOTTING (run in standard Python 3 with matplotlib)
# =====================================================================
def _pick_frame_near(frames, target_t):
    if not frames:
        return None
    return min(frames, key=lambda fr: abs(fr['time_total'] - target_t))


def plot_all(out_dir=DEFAULT_OUT_DIR, baseline_csv=None, show=True):
    import matplotlib.pyplot as plt

    json_path = os.path.join(out_dir, JSON_NAME)
    if not os.path.exists(json_path):
        raise IOError('Missing %s. Run --extract first.' % json_path)

    with open(json_path, 'r') as f:
        data = json.load(f)

    if baseline_csv:
        load_baseline_csv(baseline_csv, data)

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
    fe2_map = compute_fe2_comparison(metrics_map, data, bench, params['T_ini'])
    scorecard, recommendation, scope_title = evaluate_fe2_scorecard(fe2_map, metrics_map)
    write_report(metrics_map, fe2_map, scorecard, recommendation, scope_title, bench, out_dir)

    by_reg_disc = {}
    for job, m in metrics_map.items():
        if m['regime'] in REGIME_ORDER and m['disc'] in DISC_ORDER:
            # Prefer standard REF_*/MOD_* over sweep variants when mapping core 4 regimes
            if job.startswith('REF_H') or job.startswith('MOD_H') or job.startswith('LIN_MESH'):
                continue
            by_reg_disc[(m['regime'], m['disc'])] = (job, data[job], m)

    t_ini = params['T_ini']
    r_nm = params['R_nm']

    # -----------------------------------------------------------------
    # FIG A: Spatial Undershoot Elimination (DC3D10 vs DC3D4 Uniform vs Refined)
    # -----------------------------------------------------------------
    has_spatial = any(
        by_reg_disc.get((reg, disc)) and by_reg_disc[(reg, disc)][1]['steps'].get('TTM')
        for reg in ('TTM_PERF', 'TTM_KAP') for disc in DISC_ORDER
    )
    if has_spatial:
        fig, axes = plt.subplots(2, 2, figsize=(13, 7.5), sharex='col',
                                 gridspec_kw={'height_ratios': [2.2, 1.3]})
        for col_idx, (reg, title) in enumerate((
            ('TTM_PERF', 'TTM + Perfect Interface (t ~ 12 ps)'),
            ('TTM_KAP',  'TTM + Kapitza Interface (t ~ 14 ps)'),
        )):
            target_t = 12.0 if reg == 'TTM_PERF' else 14.0
            ax_top = axes[0, col_idx]
            ax_bot = axes[1, col_idx]
            lc_ref = 109.4
            plotted = False
            for disc in DISC_ORDER:
                entry = by_reg_disc.get((reg, disc))
                if not entry:
                    continue
                _, jdata, _ = entry
                sframes = jdata['steps'].get('TTM', [])
                fr = _pick_frame_near(sframes, target_t)
                if not fr:
                    continue
                plotted = True
                lc_ref = jdata.get('lc', lc_ref)
                st = DISC_STYLES[disc]
                lbl = '%s (t=%.1f ps)' % (DISC_LABELS[disc], fr['time_total'])
                p_inc = fr.get('profile_inc', [])
                p_mat = fr.get('profile_mat', [])
                p_mat_l = [p for p in p_mat if p[0] <= lc_ref / 2.0]
                p_mat_r = [p for p in p_mat if p[0] >= lc_ref / 2.0]
                if p_inc:
                    ax_top.plot([p[0] for p in p_inc], [p[1] for p in p_inc],
                                color=st['color'], ls=st['ls'], lw=st['lw'], label=lbl)
                if p_mat_l:
                    ax_top.plot([p[0] for p in p_mat_l], [p[1] for p in p_mat_l],
                                color=st['color'], ls=st['ls'], lw=st['lw'],
                                label=None if p_inc else lbl)
                    ax_bot.plot([p[0] for p in p_mat_l], [p[1] - t_ini for p in p_mat_l],
                                color=st['color'], ls=st['ls'], lw=st['lw'], label=DISC_LABELS[disc])
                if p_mat_r:
                    ax_top.plot([p[0] for p in p_mat_r], [p[1] for p in p_mat_r],
                                color=st['color'], ls=st['ls'], lw=st['lw'])
                    ax_bot.plot([p[0] for p in p_mat_r], [p[1] - t_ini for p in p_mat_r],
                                color=st['color'], ls=st['ls'], lw=st['lw'])

            x_lo, x_hi = lc_ref / 2.0 - r_nm, lc_ref / 2.0 + r_nm
            for ax in (ax_top, ax_bot):
                ax.axvspan(x_lo, x_hi, color='gold', alpha=0.14)
                ax.grid(True, alpha=0.3)
            ax_top.axhline(t_ini, color='black', ls=':', lw=1.0)
            ax_bot.axhline(0.0, color='black', ls='-', lw=1.1)
            ax_bot.axhspan(-10.0, 0.0, color='red', alpha=0.06,
                           label='Non-physical undershoot (< 310 K)')
            ax_top.set_title(title)
            ax_bot.set_xlabel('x [nm]')
            ax_bot.set_ylim(-6.5, 16.0)
            if plotted:
                ax_top.legend(loc='best', fontsize=8)
                ax_bot.legend(loc='upper right', fontsize=7.5)
        axes[0, 0].set_ylabel(r'Lattice Temp $T_l$ [K]')
        axes[1, 0].set_ylabel(r'Matrix $\Delta T_l = T_l - T_{\mathrm{ini}}$ [K]')
        fig.suptitle('Elimination of Consistent-Capacitance Spatial Undershoots with Lumped DC3D4',
                     fontsize=12, y=0.99)
        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figA_undershoot_spatial.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG B: Lumped-Capacitance Physical Validity (Bi_p = 0.0079 vs Bi_m = 6.25)
    # -----------------------------------------------------------------
    biot_entries = []
    for disc in DISC_ORDER:
        e = by_reg_disc.get(('TTM_KAP', disc))
        if e and _stitch_transient(e[1]):
            biot_entries.append((disc, e[1], e[2]))

    if biot_entries:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.8))
        for disc, jdata, _ in biot_entries:
            st = DISC_STYLES[disc]
            frames = _stitch_transient(jdata)
            ts = [max(fr['time_total'], 1e-2) for fr in frames]
            au_spr = [fr['dt_inc_spread'] if fr.get('dt_inc_spread') is not None else 0.0
                      for fr in frames]
            bl_drp = [fr['t_mat_bl_drop'] if fr.get('t_mat_bl_drop') is not None else 0.0
                      for fr in frames]
            ax1.semilogx(ts, bl_drp, color=st['color'], ls='-', lw=2.0,
                         label=DISC_LABELS[disc] + r' (Bone BL $Bi_m=6.25$)')
            ax1.semilogx(ts, au_spr, color=st['color'], ls=':', lw=2.0,
                         label=DISC_LABELS[disc] + r' (Au spread $Bi_p=0.0079$)')

        ax1.set_xlabel('Total Time $t$ [ps] (log scale)')
        ax1.set_ylabel(r'Intra-Phase Temp Difference $\Delta T$ [K]')
        ax1.set_title('Thermal Gradients: Isothermal Au Core vs. Bone Boundary Layer')
        ax1.grid(True, which='both', alpha=0.3)
        ax1.legend(loc='best', fontsize=7.5)

        # Right: Peak Au spread, peak BL drop, peak matrix undershoot
        cats = [DISC_LABELS[d] for d, _, _ in biot_entries]
        xs = list(range(len(cats)))
        w = 0.26
        au_vals = [m['dt_au_spread_max'] or 0.0 for _, _, m in biot_entries]
        bl_vals = [m['bl_drop_max'] or 0.0 for _, _, m in biot_entries]
        us_vals = [m['undershoot_max'] or 0.0 for _, _, m in biot_entries]
        b1 = ax2.bar([i - w for i in xs], bl_vals, width=w, color='#2ca02c',
                     edgecolor='black', alpha=0.85, label=r'Peak Bone BL Drop ($Bi_m=6.25$)')
        b2 = ax2.bar(xs, au_vals, width=w, color='#ffbf00',
                     edgecolor='black', alpha=0.85, label=r'Peak Au Core Spread ($Bi_p=0.0079$)')
        b3 = ax2.bar([i + w for i in xs], us_vals, width=w, color='#d62728',
                     edgecolor='black', alpha=0.85, label='Peak Matrix Undershoot (<310 K)')
        for bar in list(b1) + list(b2) + list(b3):
            v = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2.0, v, '%.2f' % v,
                     ha='center', va='bottom', fontsize=8)
        ax2.set_xticks(xs)
        ax2.set_xticklabels(cats, rotation=12, ha='right', fontsize=8.5)
        ax2.set_ylabel('Temperature Difference [K]')
        ax2.set_title('TTM + Kapitza: Lumped Validity & Undershoot Check')
        ax2.set_ylim(0, max(bl_vals + au_vals + us_vals + [1.0]) * 1.22)
        ax2.grid(True, axis='y', alpha=0.3)
        ax2.legend(loc='best', fontsize=8)
        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figB_lumped_biot_validity.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG C: Effective Conductivity k_eff Accuracy vs. MG & HJ
    # -----------------------------------------------------------------
    discs_present = [d for d in DISC_ORDER
                     if any((r, d) in by_reg_disc for r in REGIME_ORDER)]
    regs_present = [r for r in REGIME_ORDER
                    if any((r, d) in by_reg_disc for d in DISC_ORDER)]
    if discs_present and regs_present:
        fig, ax = plt.subplots(figsize=(10.5, 5.0))
        n_d = len(discs_present)
        w = 0.78 / max(n_d, 1)
        xs = list(range(len(regs_present)))
        all_vals = []
        for idx, disc in enumerate(discs_present):
            offset = (idx - 0.5 * (n_d - 1)) * w
            vals = []
            errs = []
            for reg in regs_present:
                entry = by_reg_disc.get((reg, disc))
                v = entry[2]['k_eff'] if (entry and entry[2].get('k_eff') is not None) else 0.0
                e = entry[2]['k_err_pct'] if entry else None
                vals.append(v)
                errs.append(e)
            all_vals.extend(vals)
            bars = ax.bar([i + offset for i in xs], vals, width=w,
                          color=DISC_STYLES[disc]['color'], alpha=0.85,
                          edgecolor='black', label=DISC_LABELS[disc])
            for bar, e in zip(bars, errs):
                v = bar.get_height()
                if v > 0:
                    txt = '%.4f\n(%+.2f%%)' % (v, e) if e is not None else '%.4f' % v
                    ax.text(bar.get_x() + bar.get_width() / 2.0, v, txt,
                            ha='center', va='bottom', fontsize=7.2)

        ax.axhline(bench['k_mg'], color='#1f77b4', ls='--', lw=1.5,
                   label='Maxwell-Garnett (Perfect): %.4f' % bench['k_mg'])
        ax.axhline(bench['k_hj'], color='#2ca02c', ls=':', lw=1.8,
                   label='Hasselman-Johnson (Kapitza): %.4f' % bench['k_hj'])
        ax.set_xticks(xs)
        ax.set_xticklabels([REGIME_LABELS[r] for r in regs_present], fontsize=9.5)
        ax.set_ylabel(r'$k_{\mathrm{eff}}$ [W/m/K]')
        ax.set_title('Steady-State Effective Conductivity: DC3D10 vs. Lumped DC3D4')
        ax.set_ylim(0, max(all_vals + [bench['k_mg']]) * 1.22)
        ax.grid(True, axis='y', alpha=0.3)
        ax.legend(loc='lower right', fontsize=8.2)
        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figC_keff_accuracy.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG D: Transient Fidelity (0-50 ps TTM + Log-Time Kapitza Jump)
    # -----------------------------------------------------------------
    has_trans = any(
        by_reg_disc.get((r, d)) and _stitch_transient(by_reg_disc[(r, d)][1])
        for r in ('TTM_PERF', 'TTM_KAP') for d in DISC_ORDER
    )
    if has_trans:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 4.9))
        ax1_e = ax1.twinx()
        for reg, reg_col_tag in (('TTM_PERF', 'Perf'), ('TTM_KAP', 'Kap')):
            for disc in DISC_ORDER:
                entry = by_reg_disc.get((reg, disc))
                if not entry:
                    continue
                _, jdata, _ = entry
                sframes = jdata['steps'].get('TTM', [])
                if sframes:
                    ts = [fr['time'] for fr in sframes]
                    tl = [fr['t_inc_mean'] for fr in sframes]
                    te = [fr['te_mean'] for fr in sframes]
                    st = DISC_STYLES[disc]
                    ax1.plot(ts, tl, color=st['color'], ls=st['ls'], lw=st['lw'],
                             label='%s %s ($T_l$)' % (reg_col_tag, disc))
                    if any(v is not None for v in te):
                        ax1_e.plot(ts, te, color=st['color'], ls=':', lw=1.3, alpha=0.75)

                if reg == 'TTM_KAP':
                    frames = _stitch_transient(jdata)
                    if frames:
                        ts_all = [max(fr['time_total'], 1e-2) for fr in frames]
                        dt_k = [fr['dt_kapitza'] if fr.get('dt_kapitza') is not None else 0.0
                                for fr in frames]
                        t_mat_i = [fr['t_int_mat'] for fr in frames]
                        st = DISC_STYLES[disc]
                        ax2.semilogx(ts_all, dt_k, color=st['color'], ls=st['ls'], lw=st['lw'],
                                     label=DISC_LABELS[disc] + r' ($\Delta T_K$)')
                        if any(v is not None for v in t_mat_i):
                            ax2.semilogx(ts_all, [v - t_ini for v in t_mat_i],
                                         color=st['color'], ls=':', lw=1.5,
                                         label=DISC_LABELS[disc] + r' ($T_{\mathrm{mat,int}}-T_0$)')

        ax1.set_xlabel('Time $t$ [ps]')
        ax1.set_ylabel(r'Inclusion Lattice Temp $T_l$ [K]')
        ax1_e.set_ylabel(r'Electron Temp $T_e$ [K] (dotted)', color='dimgray')
        ax1.set_title('Ultrafast TTM Heating (0–50 ps): Lumped vs. Consistent')
        ax1.grid(True, alpha=0.3)
        ax1.legend(loc='best', fontsize=7.5)

        ax2.axvline(50.0, color='gray', ls='-.', lw=1.0, alpha=0.7)
        ax2.set_xlabel('Total Time $t$ [ps] (log scale)')
        ax2.set_ylabel(r'Temperature Jump / Rise [K]')
        ax2.set_title('TTM + Kapitza: Interfacial Jump & Matrix Interface Rise')
        ax2.grid(True, which='both', alpha=0.3)
        ax2.legend(loc='best', fontsize=7.5)
        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figD_transient_fidelity.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG E: Computational Cost & Accuracy-Speed Pareto Trade-Off
    # -----------------------------------------------------------------
    cost_items = []
    for reg in regs_present:
        for disc in discs_present:
            entry = by_reg_disc.get((reg, disc))
            if entry:
                cost_items.append((reg, disc, entry[0], entry[2]))

    if cost_items:
        fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.8))

        # (a) NDOF grouped by regime & discretization
        ax = axes[0]
        n_d = len(discs_present)
        w = 0.78 / max(n_d, 1)
        xs = list(range(len(regs_present)))
        ndof_vals = []
        for idx, disc in enumerate(discs_present):
            offset = (idx - 0.5 * (n_d - 1)) * w
            vals = []
            for reg in regs_present:
                entry = by_reg_disc.get((reg, disc))
                vals.append(entry[2]['ndof'] or 0 if entry else 0)
            ndof_vals.extend(vals)
            bars = ax.bar([i + offset for i in xs], vals, width=w,
                          color=DISC_STYLES[disc]['color'], alpha=0.85,
                          edgecolor='black', label=DISC_LABELS[disc])
            for bar in bars:
                v = bar.get_height()
                if v > 0:
                    ax.text(bar.get_x() + bar.get_width() / 2.0, v, '%d' % v,
                            ha='center', va='bottom', fontsize=6.8, rotation=35)
        ax.set_xticks(xs)
        ax.set_xticklabels([REGIME_LABELS[r] for r in regs_present], rotation=15, ha='right', fontsize=8)
        ax.set_ylabel('NDOF (Nodes)')
        ax.set_title('Model Size (NDOF)')
        ax.set_ylim(0, max(ndof_vals + [1]) * 1.25)
        ax.grid(True, axis='y', alpha=0.3)
        ax.legend(loc='best', fontsize=7.5)

        # (b) CPU time + speedup vs DC3D10
        ax = axes[1]
        cpu_vals = []
        for idx, disc in enumerate(discs_present):
            offset = (idx - 0.5 * (n_d - 1)) * w
            vals = []
            spdups = []
            for reg in regs_present:
                entry = by_reg_disc.get((reg, disc))
                base = by_reg_disc.get((reg, 'DC3D10'))
                c = entry[2]['cpu_s'] or 0.0 if entry else 0.0
                sp = (base[2]['cpu_s'] / c) if (base and base[2].get('cpu_s') and c > 0) else None
                vals.append(c)
                spdups.append(sp)
            cpu_vals.extend(vals)
            bars = ax.bar([i + offset for i in xs], vals, width=w,
                          color=DISC_STYLES[disc]['color'], alpha=0.85,
                          edgecolor='black', label=DISC_LABELS[disc])
            for bar, sp in zip(bars, spdups):
                v = bar.get_height()
                if v > 0:
                    lbl = '%.0fs\n(%.1fx)' % (v, sp) if (sp and disc != 'DC3D10') else '%.0fs' % v
                    ax.text(bar.get_x() + bar.get_width() / 2.0, v, lbl,
                            ha='center', va='bottom', fontsize=6.8)
        ax.set_xticks(xs)
        ax.set_xticklabels([REGIME_LABELS[r] for r in regs_present], rotation=15, ha='right', fontsize=8)
        ax.set_ylabel('Total CPU Time [s]')
        ax.set_title('CPU Time & Speedup vs. DC3D10')
        ax.set_ylim(0, max(cpu_vals + [1.0]) * 1.25)
        ax.grid(True, axis='y', alpha=0.3)

        # (c) Pareto scatter: |k_eff error| vs CPU time
        ax = axes[2]
        reg_markers = {'TTM_PERF': 'o', 'FOUR_PERF': 's', 'TTM_KAP': '^', 'FOUR_KAP': 'D'}
        seen_lbls = set()
        for reg, disc, job, m in cost_items:
            if m.get('cpu_s') is None or m.get('k_err_pct') is None:
                continue
            lbl = DISC_LABELS[disc] if disc not in seen_lbls else None
            seen_lbls.add(disc)
            us = m.get('undershoot_max') or 0.0
            sz = min(260.0, 65.0 + 10.0 * us)
            ax.scatter(m['cpu_s'], abs(m['k_err_pct']),
                       color=DISC_STYLES[disc]['color'],
                       marker=reg_markers.get(reg, 'o'), s=sz,
                       edgecolors='black', alpha=0.88, label=lbl)
            ax.annotate(job, (m['cpu_s'], abs(m['k_err_pct'])),
                        textcoords='offset points', xytext=(4, 4), fontsize=6.5)
        ax.set_xlabel('Total CPU Time [s]')
        ax.set_ylabel(r'$|k_{\mathrm{eff}}\ \mathrm{Error}|$ [%]')
        ax.set_title('Pareto Trade-Off (marker size ~ undershoot)')
        ax.grid(True, alpha=0.3)
        ax.legend(loc='best', fontsize=7.5)

        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figE_cost_pareto.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG F: Steady-State HOMOG_X Interface Profile Comparison
    # -----------------------------------------------------------------
    homog_items = []
    for reg in ('TTM_PERF', 'TTM_KAP'):
        for disc in DISC_ORDER:
            entry = by_reg_disc.get((reg, disc))
            if entry and entry[1].get('homog_profile_mat'):
                homog_items.append((reg, disc, entry[1]))

    if homog_items:
        fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=True)
        for col_idx, (reg, title) in enumerate((
            ('TTM_PERF', 'HOMOG_X: Perfect Interface'),
            ('TTM_KAP',  'HOMOG_X: Kapitza Interface'),
        )):
            ax = axes[col_idx]
            lc_ref = 109.4
            plotted = False
            for disc in DISC_ORDER:
                entry = by_reg_disc.get((reg, disc))
                if not entry or not entry[1].get('homog_profile_mat'):
                    continue
                plotted = True
                jdata = entry[1]
                lc_ref = jdata.get('lc', lc_ref)
                st = DISC_STYLES[disc]
                p_inc = jdata.get('homog_profile_inc', [])
                p_mat = jdata.get('homog_profile_mat', [])
                p_mat_l = [p for p in p_mat if p[0] <= lc_ref / 2.0]
                p_mat_r = [p for p in p_mat if p[0] >= lc_ref / 2.0]
                if p_mat_l:
                    ax.plot([p[0] for p in p_mat_l], [p[1] for p in p_mat_l],
                            color=st['color'], ls=st['ls'], lw=st['lw'],
                            label=DISC_LABELS[disc])
                if p_inc:
                    ax.plot([p[0] for p in p_inc], [p[1] for p in p_inc],
                            color=st['color'], ls=st['ls'], lw=st['lw'] + 0.3)
                if p_mat_r:
                    ax.plot([p[0] for p in p_mat_r], [p[1] for p in p_mat_r],
                            color=st['color'], ls=st['ls'], lw=st['lw'])

            ax.axvspan(lc_ref / 2.0 - r_nm, lc_ref / 2.0 + r_nm,
                       color='gold', alpha=0.14, label='Au Inclusion')
            ax.set_xlim(max(0.0, lc_ref / 2.0 - r_nm - 20.0),
                        min(lc_ref, lc_ref / 2.0 + r_nm + 20.0))
            ax.set_xlabel('x [nm]')
            ax.set_title(title)
            ax.grid(True, alpha=0.3)
            if plotted:
                ax.legend(loc='best', fontsize=8)
        axes[0].set_ylabel('Steady-State Temperature $T$ [K]')
        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figF_homog_x_interface.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG G: FE2 / ROM Accuracy Errors Relative to DC3D10 & Analytical Truth
    # -----------------------------------------------------------------
    cand_discs = [d for d in ('DC3D4_UNIFORM', 'DC3D4_MODERATE', 'DC3D4_REFINED')
                  if any((r, d) in by_reg_disc for r in REGIME_ORDER)]
    if cand_discs:
        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), sharey=True)
        panel_specs = (
            (('TTM_PERF', 'FOUR_PERF'), 'Perfect Interface Regimes (TTM & Fourier)', [
                ('k_err_abs_pct',      r'$|k_{\mathrm{eff}}|$ err'),
                ('tl_peak_err_pct',    r'Peak $\Delta T_l$'),
                ('tmat_int_err_pct',   r'$T_{\mathrm{mat,int}}$'),
                ('tau_half_err_pct',   r'$\tau_{1/2}$'),
                ('energy_err_pct',     'Energy err'),
                ('nrmse_t_inc_pct',    r'NRMSE $T_l$'),
            ]),
            (('TTM_KAP', 'FOUR_KAP'), 'Kapitza Interface Regimes (TTM & Fourier)', [
                ('k_err_abs_pct',      r'$|k_{\mathrm{eff}}|$ err'),
                ('tl_peak_err_pct',    r'Peak $\Delta T_l$'),
                ('tmat_int_err_pct',   r'$T_{\mathrm{mat,int}}$'),
                ('dtk_err_pct',        r'Jump $\Delta T_K$'),
                ('tau_half_err_pct',   r'$\tau_{1/2}$'),
                ('energy_err_pct',     'Energy err'),
                ('nrmse_dtk_pct',      r'NRMSE $\Delta T_K$'),
            ]),
        )
        max_y = 3.5
        for ax, (regs, title, mspecs) in zip(axes, panel_specs):
            series = []
            for reg in regs:
                for disc in cand_discs:
                    entry = by_reg_disc.get((reg, disc))
                    if entry:
                        series.append((reg, disc, entry[0], fe2_map[entry[0]]))
            if not series:
                ax.set_title(title + ' (no data)')
                continue

            # Keep metrics that have at least one non-None value in this panel
            active_mspecs = [
                (fld, lbl) for fld, lbl in mspecs
                if any(f2.get(fld) is not None for _, _, _, f2 in series)
            ]
            if not active_mspecs:
                continue

            n_s = len(series)
            w = 0.80 / max(n_s, 1)
            xs = list(range(len(active_mspecs)))
            for s_idx, (reg, disc, job, f2) in enumerate(series):
                offset = (s_idx - 0.5 * (n_s - 1)) * w
                vals = [f2.get(fld) if f2.get(fld) is not None else 0.0
                        for fld, _ in active_mspecs]
                max_y = max(max_y, max(vals + [0.0]))
                hatch = '//' if 'FOUR' in reg else None
                bars = ax.bar(
                    [i + offset for i in xs], vals, width=w,
                    color=DISC_STYLES[disc]['color'], alpha=0.84,
                    edgecolor='black', hatch=hatch,
                    label='%s (%s)' % (DISC_LABELS[disc], 'TTM' if 'TTM' in reg else 'Fourier'))
                for bar, (fld, _) in zip(bars, active_mspecs):
                    if f2.get(fld) is None:
                        continue
                    v = bar.get_height()
                    ax.text(bar.get_x() + bar.get_width() / 2.0, v, '%.2f' % v,
                            ha='center', va='bottom', fontsize=6.4, rotation=45)

            ax.axhline(1.0, color='#2ca02c', ls='--', lw=1.3, label='1% Tight ROM Target')
            ax.axhline(3.0, color='#d62728', ls=':', lw=1.4, label='3% Max FE2 Tolerance')
            ax.set_xticks(xs)
            ax.set_xticklabels([lbl for _, lbl in active_mspecs], rotation=18, ha='right', fontsize=8.5)
            ax.set_title(title)
            ax.grid(True, axis='y', alpha=0.3)
            ax.legend(loc='upper right', fontsize=7.0, ncol=1)

        axes[0].set_ylabel('Relative Error vs. DC3D10 / Analytical [%]')
        axes[0].set_ylim(0, max_y * 1.28)
        fig.suptitle('FE2 / ROM Accuracy Check: Linear Uniform vs. Interface-Refined DC3D4',
                     fontsize=12, y=0.99)
        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figG_fe2_accuracy_vs_baseline.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG H: ROM Snapshot Dimension & Offline Training Scaling Projection
    # -----------------------------------------------------------------
    has_rom = any(
        by_reg_disc.get((r, d)) for r in ('TTM_KAP', 'TTM_PERF') for d in DISC_ORDER
    )
    if has_rom:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0))

        # Left: POD Snapshot Dimension (NDOF) & Speedup for TTM_KAP and TTM_PERF
        rom_regs = [r for r in ('TTM_PERF', 'TTM_KAP')
                    if any((r, d) in by_reg_disc for d in DISC_ORDER)]
        discs_rom = [d for d in DISC_ORDER if any((r, d) in by_reg_disc for r in rom_regs)]
        n_d = len(discs_rom)
        w = 0.78 / max(n_d, 1)
        xs = list(range(len(rom_regs)))
        ndof_all = []
        for idx, disc in enumerate(discs_rom):
            offset = (idx - 0.5 * (n_d - 1)) * w
            vals = []
            annots = []
            for reg in rom_regs:
                entry = by_reg_disc.get((reg, disc))
                if entry:
                    job, _, m = entry
                    f2 = fe2_map[job]
                    vals.append(m['ndof'] or 0)
                    sp = f2.get('speedup')
                    red = f2.get('ndof_reduction_pct')
                    if disc != 'DC3D10' and sp and red is not None:
                        annots.append('%d\n(%+.0f%%, %.1fx)' % (m['ndof'] or 0, -red, sp))
                    else:
                        annots.append('%d\n(1.0x)' % (m['ndof'] or 0))
                else:
                    vals.append(0)
                    annots.append('')
            ndof_all.extend(vals)
            bars = ax1.bar([i + offset for i in xs], vals, width=w,
                           color=DISC_STYLES[disc]['color'], alpha=0.85,
                           edgecolor='black', label=DISC_LABELS[disc])
            for bar, txt in zip(bars, annots):
                v = bar.get_height()
                if v > 0:
                    ax1.text(bar.get_x() + bar.get_width() / 2.0, v, txt,
                             ha='center', va='bottom', fontsize=7.0)
        ax1.set_xticks(xs)
        ax1.set_xticklabels([REGIME_LABELS[r] for r in rom_regs], fontsize=9.5)
        ax1.set_ylabel('POD Snapshot Dimension (NDOF)')
        ax1.set_title('POD Snapshot Compression & Solver Speedup')
        ax1.set_ylim(0, max(ndof_all + [1]) * 1.40)
        ax1.grid(True, axis='y', alpha=0.3)
        ax1.legend(loc='upper right', fontsize=8)

        # Right: Projected Offline ROM Training Cost vs N_train (10 -> 200 snapshots)
        target_reg = 'TTM_KAP' if any(('TTM_KAP', d) in by_reg_disc for d in discs_rom) else rom_regs[0]
        n_trains = [10, 25, 50, 100, 150, 200]
        for disc in discs_rom:
            entry = by_reg_disc.get((target_reg, disc))
            if not entry or not entry[2].get('cpu_s'):
                continue
            cpu_s = entry[2]['cpu_s']
            st = DISC_STYLES[disc]
            hrs_1inc = [n * cpu_s / 3600.0 for n in n_trains]
            hrs_10inc = [n * (10.0 ** 1.25) * cpu_s / 3600.0 for n in n_trains]
            ax2.semilogy(n_trains, hrs_1inc, color=st['color'], ls='-', marker=st['marker'],
                         lw=2.0, label='%s (1-inc measured)' % DISC_LABELS[disc])
            ax2.semilogy(n_trains, hrs_10inc, color=st['color'], ls='--', marker=None,
                         lw=1.7, alpha=0.8, label='%s (10-inc PBC est.)' % DISC_LABELS[disc])
            ax2.annotate('%.0fh' % hrs_10inc[-1], (n_trains[-1], hrs_10inc[-1]),
                         textcoords='offset points', xytext=(4, 0), fontsize=7.5,
                         color=st['color'], va='center')

        ax2.axhline(24.0, color='gray', ls=':', lw=1.1)
        ax2.text(12, 26.5, '1 CPU-day (24 h)', fontsize=7.5, color='gray')
        ax2.set_xlabel('Number of Offline ROM Training Snapshots $N_{\\mathrm{train}}$')
        ax2.set_ylabel('Total Offline CPU Time [hours] (log scale)')
        ax2.set_title('Offline ROM Training Cost (%s)' % REGIME_LABELS[target_reg])
        ax2.set_xlim(5, 225)
        ax2.grid(True, which='both', alpha=0.3)
        ax2.legend(loc='lower right', fontsize=7.0, ncol=1)

        fig.tight_layout()
        plt.savefig(os.path.join(out_dir, 'figH_rom_scaling_projection.png'), dpi=200)

    # -----------------------------------------------------------------
    # FIG I: Executive FE2 / ROM Decision Quadrant & Scorecard Table
    # -----------------------------------------------------------------
    quad_pts = []
    for reg in regs_present:
        for disc in discs_present:
            entry = by_reg_disc.get((reg, disc))
            if not entry:
                continue
            job, _, m = entry
            f2 = fe2_map[job]
            if f2.get('speedup') is not None and f2.get('worst_fe2_err_pct') is not None:
                quad_pts.append((reg, disc, job, m, f2))

    if quad_pts and scorecard:
        fig, (ax_q, ax_t) = plt.subplots(
            1, 2, figsize=(14.5, 5.4), gridspec_kw={'width_ratios': [1.05, 1.25]})

        # Left: Speedup vs Worst-Case FE2 Error Quadrant
        min_sp = min([p[4]['speedup'] for p in quad_pts] + [0.8])
        max_sp = max([p[4]['speedup'] for p in quad_pts] + [2.5])
        max_er = max([p[4]['worst_fe2_err_pct'] for p in quad_pts] + [2.5])
        ax_q.axvspan(1.5, max_sp * 1.18, ymin=0.0, ymax=min(1.0, 2.0 / (max_er * 1.28)),
                     color='#2ca02c', alpha=0.10, label='Optimal FE2 / ROM Zone (>=1.5x, <=2% err)')
        ax_q.axvline(1.0, color='gray', ls='--', lw=1.1, label='DC3D10 Baseline (1x)')
        ax_q.axvline(1.5, color='#2ca02c', ls=':', lw=1.1)
        ax_q.axhline(2.0, color='#2ca02c', ls=':', lw=1.1)

        reg_markers = {'TTM_PERF': 'o', 'FOUR_PERF': 's', 'TTM_KAP': '^', 'FOUR_KAP': 'D'}
        reg_y_off = {'TTM_PERF': -8, 'FOUR_PERF': 5, 'TTM_KAP': 7, 'FOUR_KAP': -2}
        seen_d = set()
        for reg, disc, job, m, f2 in quad_pts:
            lbl = DISC_LABELS[disc] if disc not in seen_d else None
            seen_d.add(disc)
            us = m.get('undershoot_max') or 0.0
            sz = min(260.0, 65.0 + 10.0 * us)
            ax_q.scatter(f2['speedup'], f2['worst_fe2_err_pct'],
                         color=DISC_STYLES[disc]['color'],
                         marker=reg_markers.get(reg, 'o'), s=sz,
                         edgecolors='black', alpha=0.88, label=lbl)
            # Only annotate one representative label per tight cluster (DC3D10 has 4 overlapping points)
            if disc == 'DC3D10' and reg != 'TTM_KAP':
                continue
            txt_lbl = 'DC3D10 (4 cases)' if disc == 'DC3D10' else job
            ax_q.annotate(txt_lbl, (f2['speedup'], f2['worst_fe2_err_pct']),
                          textcoords='offset points', xytext=(6, reg_y_off.get(reg, 4)),
                          fontsize=6.8)

        ax_q.set_xlim(max(0.0, min_sp * 0.72), max_sp * 1.18)
        ax_q.set_ylim(-0.25, max_er * 1.28)
        ax_q.set_xlabel('Offline Speedup vs. DC3D10 [x]')
        ax_q.set_ylabel('Worst-Case Metric Diff vs. DC3D10 / Analytical [%]')
        ax_q.set_title('Speedup vs. Worst-Case Diff (size ~ undershoot)')
        ax_q.grid(True, alpha=0.3)
        ax_q.legend(loc='upper left', fontsize=7.5)

        # Right: Color-coded Scorecard Table
        ax_t.axis('off')
        sc_discs = [d for d in DISC_ORDER if d in scorecard]
        crit_keys = ['k_eff_err', 'tl_err', 'tmat_err', 'dtk_err',
                     'undershoot', 'energy_err', 'speedup']
        col_labels = ['FE2 / ROM Criterion'] + [DISC_LABELS[d].replace(' (', '\n(') for d in sc_discs]
        cell_text = []
        cell_colors = []
        grade_bg = {
            'PASS': '#d4edda',
            'WARN': '#fff3cd',
            'FAIL': '#f8d7da',
            'N/A':  '#e9ecef',
        }
        for ckey in crit_keys:
            row_label = scorecard[sc_discs[0]]['rows'][ckey]['label']
            r_txt = [row_label]
            r_col = ['#f8f9fa']
            for d in sc_discs:
                item = scorecard[d]['rows'][ckey]
                txt = '%s [%s]' % (item['text'], item['grade']) if item['grade'] != 'N/A' else item['text']
                r_txt.append(txt)
                r_col.append(grade_bg.get(item['grade'], '#ffffff'))
            cell_text.append(r_txt)
            cell_colors.append(r_col)

        col_widths = [0.24] + [0.76 / max(len(sc_discs), 1)] * len(sc_discs)
        tbl = ax_t.table(
            cellText=cell_text,
            cellColours=cell_colors,
            colLabels=col_labels,
            colWidths=col_widths,
            loc='center',
            cellLoc='center',
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(7.8)
        tbl.scale(1.0, 1.85)
        for (r_idx, c_idx), cell in tbl.get_celld().items():
            if r_idx == 0:
                cell.set_text_props(weight='bold')
                cell.set_facecolor('#dee2e6')
            elif c_idx == 0:
                cell.set_text_props(ha='left', weight='bold')
        ax_t.set_title('FE2 / ROM Decision Scorecard (%s)' % scope_title, pad=12)
        wrapped_rec = textwrap.fill(recommendation, width=118)
        fig.text(0.5, 0.015, wrapped_rec, ha='center', va='bottom',
                 fontsize=8.3, fontweight='bold',
                 bbox=dict(boxstyle='round,pad=0.35', facecolor='#eef6ff', edgecolor='#1f77b4'))
        fig.tight_layout(rect=[0.0, 0.10, 1.0, 1.0])
        plt.savefig(os.path.join(out_dir, 'figI_fe2_decision_scorecard.png'), dpi=200)

    print('All comparison figures saved to %s/' % out_dir)
    if show:
        plt.show()
    plt.close('all')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Analyze & compare DC3D10 vs DC3D4 uniform and refined-interface studies.')
    parser.add_argument('--dirs', nargs='+', default=DEFAULT_DIRS,
                        help='Result directories to extract ODBs from')
    parser.add_argument('--baseline-dir', default=None,
                        help='Optional directory with DC3D10 PHYS_* ODBs')
    parser.add_argument('--baseline-csv', default=None,
                        help='Optional comparison_summary.csv from 08_plot_results.py')
    parser.add_argument('--out-dir', default=DEFAULT_OUT_DIR,
                        help='Output directory for JSON, report, CSV, and PNGs')
    parser.add_argument('--extract', action='store_true',
                        help='Extract ODBs to JSON (run with abaqus python)')
    parser.add_argument('--local-copy', action='store_true',
                        help='Stage each .odb in local temp storage before reading (for network drives)')
    parser.add_argument('--resume', action='store_true',
                        help='Skip jobs already present in extracted_lumped_refinement.json')
    parser.add_argument('--plot', action='store_true',
                        help='Analyze and plot extracted results with matplotlib')
    parser.add_argument('--no-show', action='store_true',
                        help='Save figures without opening interactive plot windows')
    args = parser.parse_args()
    if args.extract:
        extract_all(dirs=args.dirs, baseline_dir=args.baseline_dir,
                    out_dir=args.out_dir, local_copy=args.local_copy,
                    resume=args.resume)
    if args.plot:
        plot_all(out_dir=args.out_dir, baseline_csv=args.baseline_csv, show=not args.no_show)
