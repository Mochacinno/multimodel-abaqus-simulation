# -*- coding: utf-8 -*-
"""
08 - Post-processing & Matplotlib Visualization for Single-Inclusion RVE Study.
Reads .sta, .msg, .dat, and .odb files from results/.

Two-step workflow (since Abaqus Python often lacks matplotlib):
  1) abaqus python 08_plot_results.py --extract
  2) python3 08_plot_results.py --plot
"""
import argparse
import glob
import json
import os
import re

RESULTS_DIR = 'results'
EXTRACTED_JSON = os.path.join(RESULTS_DIR, 'extracted_odb.json')


def parse_sta(sta_path):
    """Return increment count and completion status from .sta."""
    info = {'completed': False, 'increments': 0}
    if not os.path.exists(sta_path):
        return info
    with open(sta_path, 'r') as f:
        lines = f.readlines()
    for line in lines:
        if 'COMPLETED SUCCESSFULLY' in line:
            info['completed'] = True
        m = re.match(r'^\s*\d+\s+(\d+)\s+', line)
        if m:
            info['increments'] += 1
    return info


def parse_msg(msg_path):
    """Return total CPU time [s] and warning count from .msg."""
    info = {'cpu_s': None, 'warnings': 0}
    if not os.path.exists(msg_path):
        return info
    with open(msg_path, 'r') as f:
        for line in f:
            if '***WARNING' in line:
                info['warnings'] += 1
            m = re.search(r'TOTAL CPU TIME \(SEC\)\s*=\s*([0-9.E+-]+)', line)
            if m:
                info['cpu_s'] = float(m.group(1))
    return info


def parse_dat(dat_path):
    """Return node and element counts from .dat."""
    info = {'nodes': None, 'elements': None}
    if not os.path.exists(dat_path):
        return info
    with open(dat_path, 'r') as f:
        for line in f:
            m_n = re.search(r'NUMBER OF NODES\s+(\d+)', line)
            if m_n:
                info['nodes'] = int(m_n.group(1))
            m_e = re.search(r'NUMBER OF ELEMENTS\s+(\d+)', line)
            if m_e:
                info['elements'] = int(m_e.group(1))
    return info


def extract_odb_data():
    """Run inside `abaqus python` to extract ODB fields into JSON."""
    from odbAccess import openOdb

    data = {}
    for odb_path in sorted(glob.glob(os.path.join(RESULTS_DIR, '*.odb'))):
        job = os.path.splitext(os.path.basename(odb_path))[0]
        odb = openOdb(odb_path, readOnly=True)

        # Estimate Lc from assembly nodes
        xs = []
        for inst in odb.rootAssembly.instances.values():
            for nd in inst.nodes:
                xs.append(nd.coordinates[0])
        lc = max(xs) - min(xs) if xs else 100.0
        mid = lc / 2.0
        tol = lc * 0.04

        job_data = {
            'lc': lc,
            'sta': parse_sta(os.path.join(RESULTS_DIR, job + '.sta')),
            'msg': parse_msg(os.path.join(RESULTS_DIR, job + '.msg')),
            'dat': parse_dat(os.path.join(RESULTS_DIR, job + '.dat')),
            'k_eff': None,
            'steps': {}
        }

        # Effective conductivity from HOMOG_X
        if 'HOMOG_X' in odb.steps.keys():
            fr = odb.steps['HOMOG_X'].frames[-1]
            if 'RFL' in fr.fieldOutputs.keys() and 'X1' in odb.rootAssembly.nodeSets.keys():
                sub = fr.fieldOutputs['RFL'].getSubset(
                    region=odb.rootAssembly.nodeSets['X1'])
                q_tot = sum(float(v.data[0]) if hasattr(v.data, '__len__')
                            else float(v.data) for v in sub.values)
                job_data['k_eff'] = abs(q_tot) / (lc * 1.0)

        # Spatial centerline & time-series for TTM and DIFFUSION
        for sname in ('TTM', 'DIFFUSION'):
            if sname not in odb.steps.keys():
                continue
            step = odb.steps[sname]
            frames_out = []
            for fr in step.frames:
                nt = fr.fieldOutputs['NT11'] if 'NT11' in fr.fieldOutputs.keys() else None
                if nt is None:
                    continue
                pts = []
                for val in nt.values:
                    inst_name = val.instance.name if val.instance else None
                    if not inst_name:
                        continue
                    node = odb.rootAssembly.instances[inst_name].getNodeFromLabel(val.nodeLabel)
                    x, y, z = node.coordinates
                    if abs(y - mid) < tol and abs(z - mid) < tol:
                        pts.append((float(x), float(val.data)))
                pts.sort(key=lambda p: p[0])
                t_max = max((p[1] for p in pts), default=0.0)
                frames_out.append({
                    'time': float(fr.frameValue),
                    't_max': t_max,
                    'profile': pts
                })
            job_data['steps'][sname] = frames_out

        odb.close()
        data[job] = job_data

    with open(EXTRACTED_JSON, 'w') as f:
        json.dump(data, f, indent=2)
    print('Extracted %d ODBs to %s' % (len(data), EXTRACTED_JSON))


def plot_all():
    """Run in standard Python with matplotlib."""
    import matplotlib.pyplot as plt

    if not os.path.exists(EXTRACTED_JSON):
        raise FileNotFoundError(
            'Run `abaqus python 08_plot_results.py --extract` first.')

    with open(EXTRACTED_JSON, 'r') as f:
        data = json.load(f)

    # 1) Mesh Convergence: k_eff and CPU time vs elements
    mesh_jobs = sorted(
        [(k, v) for k, v in data.items() if k.startswith('MESH_D')],
        key=lambda kv: kv[1]['dat'].get('elements') or 0)
    if mesh_jobs:
        nels = [v['dat'].get('elements') or 0 for _, v in mesh_jobs]
        keffs = [v.get('k_eff') or 0.0 for _, v in mesh_jobs]
        cpus = [v['msg'].get('cpu_s') or 0.0 for _, v in mesh_jobs]

        fig, ax1 = plt.subplots(figsize=(7, 4.5))
        ax1.plot(nels, keffs, 'o-', color='tab:blue', label=r'$k_{\mathrm{eff}}$')
        ax1.set_xlabel('Number of Elements')
        ax1.set_ylabel(r'$k_{\mathrm{eff}}$ [W/m/K]', color='tab:blue')
        ax2 = ax1.twinx()
        ax2.plot(nels, cpus, 's--', color='tab:red', label='CPU Time')
        ax2.set_ylabel('CPU Time [s]', color='tab:red')
        plt.title('Mesh Convergence: Effective Conductivity & CPU Time')
        fig.tight_layout()
        plt.savefig(os.path.join(RESULTS_DIR, 'fig1_mesh_convergence.png'), dpi=200)

    # 2) Physics Comparison: k_eff bar chart
    phys_keys = ['PHYS_TTM_PERF', 'PHYS_FOUR_PERF', 'PHYS_TTM_KAP', 'PHYS_FOUR_KAP']
    phys_present = [k for k in phys_keys if k in data]
    if phys_present:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        vals = [data[k].get('k_eff') or 0.0 for k in phys_present]
        ax.bar(phys_present, vals, color=['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728'])
        ax.set_ylabel(r'$k_{\mathrm{eff}}$ [W/m/K]')
        ax.set_title('Effect of TTM & Kapitza Interface on Effective Conductivity')
        plt.xticks(rotation=15)
        fig.tight_layout()
        plt.savefig(os.path.join(RESULTS_DIR, 'fig2_physics_keff.png'), dpi=200)

    # 3) Spatial Evolution of Centerline Section over Time (TTM & DIFFUSION)
    for target in ('PHYS_TTM_PERF', 'PHYS_TTM_KAP'):
        if target not in data:
            continue
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
        for ax, sname in zip(axes, ('TTM', 'DIFFUSION')):
            frames = data[target]['steps'].get(sname, [])
            if not frames:
                continue
            idxs = sorted(set([0, len(frames)//4, len(frames)//2,
                               3*len(frames)//4, len(frames)-1]))
            for idx in idxs:
                fr = frames[idx]
                xs = [p[0] for p in fr['profile']]
                ts = [p[1] for p in fr['profile']]
                ax.plot(xs, ts, label='t = %.2g ps' % fr['time'])
            ax.set_title('%s (%s)' % (target, sname))
            ax.set_xlabel('x [nm]')
            ax.legend(fontsize=8)
        axes[0].set_ylabel('Lattice Temperature $T_l$ [K]')
        fig.tight_layout()
        plt.savefig(os.path.join(RESULTS_DIR, 'fig3_spatial_%s.png' % target), dpi=200)

    plt.show()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--extract', action='store_true',
                        help='Extract ODBs to JSON (run with abaqus python)')
    parser.add_argument('--plot', action='store_true',
                        help='Plot extracted results with matplotlib')
    args = parser.parse_args()
    if args.extract:
        extract_odb_data()
    if args.plot:
        plot_all()
