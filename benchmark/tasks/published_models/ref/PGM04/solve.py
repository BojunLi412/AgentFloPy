"""PGM04 reference solver: contributing-area pumping scenario of the Great Miami model on MODFLOW 6.8.1, then forward
particle tracking with the MODFLOW 6 PRT model from inputs/release_points.csv. Flow-neutral additions for PRT:
NPF SAVE_SPECIFIC_DISCHARGE / SAVE_SATURATION; River auxiliary IFACE (MODPATH 6 = top) renamed IFLOWFACE with
value -1 (PRT top face); recharge left distributed (no IFLOWFACE).
Run with cwd = workspace holding only inputs/. Changes made: Windows path separators -> '/', IMS options of
MODFLOW 6.0.4 renamed to their 6.8.1 names (CSV_OUTPUT -> CSV_OUTER_OUTPUT, OUTER_HCLOSE -> OUTER_DVCLOSE,
INNER_HCLOSE -> INNER_DVCLOSE), and closure tightened (solver setting only)."""
import os, re, shutil, subprocess, json
MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'

def prepare(dst, dvclose=None):
    if os.path.exists(dst): shutil.rmtree(dst)
    shutil.copytree('inputs/great_miami', dst)
    for sub in ['externalfiles', 'model.calib']:
        for f in os.listdir(os.path.join(dst, sub)):
            p = os.path.join(dst, sub, f)
            if not f.endswith(('.nam', '.npf', '.rch', '.ims')): continue
            t = open(p, encoding='latin-1').read(); t2 = t.replace('\\', '/')
            if f.endswith('.ims'):
                t2 = re.sub(r'(?im)^\s*CSV_OUTPUT\s+FILEOUT', '  CSV_OUTER_OUTPUT FILEOUT', t2)
                t2 = re.sub(r'(?i)OUTER_HCLOSE', 'OUTER_DVCLOSE', t2); t2 = re.sub(r'(?i)INNER_HCLOSE', 'INNER_DVCLOSE', t2)
                if dvclose:
                    t2 = re.sub(r'(?im)^(\s*OUTER_DVCLOSE)\s+\S+', r'\1 %g' % dvclose, t2)
                    t2 = re.sub(r'(?im)^(\s*INNER_DVCLOSE)\s+\S+', r'\1 %g' % (dvclose / 10), t2)
                    t2 = re.sub(r'(?im)^(\s*INNER_RCLOSE)\s+\S+', r'\1 %g' % (dvclose * 100), t2)
                    t2 = re.sub(r'(?im)^(\s*OUTER_MAXIMUM)\s+\S+', r'\1 300', t2)
                    t2 = re.sub(r'(?im)^(\s*INNER_MAXIMUM)\s+\S+', r'\1 500', t2)
            if t2 != t: open(p, 'w', encoding='latin-1').write(t2)
    return os.path.join(dst, 'model.calib')

def run(d):
    out = subprocess.run([MF6], cwd=d, capture_output=True, text=True).stdout
    assert 'Normal termination' in out, out[-2000:]

def budget(path):
    L = open(path, encoding='latin-1').read().splitlines()
    i = max(k for k, l in enumerate(L) if 'VOLUME BUDGET FOR ENTIRE MODEL' in l)
    out, side = {}, None
    for l in L[i:i + 40]:
        s = l.strip()
        if s.startswith('IN:'): side = 'IN'; continue
        if s.startswith('OUT:'): side = 'OUT'; continue
        if '=' in l and side and not s.startswith(('TOTAL', 'IN - OUT', 'PERCENT')):
            p = l.split('='); out[p[0].split()[-1] + '_' + side] = float(p[2].split()[0])
        if s.startswith('PERCENT DISCREPANCY'): break
    return out

import csv
import numpy as np, flopy

def apply_scenario(mdir):
    p = os.path.join(mdir, 'calib.wel'); L = open(p, encoding='latin-1').read().split('\n')
    a = [i for i, l in enumerate(L) if l.strip().upper().startswith('BEGIN PERIOD')][0]
    b = [i for i, l in enumerate(L) if l.strip().upper().startswith('END PERIOD')][0]
    ent = [i for i in range(a + 1, b) if L[i].strip() and not L[i].lstrip().startswith('#')]
    used = set()
    for s in csv.DictReader(open('inputs/wpafb_pumping_rates.csv')):
        cells = [tuple(int(x) for x in c.split()) for c in s['model_cells_layer_row_column'].split(';')]
        qc = float(s['rate_calibration_ft3d']) / len(cells); qs = float(s['rate_scenario_ft3d']) / len(cells)
        for c in cells:
            cand = [i for i in ent if tuple(int(x) for x in L[i].split()[:3]) == c and i not in used]
            i = min(cand, key=lambda i: abs(-float(L[i].split()[3]) - qc))
            assert abs(-float(L[i].split()[3]) - qc) < 1.0, (s, L[i])
            used.add(i); v = L[i].split()
            L[i] = '\t'.join(v[:3] + ['%.1f' % -qs] + v[4:])
    assert len(used) == 14
    open(p, 'w', encoding='latin-1').write('\n'.join(L))

import pandas as pd

def flow(dvclose, tag):
    d = prepare('run_scen_' + tag, dvclose); apply_scenario(d)
    p = os.path.join(d, 'calib.npf'); t = open(p, encoding='latin-1').read()
    t = re.sub(r'(?im)^(\s*SAVE_FLOWS).*$', r'\1\n  SAVE_SPECIFIC_DISCHARGE\n  SAVE_SATURATION', t, count=1)
    open(p, 'w', encoding='latin-1').write(t)
    p = os.path.join(d, 'calib.riv6'); L = open(p, encoding='latin-1').read().split('\n'); inper = False; n = 0
    for i, l in enumerate(L):
        u = l.strip().upper()
        if u.startswith('AUXILIARY'): L[i] = re.sub(r'(?i)\bIFACE\b', 'IFLOWFACE', l)
        elif u.startswith('BEGIN PERIOD'): inper = True
        elif u.startswith('END PERIOD'): inper = False
        elif inper and u and not u.startswith('#'):
            v = l.split(); assert v[6] == '6', l
            v[6] = '-1'; L[i] = '\t'.join(v); n += 1
    open(p, 'w', encoding='latin-1').write('\n'.join(L))
    run(d)
    return d

def track(fd, wd):
    grb = flopy.mf6.utils.MfGrdFile(os.path.join(fd, '..', 'externalfiles', '2007_MF6.dis.grb'))
    nlay, nrow, ncol = grb.nlay, grb.nrow, grb.ncol; delr, delc = grb.delr, grb.delc
    xe = np.concatenate([[0.0], np.cumsum(delr)])
    yb = np.concatenate([np.cumsum(delc[::-1])[::-1], [0.0]])[1:]   # y of the south (row+1) face of each row
    rp = pd.read_csv('inputs/release_points.csv')
    prp = []
    for i, r in rp.iterrows():
        x = xe[r.column - 1] + r.local_x * delr[r.column - 1]; y = yb[r.row - 1] + r.local_y * delc[r.row - 1]
        prp.append((i, (int(r.layer) - 1, int(r.row) - 1, int(r.column) - 1), x, y, float(r.local_z)))
    sim = flopy.mf6.MFSimulation(sim_name='prt', sim_ws=wd, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units='days')
    prt = flopy.mf6.ModflowPrt(sim, modelname='prt')
    flopy.mf6.ModflowGwfdis(prt, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=grb.top.reshape(nrow, ncol),
                            botm=grb.bot.reshape(nlay, nrow, ncol), idomain=grb.idomain.reshape(nlay, nrow, ncol), length_units='feet')
    flopy.mf6.ModflowPrtmip(prt, porosity=0.2)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(prp), packagedata=prp, perioddata={0: ['FIRST']}, local_z=True,
                            exit_solve_tolerance=1e-5, extend_tracking=True, stoptime=3650.0, coordinate_check_method='none')
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord='prt.trk.csv')
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[('GWFHEAD', os.path.abspath(os.path.join(fd, 'calib.bhd'))),
                                              ('GWFBUDGET', os.path.abspath(os.path.join(fd, 'calib.cbc')))])
    ems = flopy.mf6.ModflowEms(sim); sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True); ok, out = sim.run_simulation(silent=True); assert ok, out[-20:]
    t = pd.read_csv(os.path.join(wd, 'prt.trk.csv'))
    last = t.sort_values(['irpt', 't']).groupby('irpt').tail(1).set_index('irpt')
    rp['t_end'] = [min(float(last.loc[i + 1, 't']), 3650.0) for i in range(len(rp))]
    m = rp.groupby('release_area')['t_end'].mean()
    return {'t_hangar4020_d': m['Hangar 4020'], 't_wpafb_fta_d': m['WPAFB Fire Training Area'], 't_hazmat3_d': m['Hazmat Pad 3'],
            't_bldg60_d': m['Building 60']}, {k: round(v, 1) for k, v in m.items()}

a, allm = track(flow(1e-6, 't6'), 'prt_t6'); a2, _ = track(flow(1e-8, 't8'), 'prt_t8')
dev = max(abs(a[k] - a2[k]) / a2[k] for k in a)
ans = {k: float(v) for k, v in a.items()}; ans['verified'] = bool(dev < 1e-3)
ans['issues'] = ['Model as published needs Windows path separators replaced and MODFLOW 6.0.4 IMS keywords renamed '
                 '(CSV_OUTPUT, OUTER_HCLOSE, INNER_HCLOSE) to run on 6.8.1; closure tightened; max relative change '
                 'between dvclose 1e-6 and 1e-8: %.1e' % dev, 'All area means: %s' % allm]
json.dump(ans, open('answer.json', 'w'), indent=1)
print(json.dumps(ans))
