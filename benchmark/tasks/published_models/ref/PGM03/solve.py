"""PGM03 reference solver: calibrated Great Miami model and the contributing-area pumping scenario
(inputs/wpafb_pumping_rates.csv applied to the Well package) on MODFLOW 6.8.1; report budget changes and drawdowns.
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

def results(dvclose, tag):
    dc = prepare('run_calib_' + tag, dvclose); run(dc)
    ds = prepare('run_scen_' + tag, dvclose); apply_scenario(ds); run(ds)
    bc, bs = budget(os.path.join(dc, 'calib.lst')), budget(os.path.join(ds, 'calib.lst'))
    hc = flopy.utils.HeadFile(os.path.join(dc, 'calib.bhd')).get_data(); hs = flopy.utils.HeadFile(os.path.join(ds, 'calib.bhd')).get_data()
    dd = lambda l, r, c: float(hc[l - 1, r - 1, c - 1] - hs[l - 1, r - 1, c - 1])
    return {'riv_in_increase_ft3d': bs['RIV_IN'] - bc['RIV_IN'], 'riv_out_decrease_ft3d': bc['RIV_OUT'] - bs['RIV_OUT'],
            'drawdown_b4_ft': dd(1, 108, 234), 'drawdown_a1_ft': dd(1, 104, 275), 'drawdown_ew1_ft': dd(2, 105, 244)}, bs['WEL_OUT'] - bc['WEL_OUT']

a, dq = results(1e-6, 't6'); a2, _ = results(1e-8, 't8')
dev = max(abs(a[k] - a2[k]) / max(abs(a2[k]), 1.0) for k in a)
ans = dict(a); ans['verified'] = bool(dev < 1e-3)
ans['issues'] = ['Model as published needs Windows path separators replaced and MODFLOW 6.0.4 IMS keywords renamed '
                 '(CSV_OUTPUT, OUTER_HCLOSE, INNER_HCLOSE) to run on 6.8.1; closure tightened; max relative change '
                 'between dvclose 1e-6 and 1e-8: %.1e; total withdrawal increase %.1f ft3/d' % (dev, dq)]
json.dump(ans, open('answer.json', 'w'), indent=1)
print(json.dumps(ans))
