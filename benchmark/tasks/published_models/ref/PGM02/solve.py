"""PGM02 reference solver: run the published calibrated Great Miami model on MODFLOW 6.8.1 and compute the
calibration fit at the 124 observation wells from the model's own head observations and inputs/measured_heads.csv.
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

import csv, math
def stats(obs_csv):
    r = list(csv.reader(open(obs_csv)))
    sim = {n.strip().upper(): float(v) for n, v in zip(r[0][1:], r[1][1:])}
    m = list(csv.DictReader(open('inputs/measured_heads.csv')))
    res = [float(x['measured_head_ft']) - sim[x['well_id'].upper()] for x in m]
    new = [float(x['measured_head_ft']) - sim[x['well_id'].upper()] for x in m if x['measurement_date'] in ('2018', '2019')]
    assert len(res) == 124 and len(new) == 99
    n = len(res)
    return {'rmse_ft': math.sqrt(sum(x * x for x in res) / n), 'mad_ft': sum(abs(x) for x in res) / n,
            'mean_residual_ft': sum(res) / n, 'pct_within_10ft': 100.0 * sum(abs(x) <= 10.0 for x in res) / n,
            'rmse_2018_2019_ft': math.sqrt(sum(x * x for x in new) / len(new))}

d1 = prepare('run_tight', 1e-6); run(d1); a = stats(os.path.join(d1, 'calib.ob_gw_out_head.csv'))
d2 = prepare('run_tighter', 1e-8); run(d2); a2 = stats(os.path.join(d2, 'calib.ob_gw_out_head.csv'))
dev = max(abs(a[k] - a2[k]) for k in a)
ans = dict(a); ans['verified'] = bool(dev < 1e-3)
ans['issues'] = ['Model as published needs Windows path separators replaced and MODFLOW 6.0.4 IMS keywords renamed '
                 '(CSV_OUTPUT, OUTER_HCLOSE, INNER_HCLOSE) to run on 6.8.1; closure tightened; '
                 'max change of reported statistics between dvclose 1e-6 and 1e-8: %.1e' % dev,
                 'Measured values used as given (mixed NGVD 29 / NAVD 88), as USGS did.']
json.dump(ans, open('answer.json', 'w'), indent=1)
print(json.dumps(ans))
