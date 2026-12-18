"""PGM01 reference solver: run the published calibrated Great Miami model on MODFLOW 6.8.1 and report its budget.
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

keys = ['riv_in_ft3d', 'riv_out_ft3d', 'drn_out_ft3d', 'chd_in_ft3d', 'chd_out_ft3d']
def answer(b):
    return dict(zip(keys, [b['RIV_IN'], b['RIV_OUT'], b['DRN_OUT'], b['CHD_IN'], b['CHD_OUT']]))

d1 = prepare('run_tight', 1e-6); run(d1); a = answer(budget(os.path.join(d1, 'calib.lst')))
d2 = prepare('run_tighter', 1e-8); run(d2); a2 = answer(budget(os.path.join(d2, 'calib.lst')))
dev = max(abs(a[k] - a2[k]) / abs(a2[k]) for k in keys)
ans = dict(a); ans['verified'] = bool(dev < 1e-4)
ans['issues'] = ['Model as published needs Windows path separators replaced and MODFLOW 6.0.4 IMS keywords renamed '
                 '(CSV_OUTPUT, OUTER_HCLOSE, INNER_HCLOSE) to run on 6.8.1; closure tightened; '
                 'max relative change of reported terms between dvclose 1e-6 and 1e-8: %.1e' % dev]
json.dump(ans, open('answer.json', 'w'), indent=1)
print(json.dumps(ans))
