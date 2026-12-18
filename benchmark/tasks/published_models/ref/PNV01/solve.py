"""PNV01 reference solver. Run from a fresh workspace that contains only inputs/ (with inputs/neversink_optimal).
Makes the two changes needed for MODFLOW 6.8.1 on Linux (Windows '.\\' paths in OPEN/CLOSE records; IMS keywords
of MODFLOW 6.2), runs the model, reads the SFR observation output and the listing-file budget, writes answer.json."""
import os, re, shutil, subprocess, json

MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'
WS = os.getcwd()
SRC = os.path.join(WS, 'inputs', 'neversink_optimal')
MOD = os.path.join(WS, 'work', 'model')


def prepare(src, dst):
    """Copy the archived model and make only the changes needed to run it on MODFLOW 6.8.1 (Linux)."""
    if os.path.exists(dst): shutil.rmtree(dst)
    shutil.copytree(src, dst)
    changed = []
    for f in sorted(os.listdir(dst)):
        p = os.path.join(dst, f)
        if os.path.getsize(p) > 2_000_000 or f.endswith('.dat') or f.endswith('.tif'):
            continue  # array data files: no paths inside
        txt = open(p).read()
        new = re.sub(r"'(?:\.\\)+", "'./", txt)  # '.\.\top.dat' -> './top.dat'
        if new != txt:
            os.chmod(p, 0o644); open(p, 'w').write(new); changed.append(f)
    p = os.path.join(dst, 'mfsim.ims')
    txt = open(p).read()
    new = re.sub(r'(?im)^\s*OUTER_RCLOSEBND.*\n', '', txt)
    new = re.sub(r'(?i)OUTER_HCLOSE', 'OUTER_DVCLOSE', new)
    new = re.sub(r'(?i)INNER_HCLOSE', 'INNER_DVCLOSE', new)
    os.chmod(p, 0o644); open(p, 'w').write(new)
    return changed


def run(d):
    r = subprocess.run([MF6], cwd=d, capture_output=True, text=True)
    assert 'Normal termination' in r.stdout, r.stdout[-2000:]


def budget(listfile):
    lines = open(listfile).read().splitlines()
    start = [i for i, l in enumerate(lines) if 'VOLUME BUDGET FOR ENTIRE MODEL' in l][-1]
    out, sec = {}, None
    for l in lines[start:start + 40]:
        s = l.strip()
        if s.startswith('IN:'): sec = 'IN'
        elif s.startswith('OUT:'): sec = 'OUT'
        elif 'TOTAL' in s: continue
        elif s.startswith('PERCENT DISCREPANCY'):
            out['pd'] = float(s.split('=')[-1]); continue
        m = re.match(r'^\s*(\S+)\s*=\s*([-\d.E+]+)\s+(\S+)\s*=\s*([-\d.E+]+)\s+(\S+)', l)
        if m and sec:
            out[(m.group(3), sec)] = float(m.group(4))
    return out


changed = prepare(SRC, MOD)
run(MOD)
hdr, row = open(os.path.join(MOD, 'neversink.sfr.obs.output.csv')).read().split('\n')[:2]
obs = dict(zip(hdr.split(','), row.split(',')))
b = budget(os.path.join(MOD, 'neversink.list'))
ans = {
    'q_01436500_m3d': -float(obs['1436500']),
    'q_01366650_m3d': -float(obs['1366650']),
    'sfr_leakage_to_aquifer_m3d': b[('SFR', 'IN')],
    'gw_discharge_to_sfr_m3d': b[('SFR', 'OUT')],
    'chd_inflow_m3d': b[('CHD', 'IN')],
    'chd_outflow_m3d': b[('CHD', 'OUT')],
}
ans['verified'] = abs(b['pd']) < 0.01
ans['issues'] = ['Windows-style relative paths (.\\) in OPEN/CLOSE records of %s replaced by ./ so MODFLOW 6.8.1 on Linux can open the files' % ', '.join(changed),
                 'mfsim.ims uses MODFLOW 6.2 keywords: OUTER_HCLOSE/INNER_HCLOSE renamed OUTER_DVCLOSE/INNER_DVCLOSE, OUTER_RCLOSEBND removed (no longer supported); closure values unchanged']
json.dump(ans, open(os.path.join(WS, 'answer.json'), 'w'), indent=1)
print(json.dumps(ans))
