"""PNV02 reference solver. Workspace contains only inputs/ (inputs/neversink_optimal, inputs/calibration_targets.csv).
Runs the calibrated model on MODFLOW 6.8.1 (path and IMS-keyword fixes only), forms the simulated equivalents of the
calibration targets as the request defines them, and writes the fit statistics to answer.json."""
import os, re, shutil, subprocess, json
import numpy as np, pandas as pd, flopy

MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'
WS = os.getcwd()
SRC = os.path.join(WS, 'inputs', 'neversink_optimal')
MOD = os.path.join(WS, 'work', 'model')


def prepare(src, dst):
    if os.path.exists(dst): shutil.rmtree(dst)
    shutil.copytree(src, dst)
    changed = []
    for f in sorted(os.listdir(dst)):
        p = os.path.join(dst, f)
        if os.path.getsize(p) > 2_000_000 or f.endswith('.dat') or f.endswith('.tif'):
            continue
        txt = open(p).read()
        new = re.sub(r"'(?:\.\\)+", "'./", txt)
        if new != txt:
            os.chmod(p, 0o644); open(p, 'w').write(new); changed.append(f)
    p = os.path.join(dst, 'mfsim.ims')
    txt = open(p).read()
    new = re.sub(r'(?im)^\s*OUTER_RCLOSEBND.*\n', '', txt)
    new = re.sub(r'(?i)OUTER_HCLOSE', 'OUTER_DVCLOSE', new)
    new = re.sub(r'(?i)INNER_HCLOSE', 'INNER_DVCLOSE', new)
    os.chmod(p, 0o644); open(p, 'w').write(new)
    return changed


changed = prepare(SRC, MOD)
r = subprocess.run([MF6], cwd=MOD, capture_output=True, text=True)
assert 'Normal termination' in r.stdout, r.stdout[-2000:]

sim = flopy.mf6.MFSimulation.load(sim_ws=MOD, load_only=['dis', 'npf'], verbosity_level=0)
m = sim.get_model()
top = m.dis.top.array; botm = m.dis.botm.array; hk = m.npf.k.array
tops = np.concatenate([top[None], botm[:-1]])
h = flopy.utils.HeadFile(os.path.join(MOD, 'neversink.hds')).get_data()

# layers per head-observation site from the model's own observation file
lines = [l.strip() for l in open(os.path.join(MOD, 'neversink.obs'))]
s = [i for i, l in enumerate(lines) if l.lower().startswith('begin continuous')][0]
e = [i for i, l in enumerate(lines) if l.lower().startswith('end continuous')][0]
sites = {}
for l in lines[s + 1:e]:
    p = l.split()
    if len(p) == 5:
        sites.setdefault(p[0].lower(), []).append((int(p[2]) - 1, int(p[3]) - 1, int(p[4]) - 1))

issues = ['Windows-style relative paths (.\\) in OPEN/CLOSE records of %s replaced by ./' % ', '.join(changed),
          'mfsim.ims: OUTER_HCLOSE/INNER_HCLOSE renamed OUTER_DVCLOSE/INNER_DVCLOSE, OUTER_RCLOSEBND removed (MODFLOW 6.2 keywords); values unchanged']


def tw_head(cells):
    num = den = 0.0
    for k, i, j in cells:
        sat = max(0.0, min(tops[k, i, j], h[k, i, j]) - botm[k, i, j])
        t = hk[k, i, j] * sat
        num += t * h[k, i, j]; den += t
    if den <= 0:
        issues.append('zero transmissivity at %s; arithmetic mean used' % str(cells))
        return float(np.mean([h[c] for c in cells]))
    return num / den


hdr, row = open(os.path.join(MOD, 'neversink.sfr.obs.output.csv')).read().split('\n')[:2]
q = {k: -float(v) for k, v in zip(hdr.split(','), row.split(','))}

tg = pd.read_csv(os.path.join(WS, 'inputs', 'calibration_targets.csv'), dtype={'model_obs_name': str})
phi = {'head': 0.0, 'flux': 0.0, 'land_surface': 0.0}
hres = []
for _, t in tg.iterrows():
    if t.group == 'head':
        res = t.observed - tw_head(sites[str(t.model_obs_name).lower()])
        hres.append(res)
    elif t.group == 'flux':
        res = t.observed - q[str(t.model_obs_name)]
    else:
        hs = h[int(t.layer) - 1, int(t.row) - 1, int(t.column) - 1]
        res = t.observed - hs
        if hs <= t.observed:
            continue  # inequality satisfied: no contribution
    phi[t.group] += (t.weight * res) ** 2
hres = np.array(hres)
ans = {'phi_head': phi['head'], 'phi_flux': phi['flux'], 'phi_land_surface': phi['land_surface'],
       'head_mean_residual_m': float(hres.mean()), 'head_rmse_m': float(np.sqrt((hres ** 2).mean())),
       'verified': len(hres) == 448, 'issues': issues}
json.dump(ans, open(os.path.join(WS, 'answer.json'), 'w'), indent=1)
print(json.dumps(ans))
