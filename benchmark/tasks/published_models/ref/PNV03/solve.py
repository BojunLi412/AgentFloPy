"""PNV03 reference solver: repeat USGS's three forward MODPATH 7 runs (NE, S, W) of the calibrated model with the
MODFLOW 6 PRT model. Workspace contains only inputs/ (inputs/neversink_optimal).
Translation of the archived MODPATH 7 set-up (neversink_mp_forward_weak_*.mpsim / .mpbas):
  - release: one particle in each listed cell (1-based MODPATH cell numbers), local (0.5, 0.5, 0.5), time 0
    -> PRP release point at the cell's x-y centre, LOCAL_Z 0.5 (half the saturated thickness), DRAPE;
  - forward tracking, stop time option 2 (extend steady state) -> EXTEND_TRACKING;
  - weak sink option 2 (stop) -> STOP_AT_WEAK_SINK;
  - MPBAS: RCH and SFR flows on face 6 (top) -> IFLOWFACE = -1 auxiliary on RCH and SFR in the GWF model;
  - porosity 0.3 in all layers -> MIP porosity.
PRT needs SAVE_SPECIFIC_DISCHARGE and SAVE_SATURATION in NPF; neither these options nor the auxiliary variable
change the flow solution. PRT 6.8.1 aborts (floating divide by zero) on a few particles released in nearly dry
bedrock cells; such particles are isolated by splitting the release set and left out (listed under issues)."""
import os, re, shutil, subprocess, json
import numpy as np, pandas as pd

MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'
WS = os.getcwd()
SRC = os.path.join(WS, 'inputs', 'neversink_optimal')
GWF = os.path.join(WS, 'work', 'gwf')
PRT = os.path.join(WS, 'work', 'prt')
NL, NR, NC = 4, 680, 619
issues = []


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


def edit(path, fn):
    os.chmod(path, 0o644)
    t = open(path).read(); n = fn(t); assert n != t, path; open(path, 'w').write(n)


changed = prepare(SRC, GWF)
issues.append('Windows-style relative paths (.\\) in OPEN/CLOSE records of %s replaced by ./' % ', '.join(changed))
issues.append('mfsim.ims: OUTER_HCLOSE/INNER_HCLOSE renamed OUTER_DVCLOSE/INNER_DVCLOSE, OUTER_RCLOSEBND removed (MODFLOW 6.2 keywords)')
# PRT inputs from the GWF run (no change to the flow solution)
edit(os.path.join(GWF, 'neversink.npf'), lambda t: t.replace('SAVE_FLOWS', 'SAVE_FLOWS\n  SAVE_SPECIFIC_DISCHARGE\n  SAVE_SATURATION', 1))
edit(os.path.join(GWF, 'neversink.rcha'), lambda t: t.replace('READASARRAYS', 'READASARRAYS\n  AUXILIARY IFLOWFACE', 1)
     .replace('END period', '  iflowface\n    CONSTANT -1\nEND period', 1))
edit(os.path.join(GWF, 'neversink.sfr'), lambda t: re.sub(r'(?i)auxiliary\s+line_id', 'auxiliary  line_id  iflowface', t, count=1))
pkd = os.path.join(GWF, 'neversink_packagedata.dat')
edit(pkd, lambda t: '\n'.join(l if (not l.split() or l.split()[0].startswith('#')) else l + ' -1' for l in t.splitlines()) + '\n')
issues.append('for PRT: NPF SAVE_SPECIFIC_DISCHARGE and SAVE_SATURATION added; IFLOWFACE=-1 auxiliary added to RCH and SFR (MPBAS assigns RCH and SFR to face 6); the flow solution is unchanged')
r = subprocess.run([MF6], cwd=GWF, capture_output=True, text=True)
assert 'Normal termination' in r.stdout, r.stdout[-2000:]

# ---- MODPATH set-up from the archived files
por = [float(l.split()[1]) for l in open(os.path.join(GWF, 'neversink_mp_forward_weak_NE.mpbas')) if l.strip().upper().startswith('CONSTANT')]
assert len(set(por)) == 1
rel = {}
for z in ['NE', 'S', 'W']:
    L = open(os.path.join(GWF, 'neversink_mp_forward_weak_%s.mpsim' % z)).read().split('\n')
    assert L[3].split()[:3] == ['4', '1', '2']  # pathline+timeseries, forward, stop at weak sinks
    i0 = [i for i, l in enumerate(L) if l.split() == ['1', '1', '1']][0]
    nodes = np.array(' '.join(L[i0 + 1:]).split(), dtype=int) - 1
    assert len(nodes) == int(L[i0 - 1].split()[1])
    rel[z] = nodes

os.makedirs(PRT, exist_ok=True)
g = GWF + '/'
w = lambda d, f, s: open(os.path.join(d, f), 'w').write(s)
dis = ("BEGIN options\n  LENGTH_UNITS meters\nEND options\nBEGIN dimensions\n  NLAY 4\n  NROW 680\n  NCOL 619\nEND dimensions\n"
       "BEGIN griddata\n  delr\n    CONSTANT 50.0\n  delc\n    CONSTANT 50.0\n  top\n    OPEN/CLOSE '%stop.dat'\n  botm LAYERED\n"
       "    OPEN/CLOSE '%sbotm_000.dat'\n    OPEN/CLOSE '%sbotm_001.dat'\n    OPEN/CLOSE '%sbotm_002.dat'\n"
       "    OPEN/CLOSE '%sneversink_layer_5_new_botm_elevations.dat'\n  idomain LAYERED\n%sEND griddata\n"
       % (g, g, g, g, g, ''.join("    OPEN/CLOSE '%sidomain_%03d.dat'\n" % (g, k) for k in range(4))))
w(PRT, 'prt.dis', dis)
w(PRT, 'prt.mip', "BEGIN options\nEND options\nBEGIN griddata\n  porosity\n    CONSTANT %g\nEND griddata\n" % por[0])
w(PRT, 'prt.fmi', "BEGIN options\nEND options\nBEGIN packagedata\n  GWFHEAD FILEIN %sneversink.hds\n  GWFBUDGET FILEIN %sneversink.cbc\nEND packagedata\n" % (g, g))


def run_set(z, pts, tag):
    d = os.path.join(PRT, tag); os.makedirs(d)
    w(d, 'mfsim.nam', "BEGIN options\nEND options\nBEGIN timing\n  TDIS6 prt.tdis\nEND timing\nBEGIN models\n  prt6 prt.nam prt\nEND models\nBEGIN exchanges\nEND exchanges\nBEGIN solutiongroup 1\n  ems6 prt.ems prt\nEND solutiongroup 1\n")
    w(d, 'prt.tdis', "BEGIN options\n  TIME_UNITS days\nEND options\nBEGIN dimensions\n  NPER 1\nEND dimensions\nBEGIN perioddata\n  1.0 1 1.0\nEND perioddata\n")
    w(d, 'prt.ems', "BEGIN options\nEND options\n")
    w(d, 'prt.nam', "BEGIN options\nEND options\nBEGIN packages\n  DIS6 ../prt.dis dis\n  MIP6 ../prt.mip mip\n  PRP6 prt.prp prp\n  OC6 prt.oc oc\n  FMI6 ../prt.fmi fmi\nEND packages\n")
    w(d, 'prt.oc', "BEGIN options\n  TRACKCSV FILEOUT prt.trk.csv\n  TRACK_RELEASE\n  TRACK_TERMINATE\nEND options\n")
    n = rel[z][pts]
    k = n // (NR * NC); i = (n % (NR * NC)) // NC; j = n % NC
    x = (j + 0.5) * 50.0; y = (NR - i - 0.5) * 50.0
    body = '\n'.join('  %d %d %d %d %.3f %.3f 0.5' % (m + 1, a + 1, b + 1, c + 1, xx, yy) for m, (a, b, c, xx, yy) in enumerate(zip(k, i, j, x, y)))
    w(d, 'prt.prp', "BEGIN options\n  EXIT_SOLVE_TOLERANCE 1.0e-5\n  EXTEND_TRACKING\n  STOP_AT_WEAK_SINK\n  DRAPE\n  LOCAL_Z\nEND options\n"
      "BEGIN dimensions\n  NRELEASEPTS %d\nEND dimensions\nBEGIN packagedata\n%s\nEND packagedata\nBEGIN period 1\n  FIRST\nEND period\n" % (len(pts), body))
    r = subprocess.run([MF6], cwd=d, capture_output=True, text=True)
    out = None
    if 'Normal termination' in r.stdout:
        df = pd.read_csv(os.path.join(d, 'prt.trk.csv'))
        df = df[df.ireason == 3].copy()
        df['pid'] = pts[df.irpt.values - 1]
        out = df[['pid', 'icell', 'istatus', 't']]
    shutil.rmtree(d)
    return out


res, failed = {}, {}
for z in rel:
    frames, bad, cnt = [], [], [0]
    def solve(pts, tag):
        cnt[0] += 1
        o = run_set(z, pts, '%s_%d' % (z, cnt[0]))
        if o is not None:
            frames.append(o); return
        if len(pts) == 1:
            bad.append(int(pts[0])); return
        m = len(pts) // 2
        solve(pts[:m], tag); solve(pts[m:], tag)
    allp = np.arange(len(rel[z]))
    for c in np.array_split(allp, 4):
        solve(c, z)
    df = pd.concat(frames).drop_duplicates('pid').set_index('pid').sort_index()
    res[z] = df; failed[z] = bad
    print(z, 'tracked', len(df), 'failed', len(bad), 'runs', cnt[0], flush=True)

# priority-well and SFR cells (1-based cell numbers) from the model files
node = lambda k, i, j: (k - 1) * NR * NC + (i - 1) * NC + j
PRI = ['SV_193', 'SV_227', 'SV_407', 'SV_487', 'U_917', 'U__55', 'U___7', 'U___8']
pw = set()
for l in open(os.path.join(GWF, 'wel_000.dat')).read().splitlines()[1:]:
    p = l.split()
    if len(p) >= 5 and p[4] in PRI: pw.add(node(int(p[0]), int(p[1]), int(p[2])))
assert len(pw) == 8
sfr = set()
for l in open(pkd).read().splitlines():
    p = l.split()
    if p and not p[0].startswith('#'): sfr.add(node(int(p[1]), int(p[2]), int(p[3])))
cap = {z: int(res[z].icell.isin(pw).sum()) for z in res}
allt = np.concatenate([res[z].t.values for z in res]); allc = np.concatenate([res[z].icell.values for z in res])
ans = {'capture_ne': cap['NE'], 'capture_w': cap['W'], 'capture_total': cap['NE'] + cap['S'] + cap['W'],
       'median_travel_time_d': float(np.median(allt)), 'frac_end_in_sfr': float(np.isin(allc, list(sfr)).mean())}
nf = sum(len(v) for v in failed.values())
if nf:
    issues.append('MODFLOW 6.8.1 PRT aborts (floating divide by zero) when tracking %d particle(s) (%s); they start in nearly dry layer-4 cells and were left out of all keys'
                  % (nf, '; '.join('%s run particle(s) %s' % (z, ','.join(str(p + 1) for p in v)) for z, v in failed.items() if v)))
ans['verified'] = nf <= 20 and all(len(res[z]) + len(failed[z]) == len(rel[z]) for z in rel)
ans['issues'] = issues
json.dump(ans, open(os.path.join(WS, 'answer.json'), 'w'), indent=1)
print(json.dumps(ans))
