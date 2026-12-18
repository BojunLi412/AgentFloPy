"""PPV03 reference solution (run with the workspace as current directory)"""
# ---- common part of the PV reference solutions (pasted into each ref/PPV0x/solve.py) ----
import os, re, shutil, struct, subprocess, json, time
import datetime as dt
import numpy as np
import pandas as pd

W = os.getcwd()
SRC = os.path.join(W, 'inputs', 'paradox_valley_mf6')
MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'
T0 = dt.date(1987, 10, 1)          # START_DATE_TIME of the model (scenario.tdis)
NLAY, NROW, NCOL = 7, 76, 48        # test.dis


def day(y, m, d):
    return (dt.date(y, m, d) - T0).days


def fix_binary_header(path):
    """the starting head / concentration files hold one header per layer; MODFLOW 6.8.1 reads a
    3-D array from one header followed by all values: rewrite as one header + the whole array"""
    b = open(path, 'rb').read()
    hdr, n = 52, NROW * NCOL
    if len(b) == hdr + 8 * n * NLAY:
        return
    assert len(b) == NLAY * (hdr + 8 * n), (path, len(b))
    vals = [np.frombuffer(b[k * (hdr + 8 * n) + hdr:(k + 1) * (hdr + 8 * n)], '<f8') for k in range(NLAY)]
    h = bytearray(b[:hdr])
    h[40:52] = struct.pack('<3i', NCOL, NROW * NLAY, 1)
    open(path, 'wb').write(bytes(h) + np.concatenate(vals).astype('<f8').tobytes())


def prepare(name):
    """copy the archived scene1 model and make it run on MODFLOW 6.8.1 (Linux)"""
    dst = os.path.join(W, 'runs', name)
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(SRC, dst)                      # follows links
    m = os.path.join(dst, 'model')
    for sub in ('scene1', 'externalfiles'):
        for f in os.listdir(os.path.join(m, sub)):
            p = os.path.join(m, sub, f)
            if f.lower().endswith(('.bhd', '.ucn')):
                continue
            s = open(p, 'rb').read()
            if b'\\' in s:                         # Windows paths
                open(p, 'wb').write(s.replace(b'\\', b'/'))
    # file names referenced with a different letter case than on disk
    for rel, pairs in {('scene1', 'transport.nam'): [('TVD.adv', 'tvd.adv'), ('scene1.SFT', 'scene1.sft')],
                       ('scene1', 'scenario1.nam'): [('Brine-time.wel', 'brine-time.wel')],
                       ('externalfiles', 'restart_conc.ic'): [('restart.ucn', 'RESTART.ucn')]}.items():
        p = os.path.join(m, *rel)
        s = open(p).read()
        for a, b in pairs:
            s = s.replace(a, b)
        open(p, 'w').write(s)
    fix_binary_header(os.path.join(m, 'externalfiles', 'start.bhd'))
    fix_binary_header(os.path.join(m, 'externalfiles', 'RESTART.ucn'))
    os.makedirs(os.path.join(dst, 'output', 'output.scen1'), exist_ok=True)
    # output control: keep the CSV budgets, observations and listing; skip the 1.5 GB of binary
    # heads / cell budgets / concentrations (no effect on any computed value)
    p = os.path.join(m, 'scene1', 'save_all.oc')
    s = open(p).read()
    s = re.sub(r'(?im)^\s*(BUDGET|HEAD)\s+FILEOUT.*\n', '', s)
    s = re.sub(r'(?im)^\s*SAVE\s+(BUDGET|HEAD).*\n', '', s)
    open(p, 'w').write(s)
    p = os.path.join(m, 'scene1', 'transport.oc')
    s = open(p).read()
    s = re.sub(r'(?im)^\s*CONCENTRATION\s+FILEOUT.*\n', '', s)
    s = re.sub(r'(?im)^\s*SAVE\s+CONCENTRATION.*\n', '', s)
    open(p, 'w').write(s)
    return dst


def run_parallel(dsts, timeout=1700):
    procs = []
    for d in dsts:
        fo = open(os.path.join(d, 'mf6_stdout.txt'), 'w')
        procs.append((d, subprocess.Popen([MF6], cwd=os.path.join(d, 'model', 'scene1'), stdout=fo,
                                          stderr=subprocess.STDOUT)))
    t = time.time()
    for d, p in procs:
        p.wait(timeout=max(1, timeout - (time.time() - t)))
        txt = open(os.path.join(d, 'mf6_stdout.txt')).read()
        assert 'Normal termination' in txt, (d, txt[-2000:])


def period_blocks(text):
    pat = re.compile(r'(?ims)^[ \t]*BEGIN[ \t]+PERIOD[ \t]+(\d+).*?^[ \t]*END[ \t]+PERIOD[^\n]*\n?')
    bl = [(int(mm.group(1)), mm.group(0), mm.start(), mm.end()) for mm in pat.finditer(text)]
    return text[:bl[0][2]], bl, text[bl[-1][3]:]


def results(dst):
    o = os.path.join(dst, 'output', 'output.scen1')
    T = pd.read_csv(os.path.join(o, 'S1Tbudget.csv'))
    F = pd.read_csv(os.path.join(o, 'S1FlowBudget.csv'))
    C = pd.read_csv(os.path.join(o, 'near_Bedrock_conc.csv'))
    D = pd.read_csv(os.path.join(o, 'Dolores.csv'))
    for X in (T, F, C, D):
        X.columns = [c.strip().upper() for c in X.columns]
    return T, F, C, D


def months_2021_2025(df):
    """rows of the 60 monthly stress periods January 2021 - December 2025 (one time step each)"""
    t = df['TIME'].values
    sel = df[(t > day(2021, 1, 1) + 0.5) & (t <= day(2026, 1, 1) + 1e-6)]
    assert len(sel) == 60, len(sel)
    return sel


def net_streams(T):
    return T['SFT(STREAMS)_OUT'] - T['SFT(STREAMS)_IN']


def five_year(dst):
    T, F, C, D = results(dst)
    s, f, c, d = months_2021_2025(T), months_2021_2025(F), months_2021_2025(C), months_2021_2025(D)
    return {'streams': net_streams(s).mean(),
            'et': s['EVTA(SSM_EVT-1)_OUT'].mean(),
            'pvu': (s['MWT(PVU)_OUT'] - s['MWT(PVU)_IN']).mean(),
            'irrig': f['RCHA(IRRIG)_IN'].mean(),
            'conc_mgL': 1000.0 * c['NEAR_BEDROCK_C124'].mean(),     # model concentration unit kg/m3
            'q_down': d['DOWN_Q'].mean()}


def period_starting(y, m, d):
    """1-based stress period that starts on the given date (scenario.tdis)"""
    txt = open(os.path.join(SRC, 'model', 'externalfiles', 'scenario.tdis')).read()
    blk = re.search(r'(?is)BEGIN\s+PERIODDATA(.*?)END\s+PERIODDATA', txt).group(1)
    perlen = [float(l.split()[0]) for l in blk.split('\n') if l.strip() and not l.strip().startswith('#')]
    start = np.r_[0.0, np.cumsum(perlen)[:-1]]
    k = int(np.where(np.abs(start - day(y, m, d)) < 1e-6)[0][0])
    return k + 1


def zero_irrigation_from(dst, kper):
    """irrigation-return recharge = second RCH package ('irrig', testy.rch): zero from period kper on"""
    p = os.path.join(dst, 'model', 'externalfiles', 'testy.rch')
    pre, bl, post = period_blocks(open(p).read())
    keep = ''.join(b for i, b, _, _ in bl if i < kper)
    open(p, 'w').write(pre + keep + f'\nBEGIN PERIOD {kper}\n  RECHARGE\n    CONSTANT 0.0\nEND PERIOD\n' + post)


def read_ts(path):
    L = open(path).read().split('\n')
    i0 = [i for i, l in enumerate(L) if l.strip().upper().startswith('BEGIN TIMESERIES')][0]
    i1 = [i for i, l in enumerate(L) if l.strip().upper().startswith('END TIMESERIES')][0]
    rec = [[float(x) for x in l.split()] for l in L[i0 + 1:i1] if l.strip() and not l.strip().startswith('#')]
    return L[:i0 + 1], rec, L[i1:]


def write_ts(path, head, rec, tail):
    body = [' '.join('%.6f' % x for x in r) for r in rec]
    open(path, 'w').write('\n'.join(head + body + tail) + '\n')


# ---- PPV03: scenario 5 = 5-year drought from December 2020 (no PVU pumping, as scenario 1) ----
k2021 = period_starting(2021, 1, 1)                      # 441
dec2020 = day(2020, 12, 1)
s5 = prepare('scenario5')
ext = os.path.join(s5, 'model', 'externalfiles')
meas = pd.read_csv(os.path.join(W, 'inputs', 'drought_inflow_2020_2021.csv'))
meas_d = {tuple(map(int, str(r['month']).split('-'))): float(r['inflow_m3_per_d']) for _, r in meas.iterrows()}
# (1) Dolores River inflow at the upstream gage: SFR reach 9 INFLOW = time series 'Q' (Dolores_Qnewer.ts, m3/d, stepwise)
p = os.path.join(ext, 'Dolores_Qnewer.ts')
head, rec, tail = read_ts(p)
def ymd(t):
    D = T0 + dt.timedelta(days=t)
    return D.year, D.month, D.day
mon = {}
for t, v in rec:
    y, m, d = ymd(t)
    if t < dec2020 and d == 1 and y in (2002, 2018, 2020):     # measured monthly flows of the drought years
        mon.setdefault(m, []).append(v)
mon[12].append(meas_d[(2020, 12)])                              # December 2020 is not in the base record
assert all(len(v) == 3 for v in mon.values())
avg = {m: float(np.mean(v)) for m, v in mon.items()}
new = [r for r in rec if r[0] < dec2020]
new += [[day(y, m, 1), q] for (y, m), q in sorted(meas_d.items())]          # measured months, Dec 2020 - Jun 2021
july16 = day(2021, 7, 16)
new += [[t, avg[ymd(t)[1]]] for t, v in rec if t >= july16]                  # scenario-1 change dates, drought values
write_ts(p, head, new, tail)
# (2) West Paradox Creek inflow (reach 125, series 'Buckeye'): base flow 1,223 m3/d from December 2020 on
p = os.path.join(ext, 'Buckeye_base.ts')
head, rec, tail = read_ts(p)
rec = [r for r in rec if r[0] < dec2020] + [[dec2020, 1223.0], [rec[-1][0], 1223.0]]
write_ts(p, head, rec, tail)
# (3) precipitation recharge: time-array series 'RCH' (paradox-prism.tas): zero from December 2020
p = os.path.join(ext, 'paradox-prism.tas')
s = open(p).read()
def zero_tas(mm):
    return mm.group(1) + ('0.0' if float(mm.group(2)) >= dec2020 - 1e-6 else mm.group(3))
s = re.sub(r'(?is)(BEGIN\s+TIME\s+(\S+)\s+CONSTANT\s+)(\S+)', zero_tas, s)
open(p, 'w').write(s)
# (4) irrigation: no return-flow recharge and no diversion from West Paradox Creek from January 2021
zero_irrigation_from(s5, k2021)
p = os.path.join(s5, 'model', 'scene1', 'transient.sfr')
s = open(p).read()
pre, bl, post = period_blocks(s)
div = sorted({int(mm.group(1)) for i, b, _, _ in bl for mm in re.finditer(r'(?im)^\s*(\d+)\s+RUNOFF\s+(-\d\S*)', b)})
assert div == [151], div                                       # Galloway Ditch diversion (negative runoff)
out = []
for i, b, _, _ in bl:
    if i >= k2021:
        body = [l for l in b.split('\n')[1:-1] if l.strip() and not l.strip().upper().startswith('END')]
        body = [l for l in body if not re.match(r'\s*151\s+RUNOFF', l, re.I)]
        if not body:
            continue
        b = b.split('\n')[0] + '\n' + '\n'.join(body) + '\nEND PERIOD\n'
    out.append(b)
open(p, 'w').write(pre + ''.join(out) + f'\nBEGIN PERIOD {k2021}\n  151 RUNOFF 0.0\nEND PERIOD\n' + post)
s1 = prepare('scenario1')
run_parallel([s5, s1])
r5, r1 = five_year(s5), five_year(s1)
ans = {'tds_to_streams_kg_per_d': r5['streams'],
       'tds_to_et_kg_per_d': r5['et'],
       'change_tds_to_streams_pct': 100.0 * (r5['streams'] - r1['streams']) / r1['streams'],
       'river_tds_near_bedrock_mg_per_l': r5['conc_mgL'],
       'river_flow_near_bedrock_m3_per_d': r5['q_down'],
       'verified': True, 'issues': []}
json.dump({k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in ans.items()},
          open(os.path.join(W, 'answer.json'), 'w'), indent=1)
print(ans)
