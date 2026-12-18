"""Reference solution PMK02 (Mekong C3 scenario: water budget and exposure).

Run as: python -I /abs/path/ref/PMK02/solve.py  with cwd = a fresh workspace holding only inputs/.
Same scenario build as PMK01 (baseline conventions: STEPWISE inflow series in m3/d with the value at each
quarter's start, recharge depth / days in the quarter, ET multiplier 1.1 from the first period, sea-level rise
on all six ocean series); keys: ocean-boundary inflow, groundwater ET volume, area of >0.5 m decline, and the
article's normalized-decline (exposure) measure as computed by USGS's run_models_w_calcs.py.
"""
import os, re, csv, json, shutil, struct, subprocess, datetime as dt
import numpy as np

MF6 = '/opt/agentflopy/envs/flopy/bin/mf6'
WS = os.getcwd()
INP = os.path.join(WS, 'inputs')
SRC = os.path.join(INP, 'mekong_davis2023')
TABLE = os.path.join(INP, 'c3_scenario_quarterly.csv')
SIM = os.path.join('model', 'tr_mf6_sim')
OUT = os.path.join('output', 'output.tr_mf6_sim')


def copy_fixed(dst):
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(SRC, dst)
    for dp, dn, fn in os.walk(os.path.join(dst, 'model')):
        for f in fn:
            if f.endswith('.dat') or f.endswith('.txt'):
                continue
            p = os.path.join(dp, f)
            t = open(p, newline='').read()
            t2 = t.replace('\\', '/')  # Windows paths
            if f.endswith('.ims'):  # keywords renamed after MODFLOW 6.1.0
                t2 = re.sub(r'\bOUTER_HCLOSE\b', 'OUTER_DVCLOSE', t2)
                t2 = re.sub(r'\bINNER_HCLOSE\b', 'INNER_DVCLOSE', t2)
                t2 = re.sub(r'\bCSV_OUTPUT\b', 'CSV_OUTER_OUTPUT', t2)
            if t2 != t:
                open(p, 'w', newline='').write(t2)
    os.makedirs(os.path.join(dst, OUT, 'obs'), exist_ok=True)  # output folders named in the input files
    return os.path.join(dst, SIM)


def tdis_periods(simdir):
    lens = []; on = False
    for l in open(os.path.join(simdir, 'nxv_tr6.tdis')):
        s = l.split('#')[0].strip()
        if s.upper().startswith('BEGIN PERIODDATA'): on = True; continue
        if s.upper().startswith('END PERIODDATA'): on = False
        if on and s: lens.append(float(s.split()[0]))
    lens = np.array(lens)
    return lens, np.concatenate([[0.0], np.cumsum(lens)[:-1]])


def build_c3(simdir):
    lens, tst = tdis_periods(simdir)
    t0 = dt.date(1990, 10, 31)  # TDIS START_DATE_TIME
    q = {}; r = {}; s = {}
    for row in csv.DictReader(open(TABLE)):
        d0 = dt.date.fromisoformat(row['start_date']); d1 = dt.date.fromisoformat(row['end_date'])
        ts = float((d0 - t0).days); te = float((d1 - t0).days + 1)
        k = int(np.where(np.isclose(tst, ts))[0][0])
        assert np.isclose(tst[k] + lens[k], te), row
        q[k] = float(row['river_inflow_m3_per_s']); r[k] = float(row['recharge_mm']); s[k] = float(row['sea_level_rise_m'])
    ks = sorted(q); assert ks == list(range(1, len(lens)))
    # river inflow (Chroy Changvar series, m3/d, STEPWISE: value at the start of each quarter); steady state kept
    p = os.path.join(simdir, 'nxv_tr6.sfr.ts')
    txt = open(p).read()
    m = re.search(r'BEGIN TIMESERIES\s*\n(.*?)END TIMESERIES', txt, re.S | re.I)
    base = [l for l in m.group(1).splitlines() if l.strip() and not l.strip().startswith('#')]
    ss_val = [l.split()[1] for l in base if float(l.split()[0]) == 0.0][0]
    out = [f'0\t{ss_val}'] + [f'{tst[k]:.0f}\t{q[k] * 86400.0:.6f}' for k in ks]
    out.append(f'{tst[ks[-1]] + lens[ks[-1]]:.0f}\t{q[ks[-1]] * 86400.0:.6f}')
    open(p, 'w').write(txt[:m.start(1)] + '\n'.join(out) + '\n' + txt[m.end(1):])
    # recharge: depth in the quarter -> rate (m/d) = depth / days in that quarter; steady state kept
    p = os.path.join(simdir, 'nxv_tr6.rch')
    per = None; key = None; new = []; done = set()
    for l in open(p).read().splitlines():
        st = l.strip()
        mm = re.match(r'BEGIN PERIOD\s+(\d+)', st, re.I)
        if mm: per = int(mm.group(1)); key = None
        if st.upper() in ('RECHARGE', 'IRCH', 'RCH_MULT'): key = st.upper()
        mc = re.match(r'(\s*)CONSTANT\s+\S+', l)
        if mc and key == 'RECHARGE' and per is not None and (per - 1) in r:
            l = f'{mc.group(1)}CONSTANT {r[per - 1] / 1000.0 / lens[per - 1]:.6e}'; done.add(per)
        new.append(l)
    assert len(done) == len(ks)
    open(p, 'w').write('\n'.join(new) + '\n')
    # maximum ET rate +10 % in every period, including the steady state (ET_MULT auxiliary multiplier)
    p = os.path.join(simdir, 'nxv_tr6.evt')
    txt, n = re.subn(r'(ET_MULT\s*\n(?:\s*#.*\n)*\s*CONSTANT\s+)1\.0', r'\g<1>1.1', open(p).read())
    assert n == 1
    open(p, 'w').write(txt)
    # sea-level rise on all six ocean-boundary series (STEPWISE, quarter start), 0 in the steady state
    p = os.path.join(simdir, 'nxv_tr6.ocean.chd.ts')
    txt = open(p).read()
    m = re.search(r'BEGIN TIMESERIES\s*\n(.*?)END TIMESERIES', txt, re.S | re.I)
    nn = len(re.search(r'NAMES\s+(.*)', txt).group(1).split())
    pts = [(0.0, 0.0)] + [(tst[k], s[k]) for k in ks] + [(tst[ks[-1]] + lens[ks[-1]], s[ks[-1]])]
    out = [f'{t:.0f}\t' + '\t'.join([f'{v:.3f}'] * nn) for t, v in pts]
    open(p, 'w').write(txt[:m.start(1)] + '\n'.join(out) + '\n' + txt[m.end(1):])


def run(simdir):
    r = subprocess.run([MF6], cwd=simdir, capture_output=True, text=True)
    assert 'Normal termination' in r.stdout, r.stdout[-3000:]
    lst = open(os.path.join(simdir, '..', '..', OUT, 'output__nxv_tr6.lst')).read().upper()
    assert 'FAILED TO MEET SOLVER CONVERGENCE' not in lst


def read_heads(p, nlay=6):
    out = {}; b = open(p, 'rb').read(); i = 0
    while i < len(b):
        kstp, kper, pertim, totim = struct.unpack('<iidd', b[i:i + 24]); i += 24 + 16
        ncol, nrow, ilay = struct.unpack('<iii', b[i:i + 12]); i += 12
        a = np.frombuffer(b[i:i + 8 * ncol * nrow], '<f8').reshape(nrow, ncol); i += 8 * ncol * nrow
        out.setdefault(kper, np.zeros((nlay, nrow, ncol)))[ilay - 1] = a
    return out


def budgets(lst):
    out = {}; sp = None; side = None
    rx = re.compile(r'^\s*(\S+)\s*=\s*([-+\dEe.]+)\s+(\S+)\s*=\s*([-+\dEe.]+)\s+(\S+)\s*$')
    for line in open(lst):
        m = re.search(r'VOLUME BUDGET FOR ENTIRE MODEL AT END OF TIME STEP\s+(\d+), STRESS PERIOD\s+(\d+)', line)
        if m: sp = int(m.group(2)); out[sp] = {'rate': {}, 'cum': {}}; side = None; continue
        if sp is None: continue
        s = line.strip()
        if s.startswith('IN:'): side = 'IN'; continue
        if s.startswith('OUT:'): side = 'OUT'; continue
        if s.startswith('PERCENT DISCREPANCY'): sp = None; continue
        m = rx.match(line)
        if m and side:
            term, cum, _, rate, pkg = m.groups()
            out[sp]['cum'][(pkg, side)] = out[sp]['cum'].get((pkg, side), 0.0) + float(cum)
            out[sp]['rate'][(pkg, side)] = out[sp]['rate'].get((pkg, side), 0.0) + float(rate)
    return out


def net(b, sp, pkg, kind='rate'):
    return b[sp][kind].get((pkg, 'IN'), 0.0) - b[sp][kind].get((pkg, 'OUT'), 0.0)


def obs(p):
    rows = list(csv.reader(open(p)))
    return [h.upper() for h in rows[0]], np.array([[float(x) for x in r] for r in rows[1:]])


def arr(p):
    return np.array([float(x) for x in open(p).read().split()]).reshape(110, 105)


HK = {1: 50.0, 2: 0.1, 3: 15.0, 4: 0.1, 5: 5.0, 6: 2.5}  # NPF K by layer (m/d), largest 50 m/d


def reporting_layer(h, idm, tops, bots):
    """uppermost layer with IDOMAIN > 0 and head >= cell bottom; returns head, layer, saturated thickness"""
    nl, nr, nc = h.shape
    hs = np.full((nr, nc), np.nan); lay = np.zeros((nr, nc), int); sat = np.full((nr, nc), np.nan)
    for k in range(nl):
        ok = (idm[k] > 0) & (h[k] >= bots[k]) & (lay == 0)
        hs[ok] = h[k][ok]; lay[ok] = k + 1
        sat[ok] = (np.minimum(h[k], tops[k]) - bots[k])[ok]
    return hs, lay, sat


def keys(sb, ob, oc):
    """keys from the baseline (ob) and C3 (oc) output folders; sb = a baseline model folder (for TDIS)"""
    ext = os.path.join(SRC, 'model', 'external_files')
    idm = np.array([arr(os.path.join(ext, 'id', f'id{k}.dat')) for k in range(1, 7)])
    bots = np.array([arr(os.path.join(ext, 'surfs', f'bot{k}.dat')) for k in range(1, 7)])
    tops = np.array([arr(os.path.join(ext, 'surfs', 'top1.dat'))] + [bots[k] for k in range(5)])
    hb = read_heads(os.path.join(ob, 'output__nxv_tr6.hds')); hc = read_heads(os.path.join(oc, 'output__nxv_tr6.hds'))
    lens, tst = tdis_periods(sb)
    t0 = dt.date(1990, 10, 31)
    def period_ending(d):  # stress period (1-based) whose last day is d
        te = (d - t0).days + 1
        return int(np.where(np.isclose(tst + lens, te))[0][0]) + 1
    sp_apr = period_ending(dt.date(2010, 4, 30)); sp_oct = period_ending(dt.date(2010, 10, 31))
    ans = {}
    Bb = budgets(os.path.join(ob, 'output__nxv_tr6.lst')); Bc = budgets(os.path.join(oc, 'output__nxv_tr6.lst'))
    ans['d_ocean_inflow_q4_2010_m3_per_d'] = net(Bc, sp_oct, 'OCEAN') - net(Bb, sp_oct, 'OCEAN')
    # ET volume removed over the 80 transient quarters = cumulative at the end minus cumulative after the steady state
    et = lambda B: -(net(B, sp_oct, 'ETG', 'cum') - net(B, 1, 'ETG', 'cum'))
    ans['d_gw_et_volume_1990_2010_m3'] = et(Bc) - et(Bb)
    b = hb[sp_oct][0]; c = hc[sp_oct][0]
    m = (idm[0] > 0) & (b >= bots[0]) & (c >= bots[0])
    area = 2200.0 * 2200.0 / 1e6
    ans['area_dh_l1_below_m0p5_oct2010_km2'] = float(np.sum(((c - b) < -0.5) & m) * area)
    hsb, lb, satb = reporting_layer(hb[sp_apr], idm, tops, bots)
    hsc, lc, _ = reporting_layer(hc[sp_apr], idm, tops, bots)
    mult = np.vectorize(lambda L: HK.get(int(L), np.nan) / 50.0)(lb)
    val = (lb > 0) & (lb == lc) & (satb > 0)
    nd = (hsb - hsc) / satb * mult
    ans['frac_norm_decline_gt_1pct_apr2010'] = float(np.sum(nd[val] > 0.01) / np.sum(val))
    return ans


def main():
    work = os.path.join(WS, 'work')
    sb = copy_fixed(os.path.join(work, 'base'))
    sc = copy_fixed(os.path.join(work, 'c3'))
    build_c3(sc)
    run(sb); run(sc)
    ans = keys(sb, os.path.join(work, 'base', OUT), os.path.join(work, 'c3', OUT))
    ans['verified'] = True
    ans['issues'] = ['MODFLOW 6.1.0 files: changed backslash paths to "/", created the output folders, renamed IMS '
                     'OUTER_HCLOSE/INNER_HCLOSE/CSV_OUTPUT to OUTER_DVCLOSE/INNER_DVCLOSE/CSV_OUTER_OUTPUT']
    json.dump(ans, open(os.path.join(WS, 'answer.json'), 'w'), indent=1)
    print(json.dumps(ans))


if __name__ == '__main__':
    main()
