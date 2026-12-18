"""Truth for PMK02 from USGS's own archived results (data release 10.5066/P9JGIWS4):
output.zip (baseline output.tr_mf6_sim, C3 output.tr_mf6_sim_lo_rch; MODFLOW 6.1.0 listing budgets and heads),
model.zip (layer-1 IDOMAIN and bottom, TDIS calendar) and ancillary.zip
(scripts/run_models/output/HYD_NexView_dry_season_relative_WL_change.asc: USGS's own normalized
water-level-change grid for stress period 79, computed by run_models_w_calcs.py in the same folder).
Prints one JSON object as the last line."""
import re, json, struct
import numpy as np

D = '/opt/agentflopy/published_models/mekong/'
OB = D + 'x_output/output.tr_mf6_sim/'
OC = D + 'x_output/output.tr_mf6_sim_lo_rch/'
EXT = D + 'x_model/external_files/'
ASC = D + 'x_ancillary/scripts/run_models/output/HYD_NexView_dry_season_relative_WL_change.asc'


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
            pkg = m.group(5)
            out[sp]['cum'][(pkg, side)] = out[sp]['cum'].get((pkg, side), 0.0) + float(m.group(2))
            out[sp]['rate'][(pkg, side)] = out[sp]['rate'].get((pkg, side), 0.0) + float(m.group(4))
    return out


def net(B, sp, pkg, kind='rate'):
    return B[sp][kind].get((pkg, 'IN'), 0.0) - B[sp][kind].get((pkg, 'OUT'), 0.0)


def arr(p):
    return np.array([float(x) for x in open(p).read().split()]).reshape(110, 105)


lens = []; on = False
for l in open(D + 'x_model/tr_mf6_sim/nxv_tr6.tdis'):
    s = l.split('#')[0].strip()
    if s.upper().startswith('BEGIN PERIODDATA'): on = True; continue
    if s.upper().startswith('END PERIODDATA'): on = False
    if on and s: lens.append(float(s.split()[0]))
tend = np.cumsum(lens)
SP_APR, SP_OCT = 79, 81           # periods ending 2010-04-30 and 2010-10-31
assert tend[SP_OCT - 1] == 7306.0 and tend[SP_APR - 1] == 7122.0

K = {}
Bb = budgets(OB + 'output__nxv_tr6.lst'); Bc = budgets(OC + 'output__nxv_tr6.lst')
K['d_ocean_inflow_q4_2010_m3_per_d'] = net(Bc, SP_OCT, 'OCEAN') - net(Bb, SP_OCT, 'OCEAN')
et = lambda B: -(net(B, SP_OCT, 'ETG', 'cum') - net(B, 1, 'ETG', 'cum'))
K['d_gw_et_volume_1990_2010_m3'] = et(Bc) - et(Bb)
id1 = arr(EXT + 'id/id1.dat'); bot1 = arr(EXT + 'surfs/bot1.dat')
hb = read_heads(OB + 'output__nxv_tr6.hds'); hc = read_heads(OC + 'output__nxv_tr6.hds')
b = hb[SP_OCT][0]; c = hc[SP_OCT][0]
m = (id1 > 0) & (b >= bot1) & (c >= bot1)
K['area_dh_l1_below_m0p5_oct2010_km2'] = float(np.sum(((c - b) < -0.5) & m) * 2200.0 * 2200.0 / 1e6)
L = open(ASC).read().split('\n')
hdr = {l.split()[0].lower(): float(l.split()[1]) for l in L[:6]}
g = np.array([float(x) for x in ' '.join(L[6:]).split()]).reshape(int(hdr['nrows']), int(hdr['ncols']))
v = g[g != hdr['nodata_value']]
K['frac_norm_decline_gt_1pct_apr2010'] = float(np.sum(v > 0.01) / v.size)
print(json.dumps(K))
