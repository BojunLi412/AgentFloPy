"""Truth for PMK01 from USGS's own archived outputs (data release 10.5066/P9JGIWS4, output.zip; model.zip for
the layer-1 IDOMAIN and bottom arrays and the TDIS calendar). The C3 run is output.tr_mf6_sim_lo_rch, the
baseline output.tr_mf6_sim, both run by USGS with MODFLOW 6.1.0. Prints one JSON object as the last line."""
import re, csv, json, struct
import numpy as np

D = '/opt/agentflopy/published_models/mekong/'
OB = D + 'x_output/output.tr_mf6_sim/'
OC = D + 'x_output/output.tr_mf6_sim_lo_rch/'
EXT = D + 'x_model/external_files/'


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
        if m: sp = int(m.group(2)); out[sp] = {}; side = None; continue
        if sp is None: continue
        s = line.strip()
        if s.startswith('IN:'): side = 'IN'; continue
        if s.startswith('OUT:'): side = 'OUT'; continue
        if s.startswith('PERCENT DISCREPANCY'): sp = None; continue
        m = rx.match(line)
        if m and side:
            out[sp][(m.group(5), side)] = out[sp].get((m.group(5), side), 0.0) + float(m.group(4))
    return out


def arr(p):
    return np.array([float(x) for x in open(p).read().split()]).reshape(110, 105)


lens = []; on = False
for l in open(D + 'x_model/tr_mf6_sim/nxv_tr6.tdis'):
    s = l.split('#')[0].strip()
    if s.upper().startswith('BEGIN PERIODDATA'): on = True; continue
    if s.upper().startswith('END PERIODDATA'): on = False
    if on and s: lens.append(float(s.split()[0]))
tend = np.cumsum(lens)
SP_APR, SP_OCT = 79, 81           # periods ending 2010-04-30 and 2010-10-31 (TDIS comments SP079, SP081)
assert tend[SP_OCT - 1] == 7306.0 and tend[SP_APR - 1] == 7122.0

id1 = arr(EXT + 'id/id1.dat'); bot1 = arr(EXT + 'surfs/bot1.dat')
hb = read_heads(OB + 'output__nxv_tr6.hds'); hc = read_heads(OC + 'output__nxv_tr6.hds')
K = {}
for nm, sp in [('mean_dh_l1_apr2010_m', SP_APR), ('mean_dh_l1_oct2010_m', SP_OCT)]:
    b = hb[sp][0]; c = hc[sp][0]
    m = (id1 > 0) & (b >= bot1) & (c >= bot1)
    K[nm] = float((c - b)[m].mean())
Bb = budgets(OB + 'output__nxv_tr6.lst'); Bc = budgets(OC + 'output__nxv_tr6.lst')
net = lambda B, sp, pkg: B[sp].get((pkg, 'IN'), 0.0) - B[sp].get((pkg, 'OUT'), 0.0)
K['d_stream_leakage_q4_2010_m3_per_d'] = net(Bc, SP_OCT, 'STREAMS') - net(Bb, SP_OCT, 'STREAMS')


def obs(p):
    rows = list(csv.reader(open(p)))
    return [h.upper() for h in rows[0]], np.array([[float(x) for x in r] for r in rows[1:]])


hdr, fb = obs(OB + 'obs/output__nxv_tr6.sfr_obs.streamflow.csv')
_, fc = obs(OC + 'obs/output__nxv_tr6.sfr_obs.streamflow.csv')
j = hdr.index('MEKONG-OUTFLOW')
ib = np.where(np.isclose(fb[:, 0], 7122.0))[0][0]; ic = np.where(np.isclose(fc[:, 0], 7122.0))[0][0]
K['d_mekong_outflow_apr2010_m3_per_s'] = float((fc[ic, j] - fb[ib, j]) / 86400.0)
print(json.dumps(K))
