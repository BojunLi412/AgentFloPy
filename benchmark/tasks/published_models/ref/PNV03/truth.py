"""PNV03 truth: USGS's MODPATH 7 forward runs NE, S, W of the calibrated model.
Sources (under realcase/downloads/neversink/):
  x_output/neversink_mp7_optimal_output/neversink_mp_forward_weak_{NE,S,W}.mpend  (output.zip; MODPATH 7.2001 endpoints)
  x_neversink_optimal/wel_000.dat              (priority-well cells by boundname; neversink_optimal.zip)
  x_neversink_optimal/neversink_packagedata.dat (cells holding SFR reaches)
Endpoint record (MODPATH 7): col 4 status, col 6 final time (days), col 17 final cell number (1-based).
Keys:
  capture_ne, capture_w, capture_total: particles whose final cell holds one of the eight priority wells
     (SV_193, SV_227, SV_407, SV_487, U_917, U__55, U___7, U___8), NE run, W run, all three runs;
  median_travel_time_d: median final time of all particles of the three runs;
  frac_end_in_sfr: share of all particles whose final cell holds an SFR reach."""
import json, numpy as np

D = '/opt/agentflopy/published_models/neversink/'
NR, NC = 680, 619
node = lambda k, i, j: (k - 1) * NR * NC + (i - 1) * NC + j  # 1-based MODPATH cell number from 1-based k, i, j
PRI = ['SV_193', 'SV_227', 'SV_407', 'SV_487', 'U_917', 'U__55', 'U___7', 'U___8']
pw = {}
for l in open(D + 'x_neversink_optimal/wel_000.dat').read().splitlines()[1:]:
    k, i, j, qq, b = l.split()
    if b in PRI: pw[node(int(k), int(i), int(j))] = b
assert len(pw) == 8
sfr = set()
for l in open(D + 'x_neversink_optimal/neversink_packagedata.dat').read().splitlines():
    p = l.split()
    if p and not p[0].startswith('#'): sfr.add(node(int(p[1]), int(p[2]), int(p[3])))
res = {}
tt, fin = [], []
for z in ['NE', 'S', 'W']:
    lines = open(D + 'x_output/neversink_mp7_optimal_output/neversink_mp_forward_weak_%s.mpend' % z).read().splitlines()
    h = [i for i, l in enumerate(lines) if l.strip() == 'END HEADER'][0]
    a = np.array([l.split() for l in lines[h + 1:]], dtype=float)
    n1 = a[:, 16].astype(int)
    st = a[:, 3].astype(int)
    print(z, 'particles', len(a), 'status counts', {int(s): int((st == s).sum()) for s in np.unique(st)},
          'captured by well', {b: int((n1 == n).sum()) for n, b in pw.items() if (n1 == n).sum()})
    res[z] = int(np.isin(n1, list(pw)).sum())
    tt.append(a[:, 5]); fin.append(n1)
tt = np.concatenate(tt); fin = np.concatenate(fin)
keys = {
    'capture_ne': res['NE'],
    'capture_w': res['W'],
    'capture_total': res['NE'] + res['S'] + res['W'],
    'median_travel_time_d': float(np.median(tt)),
    'frac_end_in_sfr': float(np.isin(fin, list(sfr)).mean()),
}
print('capture_s', res['S'])
print(json.dumps(keys))
