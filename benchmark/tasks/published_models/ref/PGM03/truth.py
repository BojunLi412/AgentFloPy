"""PGM03 truth: effect of the contributing-area-delineation pumping (2019 average + 5 percent at the 13 WPAFB sites,
report table 1.2) from USGS's own runs: archived output.calib (calibrated model) and output.gca (the archive's
'model.gca' simulation, whose inputs differ from model.calib only in the 14 Well-package entries of the 13 sites).
Budgets from calib.lst / gca.lst, heads from calib.bhd / gca.bhd (MODFLOW 6.0.4). Reads only realcase/downloads/."""
import json, numpy as np
O = '/opt/agentflopy/published_models/great_miami/x_output/output/'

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

def heads(path, nlay=3, nrow=230, ncol=370):
    raw = open(path, 'rb').read(); h = np.empty((nlay, nrow, ncol)); pos = 0
    hdr = np.dtype([('kstp', '<i4'), ('kper', '<i4'), ('pertim', '<f8'), ('totim', '<f8'), ('text', 'S16'),
                    ('ncol', '<i4'), ('nrow', '<i4'), ('ilay', '<i4')])
    for _ in range(nlay):
        r = np.frombuffer(raw, hdr, 1, pos)[0]; pos += hdr.itemsize
        assert r['ncol'] == ncol and r['nrow'] == nrow
        h[r['ilay'] - 1] = np.frombuffer(raw, '<f8', ncol * nrow, pos).reshape(nrow, ncol); pos += 8 * ncol * nrow
    assert pos == len(raw)
    return h

if __name__ == '__main__':
    bc, bg = budget(O + 'output.calib/calib.lst'), budget(O + 'output.gca/gca.lst')
    hc, hg = heads(O + 'output.calib/calib.bhd'), heads(O + 'output.gca/gca.bhd')
    dd = lambda l, r, c: float(hc[l - 1, r - 1, c - 1] - hg[l - 1, r - 1, c - 1])
    keys = {'riv_in_increase_ft3d': bg['RIV_IN'] - bc['RIV_IN'], 'riv_out_decrease_ft3d': bc['RIV_OUT'] - bg['RIV_OUT'],
            'drawdown_b4_ft': dd(1, 108, 234), 'drawdown_a1_ft': dd(1, 104, 275), 'drawdown_ew1_ft': dd(2, 105, 244)}
    print('# pumping increase (WEL out):', bg['WEL_OUT'] - bc['WEL_OUT'])
    print(json.dumps(keys))
