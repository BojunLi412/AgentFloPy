"""PGM01 truth: whole-model volumetric budget (rates) of USGS's own run of the calibrated (October 2018) model,
read from the archived listing file output/output.calib/calib.lst (MODFLOW 6.0.4).
Cross-check: SIR 2021-5115 table 4 (p. 17), updated model: rivers in 1.66x10^7, down-valley (CHD) in 8.51x10^6,
down-valley out 1.93x10^6, rivers and drains out 1.44x10^7 ft3/d. Reads only realcase/downloads/."""
import json
LST = '/opt/agentflopy/published_models/great_miami/x_output/output/output.calib/calib.lst'

def budget(path):
    L = open(path, encoding='latin-1').read().splitlines()
    i = max(k for k, l in enumerate(L) if 'VOLUME BUDGET FOR ENTIRE MODEL' in l)
    out, side = {}, None
    for l in L[i:i + 40]:
        s = l.strip()
        if s.startswith('IN:'): side = 'IN'; continue
        if s.startswith('OUT:'): side = 'OUT'; continue
        if '=' in l and side and not s.startswith(('TOTAL', 'IN - OUT', 'PERCENT')):
            parts = l.split('=')
            name = parts[0].split()[-1]
            rate = float(parts[2].split()[0])
            out[name + '_' + side] = rate
        if s.startswith('PERCENT DISCREPANCY'): break
    return out

if __name__ == '__main__':
    b = budget(LST)
    keys = {'riv_in_ft3d': b['RIV_IN'], 'riv_out_ft3d': b['RIV_OUT'], 'drn_out_ft3d': b['DRN_OUT'],
            'chd_in_ft3d': b['CHD_IN'], 'chd_out_ft3d': b['CHD_OUT']}
    print('# all budget terms:', b)
    print('# table 4 cross-check: rivers+drains out =', b['RIV_OUT'] + b['DRN_OUT'])
    print(json.dumps(keys))
