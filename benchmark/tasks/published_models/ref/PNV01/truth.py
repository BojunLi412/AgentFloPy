"""PNV01 truth: USGS's own output of the calibrated ("optimal") Neversink-Rondout model.
Sources (all under realcase/downloads/neversink/, unpacked from output.zip):
  x_output/neversink_mf6_optimal_output/neversink.sfr.obs.output.csv  (SFR downstream-flow observations, 5 digits)
  x_output/neversink_mf6_optimal_output/neversink.list                (MODFLOW 6.2.0 volume budget, rates)
These are the files USGS wrote when running x_neversink_optimal with MODFLOW 6.2.0 (notebook
3.2_postproc_iES-LT_noise, cells 63-65). Prints the key values; the last line is one JSON object."""
import json, re

D = '/opt/agentflopy/published_models/neversink/x_output/neversink_mf6_optimal_output/'

# SFR observations: MODFLOW reports downstream-flow as negative (flow leaving the reach); base flow = -value
hdr, row = open(D + 'neversink.sfr.obs.output.csv').read().split('\n')[:2]
obs = dict(zip(hdr.split(','), row.split(',')))
q1 = -float(obs['1436500'])
q2 = -float(obs['1366650'])


def budget(listfile):
    """Rates of the last VOLUME BUDGET FOR ENTIRE MODEL table: {(term, 'IN'|'OUT'): rate}."""
    lines = open(listfile).read().splitlines()
    start = [i for i, l in enumerate(lines) if 'VOLUME BUDGET FOR ENTIRE MODEL' in l][-1]
    out, sec = {}, None
    for l in lines[start:start + 40]:
        s = l.strip()
        if s.startswith('IN:'): sec = 'IN'
        elif s.startswith('OUT:'): sec = 'OUT'
        elif 'TOTAL' in s or 'PERCENT' in s: continue
        m = re.match(r'^\s*(\S+)\s*=\s*([-\d.E+]+)\s+(\S+)\s*=\s*([-\d.E+]+)\s+(\S+)', l)
        if m and sec:
            out[(m.group(3), sec)] = float(m.group(4))
    return out


b = budget(D + 'neversink.list')
keys = {
    'q_01436500_m3d': q1,
    'q_01366650_m3d': q2,
    'sfr_leakage_to_aquifer_m3d': b[('SFR', 'IN')],
    'gw_discharge_to_sfr_m3d': b[('SFR', 'OUT')],
    'chd_inflow_m3d': b[('CHD', 'IN')],
    'chd_outflow_m3d': b[('CHD', 'OUT')],
}
print('budget terms read:', b)
print(json.dumps(keys))
