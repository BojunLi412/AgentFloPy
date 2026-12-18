"""PBS03 truth: USGS eventual-capture output (steady-state model ss_mf6_capture, 450 gal/min, one layer-1 cell at a
time). Source: Big Sioux data release doi 10.5066/P9O59RO0, ancillary.zip, scripts/capture/output/
ss_rates_capture_<chunk>.csv (192 tab-separated chunks written by USGS's streamflow_capture.py; first row of each
chunk = base run without pumping; *_capture = (base - pumped) / WEL with WEL = -86,625.11 ft3/d; stream = SFR + RIV
+ DRN). Locations given in the request as cell-centre coordinates (columns x, y of the same files)."""
import csv, glob, json, os
D = '/opt/agentflopy/published_models/big_sioux/x_ancillary/scripts/capture/output'
CELLS = {'L1': (1, 60, 130), 'L2': (1, 203, 154), 'L3': (1, 329, 131), 'L4': (1, 226, 138)}
XY = {'L1': (2237700.0, 15919700.0), 'L2': (2242500.0, 15891100.0), 'L3': (2237900.0, 15865900.0),
      'L4': (2239300.0, 15886500.0)}
files = sorted(glob.glob(os.path.join(D, 'ss_rates_capture_*.csv')))
assert len(files) == 192
rows = {}
for f in files:
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['well'].startswith('base'):
            continue
        rows[(int(r['layer']), int(r['row']), int(r['column']))] = r
out = {}
for loc, cell in CELLS.items():
    r = rows[cell]
    assert (float(r['x']), float(r['y'])) == XY[loc], (loc, r['x'], r['y'])
    assert abs(float(r['WEL']) + 86625.10979) < 1e-3
    out[f'stream_capture_pct_{loc}'] = 100.0 * float(r['stream_capture'])
    if loc == 'L2':
        out['et_capture_pct_L2'] = 100.0 * float(r['EVT_capture'])
order = ['stream_capture_pct_L1', 'stream_capture_pct_L2', 'et_capture_pct_L2', 'stream_capture_pct_L3',
         'stream_capture_pct_L4']
print(json.dumps({k: round(out[k], 6) for k in order}))
