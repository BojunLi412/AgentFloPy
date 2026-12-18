"""PBS02 truth: USGS timing-of-capture output for hypothetical well C (layer 1, row 226, column 138) at 900 and at
112.5 gal/min. Source: Big Sioux data release doi 10.5066/P9O59RO0, ancillary.zip, scripts/capture/output/
tr_rates_capture_cwell_C_1226138_900.00.csv and tr_rates_capture_cwell_C_1226138_112.50.csv (tab separated, written
by USGS's streamflow_capture.py: one row per saved time step; *_capture = (base - pumped) / WEL_0, WEL_0 = the
capture-well rate in ft3/d; stream = SFR + RIV + DRN).
End of pumping year N = totim 1 + sum of the first N annual stress periods (1-day steady state first)."""
import csv, json, os
D = '/opt/agentflopy/published_models/big_sioux/x_ancillary/scripts/capture/output'
YEAR_END = {5: 1827.0, 10: 3653.0, 30: 10958.0}
def at(fname, t):
    rows = list(csv.DictReader(open(os.path.join(D, fname)), delimiter='\t'))
    r = min(rows, key=lambda r: abs(float(r['totim']) - t))
    assert abs(float(r['totim']) - t) < 1e-6
    return r
F900, F112 = 'tr_rates_capture_cwell_C_1226138_900.00.csv', 'tr_rates_capture_cwell_C_1226138_112.50.csv'
out = {}
for y in (5, 10, 30):
    out[f'stream_capture_pct_year{y}_900gpm'] = 100.0 * float(at(F900, YEAR_END[y])['stream_capture'])
out['et_capture_pct_year30_900gpm'] = 100.0 * float(at(F900, YEAR_END[30])['EVT_capture'])
out['stream_capture_pct_year30_112p5gpm'] = 100.0 * float(at(F112, YEAR_END[30])['stream_capture'])
print(json.dumps({k: round(v, 6) for k, v in out.items()}))
