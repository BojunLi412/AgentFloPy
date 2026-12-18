"""PBS04 truth: USGS timing-of-capture output for hypothetical well B (layer 1, row 238, column 155) at 450 gal/min.
Source: Big Sioux data release doi 10.5066/P9O59RO0, ancillary.zip,
scripts/capture/output/tr_rates_capture_cwell_B_1238155_450.00.csv (tab separated, written by USGS's
streamflow_capture.py: one row per saved time step; *_capture = (base - pumped) / WEL_0, WEL_0 = -86,625.11 ft3/d;
stream = SFR + RIV + DRN; WEL_1 = background (existing) wells).
End of pumping year N = totim 1 + sum of the first N annual stress periods (1-day steady state first)."""
import csv, json, os
F = os.path.join('/opt/agentflopy/published_models/big_sioux/x_ancillary',
                 'scripts/capture/output/tr_rates_capture_cwell_B_1238155_450.00.csv')
YEAR_END = {5: 1827.0, 10: 3653.0, 30: 10958.0}
GAL_PER_FT3, MIN_PER_DAY = 7.48051, 1440.0  # USGS's factors (streamflow_capture.py)
rows = list(csv.DictReader(open(F), delimiter='\t'))
def at(t):
    r = min(rows, key=lambda r: abs(float(r['totim']) - t))
    assert abs(float(r['totim']) - t) < 1e-6, (t, r['totim'])
    return r
out = {}
for y in (5, 10, 30):
    out[f'stream_capture_pct_year{y}'] = 100.0 * float(at(YEAR_END[y])['stream_capture'])
r30 = at(YEAR_END[30])
out['et_capture_pct_year30'] = 100.0 * float(r30['EVT_capture'])
# WEL_1_capture_flux = base - pumped (negative when existing wells withdraw less); reduction is its negative
out['existing_wells_reduction_gpm_year30'] = -float(r30['WEL_1_capture_flux']) * GAL_PER_FT3 / MIN_PER_DAY
print(json.dumps({k: round(v, 6) for k, v in out.items()}))
