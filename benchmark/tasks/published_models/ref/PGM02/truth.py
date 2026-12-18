"""PGM02 truth: calibration fit at the 124 observation wells, computed only from USGS files:
measured heads = observation values in the PEST++ control file ancillary/Calibration/input/obs_124_13_param.pst
(the targets USGS calibrated to; equal to the 'observed water level' of report table 1.1, pp. 32-35);
simulated heads = USGS's head-observation output of the published calibrated model,
output/output.calib/calib.ob_gw_out_head.csv (MODFLOW 6.0.4). Residual = measured - simulated (report p. 5).
Cross-check: report p. 15: RMSE 9.83 ft, MAD 5.60 ft, "85 percent within 10 ft" (abstract: 81 percent);
the archive gives 107 of 124 = 86.29 percent (see REVIEW.txt). 2018-2019 wells = PEST weight 1.0 =
table 1.1 sources 'WPAFB synoptic' and 'USGS network' (99 wells); 1997-2001 wells = weight 0.75 (25 wells)."""
import csv, json, math
D = '/opt/agentflopy/published_models/great_miami/'
pst = open(D + 'x_ancillary/ancillary/Calibration/input/obs_124_13_param.pst').read().splitlines()
i0 = pst.index('* observation data'); i1 = pst.index('* model command line')
obs = [l.split() for l in pst[i0 + 1:i1] if l.strip()]
r = list(csv.reader(open(D + 'x_output/output/output.calib/calib.ob_gw_out_head.csv')))
sim = {n.upper(): float(v) for n, v in zip(r[0][1:], r[1][1:])}
res = [float(o[1]) - sim[o[0].upper()] for o in obs]
new = [float(o[1]) - sim[o[0].upper()] for o in obs if float(o[2]) == 1.0]
assert len(res) == 124 and len(new) == 99
n = len(res)
keys = {'rmse_ft': math.sqrt(sum(x * x for x in res) / n), 'mad_ft': sum(abs(x) for x in res) / n,
        'mean_residual_ft': sum(res) / n, 'pct_within_10ft': 100.0 * sum(abs(x) <= 10.0 for x in res) / n,
        'rmse_2018_2019_ft': math.sqrt(sum(x * x for x in new) / len(new))}
print('# wells within 10 ft:', sum(abs(x) <= 10.0 for x in res), 'of', n)
print(json.dumps(keys))
