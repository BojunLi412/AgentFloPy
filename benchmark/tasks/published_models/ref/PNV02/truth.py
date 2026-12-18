"""PNV02 truth: USGS's PEST++ residuals of the calibrated ("optimal") model.
Which residual file belongs to the optimal model: notebook 3.2_postproc_iES-LT_noise (notebooks_workflow_complete.zip)
sets best_iter = 4 and builds neversink_optimal from the base realization of iES iteration 4
(par file never_ies_0.noise_lt_obs.4.par.csv, 'base' row). The modelled fluxes of
parallel/never_ies_0.noise_lt_obs.4.base.rei (101680, 128230 m3/d) equal the archived optimal SFR observation output
(neversink_mf6_optimal_output/neversink.sfr.obs.output.csv); no other iteration's base .rei does (checked below).
NOTE: the report (SIR 2021-5112, p. 26) says the second iES iteration was selected; the archive says iteration 4.
Keys from the .rei columns (measured, modelled, residual = measured - modelled, weight):
  phi_head, phi_flux = sum (weight * residual)^2 over the group;
  phi_land_surface   = same over 'less_than_land_surface' targets whose modelled head exceeds the measured value
                       (PEST++ inequality: a target that is satisfied adds nothing);
  head_mean_residual_m, head_rmse_m over the 448 head targets (unweighted).
Cross-check: parallel/never_ies_0.noise_lt_obs.phi.group.csv, iteration 4, base row (6 significant digits)."""
import json, numpy as np, pandas as pd

D = '/opt/agentflopy/published_models/neversink/x_output/'


def rei(it):
    return pd.read_csv(D + 'parallel/never_ies_0.noise_lt_obs.%d.base.rei' % it, skiprows=4, sep=r'\s+',
                       names=['name', 'group', 'meas', 'mod', 'res', 'w'])


hdr, row = open(D + 'neversink_mf6_optimal_output/neversink.sfr.obs.output.csv').read().split('\n')[:2]
q = {('q_' + k): -float(v) for k, v in zip(hdr.split(','), row.split(',')) if k != 'time'}
match = []
for it in range(11):
    r = rei(it).set_index('name')
    if all(abs(r.loc[k, 'mod'] - v) < 0.5 for k, v in q.items()): match.append(it)
print('base .rei whose modelled fluxes equal the archived optimal output:', match)
assert match == [4]

r = rei(4)
hd, fx, ls = r[r.group == 'head'], r[r.group == 'flux'], r[r.group == 'less_than_land_surface']
viol = ls[ls['mod'] > ls['meas']]
keys = {
    'phi_head': float(((hd.w * hd.res) ** 2).sum()),
    'phi_flux': float(((fx.w * fx.res) ** 2).sum()),
    'phi_land_surface': float(((viol.w * viol.res) ** 2).sum()),
    'head_mean_residual_m': float(hd.res.mean()),
    'head_rmse_m': float(np.sqrt((hd.res ** 2).mean())),
}
g = pd.read_csv(D + 'parallel/never_ies_0.noise_lt_obs.phi.group.csv')
g = g[(g.iteration == 4) & (g.obs_realization == 'base')].iloc[0]
print('cross-check phi.group.csv it 4 base: head %s flux %s land %s' % (g['head'], g['flux'], g['less_than_land_surface']))
print('counts: head %d flux %d land %d (violated %d)' % (len(hd), len(fx), len(ls), len(viol)))
print(json.dumps(keys))
