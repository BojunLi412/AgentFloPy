"""PPV04 truth: USGS archived output (Paradox Valley, SIR 2024-5038, doi 10.5066/P9ZW0FH5)"""
# ---- common part of the PV truth scripts: reads USGS's archived output straight from the data-release zip ----
import io, json, zipfile
import datetime as dt
import numpy as np
import pandas as pd

ZIP = '/opt/agentflopy/published_models/paradox/model_files.zip'
T0 = dt.date(1987, 10, 1)       # model start date (scenario.tdis START_DATE_TIME)


def day(y, m, d):
    return (dt.date(y, m, d) - T0).days


_z = zipfile.ZipFile(ZIP)


def csv(run, name):
    d = pd.read_csv(io.BytesIO(_z.read(f'model_files/output/output.{run}/{name}')))
    d.columns = [c.strip().upper() for c in d.columns]
    return d


def months_2021_2025(d):
    """the 60 monthly stress periods 441-500 (January 2021 - December 2025), one time step each"""
    t = d['TIME'].values
    s = d[(t > day(2021, 1, 1) + 0.5) & (t <= day(2026, 1, 1) + 1e-6)]
    assert len(s) == 60
    return s


def net_streams(T):
    return T['SFT(STREAMS)_OUT'] - T['SFT(STREAMS)_IN']


def tweighted(d, values, a, b):
    """time-weighted mean over time steps lying in [a, b] (model days)"""
    t = d['TIME'].values
    w = np.diff(np.r_[0.0, t])
    m = (t - w >= a - 1e-6) & (t <= b + 1e-6)
    v = np.asarray(values)
    return float((v[m] * w[m]).sum() / w[m].sum())


# PPV04 - constant breccia flux (simulation "bconst").  Truth: output.bcst/TransportBudget.csv of the data
# release, time-weighted over the periods asked.  Report Table 8 (p. 36) gives the same budget terms as
# arithmetic means over time steps (177,037 / 59,851 / 180,249 / 266,624 kg/d); see REVIEW.txt.
T = csv('bcst', 'TransportBudget.csv')
riv = net_streams(T).values
pvu = (T['MWT(PVU)_OUT'] - T['MWT(PVU)_IN']).values
a, b, c = 0.0, day(1996, 7, 1), day(2020, 12, 1)
out = {'tds_to_streams_1987_2020_kg_per_d': tweighted(T, riv, a, c),
       'tds_to_et_1987_2020_kg_per_d': tweighted(T, T['EVTA(SSM_EVT-1)_OUT'].values, a, c),
       'tds_to_streams_1987_1996_kg_per_d': tweighted(T, riv, a, b),
       'tds_withdrawn_1996_2020_kg_per_d': tweighted(T, pvu, b, c)}
print(json.dumps({k: round(float(v), 6) for k, v in out.items()}))
