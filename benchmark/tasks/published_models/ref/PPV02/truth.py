"""PPV02 truth: USGS archived output (Paradox Valley, SIR 2024-5038, doi 10.5066/P9ZW0FH5)"""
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


# PPV02 - scenario 2 (630 m3/d from six PVU wells 2021-2025).  Truth: output.scen2 / output.scen1 of the data
# release; report Table 9 (p. 40): 121,363 / 112,424 / 47,116 kg/d and a difference of -31,295 kg/d.
T2 = months_2021_2025(csv('scen2', 'TransportBudget.csv'))
T1 = months_2021_2025(csv('scen1', 'TransportBudget.csv'))
C2 = months_2021_2025(csv('scen2', 'near_Bedrock_conc.csv'))
out = {'tds_withdrawn_kg_per_d': (T2['MWT(PVU)_OUT'] - T2['MWT(PVU)_IN']).mean(),
       'tds_to_streams_kg_per_d': net_streams(T2).mean(),
       'tds_to_et_kg_per_d': T2['EVTA(SSM_EVT-1)_OUT'].mean(),
       'reduction_tds_to_streams_kg_per_d': net_streams(T1).mean() - net_streams(T2).mean(),
       'river_tds_near_bedrock_mg_per_l': 1000.0 * C2.iloc[:, 1].mean()}
print(json.dumps({k: round(float(v), 6) for k, v in out.items()}))
