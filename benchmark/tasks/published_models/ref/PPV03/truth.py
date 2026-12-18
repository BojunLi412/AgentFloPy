"""PPV03 truth: USGS archived output (Paradox Valley, SIR 2024-5038, doi 10.5066/P9ZW0FH5)"""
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


# PPV03 - scenario 5 (5-year drought).  Truth: output.scen5 / output.scen1 of the data release; report
# Table 9 (p. 40): 165,349 / 27,952 kg/d and +15 percent.
T5 = months_2021_2025(csv('scen5', 'TransportBudget.csv'))
T1 = months_2021_2025(csv('scen1', 'TransportBudget.csv'))
C5 = months_2021_2025(csv('scen5', 'near_Bedrock_conc.csv'))
D5 = months_2021_2025(csv('scen5', 'Dolores.csv'))
s5, s1 = net_streams(T5).mean(), net_streams(T1).mean()
out = {'tds_to_streams_kg_per_d': s5,
       'tds_to_et_kg_per_d': T5['EVTA(SSM_EVT-1)_OUT'].mean(),
       'change_tds_to_streams_pct': 100.0 * (s5 - s1) / s1,
       'river_tds_near_bedrock_mg_per_l': 1000.0 * C5.iloc[:, 1].mean(),
       'river_flow_near_bedrock_m3_per_d': D5['DOWN_Q'].mean()}
print(json.dumps({k: round(float(v), 6) for k, v in out.items()}))
