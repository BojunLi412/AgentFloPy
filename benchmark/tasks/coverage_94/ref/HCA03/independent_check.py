"""HCA03: independent rebuild from the request text (plus the clarification answer, 350 gpm). Heads are read from the
binary head file and the cells are located with cumulative widths written out by hand. Evaluates Phi and the two
forecasts at the reference parameters; they must reproduce answer.json."""
import json
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "HCA03"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ans = json.loads((HERE / "answer.json").read_text())
w = pd.read_csv(INP / "grid_spacing.csv").width_ft.to_numpy()
dd = pd.read_csv(INP / "drawdown.csv")
edge = np.concatenate([[0.0], np.cumsum(w)])
x_tw = y_tw = 0.5 * (edge[30] + edge[31])                 # centre of the 31st cell (TW-1), measured from west / north


def cell(east, north):
    col = int(np.searchsorted(edge, x_tw + east) - 1)
    row = int(np.searchsorted(edge, y_tw - north) - 1)     # rows are counted from the north
    return row, col


def run(K, S, kv, q_gpm, steps_days, nstp=None, mult=None):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    per = [(float(d), 1, 1.0) for d in steps_days] if nstp is None else [(float(steps_days), nstp, mult)]
    flopy.mf6.ModflowTdis(sim, nper=len(per), perioddata=per)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-4, inner_maximum=500,
                         linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="t")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=61, ncol=61, delr=w, delc=w, top=605.0, botm=[560.0, 540.0, 480.0])
    flopy.mf6.ModflowGwfic(gwf, strt=605.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[40.0, kv, K])
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=[1e-6, 1e-6, S / 60.0], sy=0.20, transient={0: True})
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((2, 30, 30), -q_gpm * 1440.0 / 7.48052)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="t.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    assert "Normal termination" in subprocess.run([MF6], cwd=ws, capture_output=True, text=True).stdout
    hf = flopy.utils.HeadFile(ws / "t.hds")
    return hf.get_times(), hf.get_alldata()


K, S, kv = ans["k_aquifer_ft_per_d"], ans["storativity"], ans["kv_clay_ft_per_d"]
tmin = np.sort(dd.time_min.unique())
t, h = run(K, S, kv, 350.0, np.diff(np.concatenate([[0.0], tmin])) / 1440.0)
phi = 0.0
for name, (e, n) in {"OW-1": (52, 0), "OW-2": (0, 148), "OW-3": (-390, -310)}.items():
    r, c = cell(e, n)
    d = dd[dd.well == name]
    sim_dd = np.array([605.0 - h[int(np.argmin(np.abs(np.array(t) * 1440.0 - tm))), 2, r, c] for tm in d.time_min])
    phi += float(((d.drawdown_ft.to_numpy() - sim_dd) ** 2).mean())
t, h = run(K, S, kv, 250.0, 180.0, 40, 1.3)
r, c = cell(-1200, 900)
res = {"phi_at_reference_parameters": phi, "phi_min_reference": ans["phi_min_ft2"],
       "drawdown_hollis_180d_ft": float(605.0 - h[-1, 2, r, c]), "reference_hollis": ans["drawdown_hollis_180d_ft"],
       "watertable_decline_tw1_180d_ft": float(605.0 - h[-1, 0, 30, 30]), "reference_watertable": ans["watertable_decline_tw1_180d_ft"]}
(HERE / "independent_check.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
assert abs(phi / ans["phi_min_ft2"] - 1) < 5e-3 and abs(res["drawdown_hollis_180d_ft"] / ans["drawdown_hollis_180d_ft"] - 1) < 2e-3
assert abs(res["watertable_decline_tw1_180d_ft"] / ans["watertable_decline_tw1_180d_ft"] - 1) < 2e-3
