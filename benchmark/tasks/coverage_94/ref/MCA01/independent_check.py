"""MCA01: independent rebuild from the request text only (different code path: list-based recharge, heads from the
binary head file, budget from the listing file). Evaluates Phi and the two predictions at the reference parameters;
they must reproduce answer.json."""
import json
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "MCA01"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ans = json.loads((HERE / "answer.json").read_text())
zones = pd.read_csv(INP / "zones.csv", header=None).to_numpy()
heads = pd.read_csv(INP / "heads.csv")
gain = pd.read_csv(INP / "river_gain.csv").iloc[0]


def run(k_sand, k_gravel, rch_mm_yr, pw2):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="v", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nrow=30, ncol=50, delr=100.0, delc=100.0, top=50.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=np.where(zones == 2, k_gravel, k_sand))
    r = rch_mm_yr / 1000.0 / 365.25
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, i, j), r) for i in range(30) for j in range(50)])
    riv = []
    for col in range(1, 51):                              # one-based columns, river in row 30
        stage = 26.0 - 4.0 * (col - 1) / 49.0             # linear between the centres of column 1 and column 50
        riv.append(((0, 29, col - 1), stage, 0.25 * 20.0 * 100.0 / 1.0, stage - 2.0))
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, row - 1, 49), 21.0) for row in range(1, 30)])
    wel = [((0, 12 - 1, 20 - 1), -12.0 * 86.4)]
    if pw2:
        wel.append(((0, 30 - int(1850 // 100) - 1, int(3250 // 100)), -20.0 * 86.4))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="v.hds", saverecord=[("HEAD", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    out = subprocess.run([MF6], cwd=ws, capture_output=True, text=True).stdout
    assert "Normal termination" in out
    h = flopy.utils.HeadFile(ws / "v.hds").get_data()[0]
    inc = flopy.utils.Mf6ListBudget(ws / "v.lst").get_incremental()[-1]
    g = (inc["RIV_OUT"] - inc["RIV_IN"]) / 86.4             # L/s from the aquifer to the river
    hs = np.array([h[30 - int(y // 100) - 1, int(x // 100)] for x, y in zip(heads.x_m, heads.y_m)])
    return hs, g


p = (ans["k_sand_m_per_d"], ans["k_gravel_m_per_d"], ans["recharge_mm_per_yr"])
hs, g = run(*p, pw2=False)
phi = float((((heads.head_m - hs) / heads.sd_m) ** 2).sum() + ((gain.gain_L_per_s - g) / gain.sd_L_per_s) ** 2)
hp, gp = run(*p, pw2=True)
hb = float(hp[list(heads.well).index("B-08")])
res = {"phi_at_reference_parameters": phi, "phi_min_reference": ans["phi_min"], "head_b08_pred_m": hb,
       "head_b08_reference": ans["head_b08_pred_m"], "river_gain_pred_L_per_s": float(gp),
       "river_gain_reference": ans["river_gain_pred_L_per_s"]}
(HERE / "independent_check.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
assert abs(phi / ans["phi_min"] - 1) < 2e-3 and abs(hb - ans["head_b08_pred_m"]) < 2e-3 and abs(gp / ans["river_gain_pred_L_per_s"] - 1) < 2e-3
