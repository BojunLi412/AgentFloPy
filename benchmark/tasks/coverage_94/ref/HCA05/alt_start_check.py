"""HCA05: alternative formulation of the initial state. Instead of a steady first stress period, the delivered steady
model is run on its own, its heads are written into IC, and the transient model starts directly with January 2019.
At the reference parameters this must give the same month-end heads and the same forecast as the reference."""
import calendar
import json
import subprocess
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import MF6, clean_binaries, read_obs, run_mf6, workspace  # noqa: E402

ans = json.loads((HERE / "answer.json").read_text())
sy, frac = ans["specific_yield"], ans["recharge_fraction"]
ym, days, P, Q, H = M.load_inputs()
# 1. the delivered steady model as it is
ws0 = workspace("alt_steady", HERE)
sim = flopy.mf6.MFSimulation.load(sim_ws=str(M.INP / "model"), exe_name=MF6, verbosity_level=0)
sim.set_sim_path(str(ws0))
sim.write_simulation(silent=True)
run_mf6(ws0)
h0 = flopy.utils.HeadFile(ws0 / "kp.hds").get_data()
# 2. transient model 2019-2022 starting from those heads
P2 = np.concatenate([P, 0.6 * P[24:36]])
q2 = np.vstack([Q, 1.15 * Q[24:36]]) * M.LPS
d2 = np.concatenate([days, [calendar.monthrange(2022, m)[1] for m in range(1, 13)]]).astype(float)
ws = workspace("alt_transient", HERE)
sim = flopy.mf6.MFSimulation.load(sim_ws=str(M.INP / "model"), exe_name=MF6, verbosity_level=0)
sim.set_sim_path(str(ws))
gwf = sim.get_model("kp")
sim.tdis.nper = 48
sim.tdis.perioddata = [(float(d), 3, 1.0) for d in d2]
gwf.ic.strt = h0
flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=M.SS, sy=sy, transient={0: True})
rch0 = gwf.rcha.recharge.get_data()[0]
wel0 = gwf.wel.stress_period_data.get_data()[0]
rch, wel = {}, {}
for i in range(48):
    rch[i] = np.full_like(rch0, frac * P2[i] / 1000.0 / d2[i])
    w = wel0.copy()
    for j, name in enumerate(M.WELL_ORDER):
        w["q"][[str(b).lower() == name.lower() for b in w["boundname"]]] = -q2[i, j]
    wel[i] = w
gwf.rcha.recharge = rch
gwf.wel.stress_period_data = wel
flopy.mf6.ModflowUtlobs(gwf, continuous={"kp.obs.csv": [(n.replace("-", ""), "HEAD", (0, r - 1, c - 1)) for n, (r, c) in M.OBS.items()]}, digits=14)
sim.write_simulation(silent=True)
run_mf6(ws)
o = read_obs(ws / "kp.obs.csv")
ends = np.arange(1, 49) * 3 - 1
phi = float(sum(((H[:, j] - o[n.replace("-", "")][ends][:36]) ** 2).sum() for j, n in enumerate(M.OBS)))
res = {"phi_at_reference_parameters": phi, "phi_min_reference": ans["phi_min_m2"],
       "head_ow2_end_2022_m": float(o["OW2"][ends][-1]), "reference": ans["head_ow2_end_2022_m"]}
(HERE / "alt_start_check.json").write_text(json.dumps(res, indent=1))
clean_binaries(HERE / "ws")
print(json.dumps(res, indent=1))
assert abs(phi / ans["phi_min_m2"] - 1) < 2e-3 and abs(res["head_ow2_end_2022_m"] - ans["head_ow2_end_2022_m"]) < 1e-3
