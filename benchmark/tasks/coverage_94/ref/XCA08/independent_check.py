"""XCA08: independent rebuild from the request text (different code path: shapely point-in-polygon, list-based
recharge with explicit layers, spring discharge from the budget file, heads from the head file). Evaluates Phi and the
predictions at the reference parameters; they must reproduce answer.json. K of the alluvium (not a graded key) is
taken from verification.json."""
import json
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np
import pandas as pd
from shapely.geometry import Point, Polygon

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XCA08"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ans = json.loads((HERE / "answer.json").read_text())
k_all = json.loads((HERE / "verification.json").read_text())["extra"]["k_alluvium_m_per_d"]
gj = json.loads((INP / "basin.geojson").read_text())
poly = {f["properties"]["name"]: Polygon(f["geometry"]["coordinates"][0]) for f in gj["features"]}
NR, NC, D = 45, 60, 200.0
mask = {n: np.zeros((NR, NC), bool) for n in poly}
for i in range(NR):
    for j in range(NC):
        pt = Point((j + 0.5) * D, (NR - i - 0.5) * D)        # row 1 is the northern row
        for n in poly:
            mask[n][i, j] = poly[n].contains(pt)
assert mask["basin"].sum() == 1953 and mask["alluvium"].sum() == 412 and mask["lake"].sum() == 35
rc = lambda x, y: (NR - 1 - int(y // D), int(x // D))
wells, heads = pd.read_csv(INP / "wells.csv"), pd.read_csv(INP / "heads.csv")
springs, river = pd.read_csv(INP / "springs.csv"), pd.read_csv(INP / "river_cells.csv")


def run(kmax, f, q_new=0.0, drought=False):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, inner_maximum=500, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="b", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=NR, ncol=NC, delr=D, delc=D, top=115.0, botm=[100.0, 0.0],
                            idomain=[mask["alluvium"].astype(int), mask["basin"].astype(int)])
    flopy.mf6.ModflowGwfic(gwf, strt=118.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[k_all, kmax], k22=[k_all, kmax / 5.0], k33=[0.2, 0.05],
                            angle1=[0.0, 30.0], xt3doptions="XT3D")
    fr = f * (0.6 if drought else 1.0) / 1000.0 / 365.25
    rch = []
    for i in range(NR):
        for j in range(NC):
            if mask["alluvium"][i, j]:
                rch.append(((0, i, j), 60.0 * fr))
            elif mask["basin"][i, j]:
                rch.append(((1, i, j), 150.0 * fr))
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch)
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((0, i, j), 112.0, 0.05 * D * D) for i, j in zip(*np.nonzero(mask["lake"]))])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, int(r.row) - 1, int(r.column) - 1), r.stage_m, r.conductance_m2_per_d, r.stage_m - 1.5)
                                                     for r in river.itertuples()])
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[((1, *rc(4300, 5500)), 117.0, 500.0), ((1, *rc(5500, 6300)), 118.5, 500.0)])
    wel = [((0 if r.unit == "alluvium" else 1, *rc(r.x_m, r.y_m)), -r.rate_L_per_s * 86.4) for r in wells.itertuples()]
    if q_new:
        wel.append(((1, *rc(6500, 7300)), -q_new * 86.4))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="b.hds", budget_filerecord="b.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    assert "Normal termination" in subprocess.run([MF6], cwd=ws, capture_output=True, text=True).stdout
    h = flopy.utils.HeadFile(ws / "b.hds").get_data()
    q = flopy.utils.CellBudgetFile(ws / "b.cbc", precision="double").get_data(text="DRN")[0]["q"].sum()
    hs = np.array([h[(0 if r.unit == "alluvium" else 1, *rc(r.x_m, r.y_m))] for r in heads.itertuples()])
    return hs, -q / 86.4


kmax, f = ans["kmax_sandstone_m_per_d"], ans["recharge_factor"]
hs, spring = run(kmax, f)
phi = float((((heads.head_m - hs) / heads.sd_m) ** 2).sum() + ((springs.discharge_L_per_s.sum() - spring) / 2.0) ** 2)
hp, _ = run(kmax, f, q_new=15.0)
_, sd = run(kmax, f, drought=True)
_, s24 = run(kmax, f, q_new=ans["max_rate_average_L_per_s"])
res = {"phi_at_reference_parameters": phi, "phi_min_reference": ans["phi_min"],
       "head_s07_pred_m": float(hp[list(heads.well).index("S-07")]), "reference_head": ans["head_s07_pred_m"],
       "spring_flow_drought_L_per_s": float(sd), "reference_spring_drought": ans["spring_flow_drought_L_per_s"],
       "spring_flow_at_reference_max_rate_L_per_s": float(s24), "licence_minimum": 20.0}
(HERE / "independent_check.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
assert abs(phi / ans["phi_min"] - 1) < 5e-3 and abs(res["head_s07_pred_m"] - ans["head_s07_pred_m"]) < 5e-3
assert abs(sd / ans["spring_flow_drought_L_per_s"] - 1) < 2e-3 and abs(s24 - 20.0) < 0.01
