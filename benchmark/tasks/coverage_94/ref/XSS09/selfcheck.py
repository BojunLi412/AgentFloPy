"""XSS09 self-review: the index sets and conversions rebuilt from the task text and the input files with other tools
than model.py uses (matplotlib point-in-polygon, pandas dates, the flopy model grid), then compared with what
model.build() uses.     python selfcheck.py   -> selfcheck.json"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import flopy
from matplotlib.path import Path as MplPath

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import model
from common import INPUTS, scratch

INP = INPUTS / "XSS09"
res = {}
sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), verbosity_level=0)
gwf = sim.get_model("valley")
mg = gwf.modelgrid
xc, yc = np.array(mg.xcellcenters), np.array(mg.ycellcenters)
bot = gwf.disu.bot.array
top = gwf.disu.top.array
ncpl = 739                                         # the text: 739 cells per layer, numbered layer by layer
assert gwf.disu.nodes.get_data() == 3 * ncpl

# dates of the text and of the schedule -> days
sched = pd.read_csv(INP / "pit_schedule.csv", parse_dates=["start_date"])
d0 = pd.Timestamp("2027-01-01")
days = [(d - d0).days for d in sched["start_date"]]
t_stop = (pd.Timestamp("2031-01-01") - d0).days
t_end = (pd.Timestamp("2046-01-01") - d0).days
res["days"] = {"stage_starts": days, "pumping_stops": t_stop, "end": t_end}

# mined-out cells and drains, stage by stage, as the text defines them
mined = {}
new_per_stage, drains_per_stage = [], []
for _, r in sched.iterrows():
    gj = json.loads((INP / r["footprint_file"]).read_text())
    poly = MplPath(np.array(gj["features"][0]["geometry"]["coordinates"][0]))
    inside = poly.contains_points(np.column_stack([xc, yc]))
    new = [n for n in range(3 * ncpl) if inside[n] and bot[n] >= r["floor_m_AHD"] - 1e-9 and n not in mined]
    for n in new:
        mined[n] = int(r["stage"])
    new_per_stage.append(sorted(new))
    cols = {}
    for n in mined:
        cols.setdefault(n % ncpl, []).append(n)
    drains_per_stage.append(sorted((max(v), float(bot[max(v)])) for v in cols.values()))
res["new_cells_per_stage"] = [len(x) for x in new_per_stage]
res["new_cells_layers"] = [sorted({n // ncpl + 1 for n in x}) for x in new_per_stage]
res["drains_per_stage"] = [len(x) for x in drains_per_stage]
res["drain_elevations_per_stage"] = [sorted({e for _, e in x}) for x in drains_per_stage]

# points of monitoring.csv and the bores
mon = pd.read_csv(INP / "monitoring.csv").set_index("point")
def plan_cell(x, y):
    """the layer-1 node whose square holds the point (cell sizes from the DISU areas)"""
    half = 0.5 * np.sqrt(gwf.disu.area.array[:ncpl])
    hit = np.where((abs(xc[:ncpl] - x) <= half) & (abs(yc[:ncpl] - y) <= half))[0]
    assert len(hit) == 1
    return int(hit[0])
node = lambda p: plan_cell(mon.loc[p, "x_m"], mon.loc[p, "y_m"]) + (int(mon.loc[p, "layer"]) - 1) * ncpl
rc = gwf.get_package("SFR-1").packagedata.get_data()
reach_node = [int(c[0]) for c in rc["cellid"]]
res["node_MB3_1based"] = node("MB3") + 1
res["node_PITGAUGE_1based"] = node("PITGAUGE") + 1
res["reach_DISCHARGE_1based"] = reach_node.index(plan_cell(mon.loc["DISCHARGE", "x_m"], mon.loc["DISCHARGE", "y_m"])) + 1
res["reach_GAUGE_1based"] = reach_node.index(plan_cell(mon.loc["GAUGE", "x_m"], mon.loc["GAUGE", "y_m"])) + 1
bores = pd.read_csv(INP / "dewatering_bores.csv")
res["bores"] = []
for _, b in bores.iterrows():
    n = plan_cell(b["x_m"], b["y_m"])
    conns = []
    for k in range(3):
        ct, cb = (top[n] if k == 0 else bot[n + (k - 1) * ncpl]), bot[n + k * ncpl]
        lo, hi = max(cb, b["screen_bottom_m_AHD"]), min(ct, b["screen_top_m_AHD"])
        if hi > lo:
            conns.append([n + k * ncpl + 1, float(hi), float(lo)])
    res["bores"].append({"bore": b["bore"], "rate_m3_per_d": float(b["rate_L_per_s"]) * 86.4, "connections_node_top_bottom": conns})

# what model.py uses
s2, info = model.build({}, scratch("XSS09", "selfcheck"))
same = {
    "days": [days, t_stop, t_end] == [info["bounds"][:3], info["t_stop"], info["t_end"]],
    "mined_cells": [sorted(x) for x in info["stage_new"]] == new_per_stage,
    "drains": [sorted((int(n), float(e)) for n, e in x) for x in info["stage_drains"]] == drains_per_stage,
    "MB3": info["n_mb3"] == node("MB3"), "PITGAUGE": info["n_pit"] == node("PITGAUGE"),
    "reaches": (info["r_dis"] + 1, info["r_gauge"] + 1) == (res["reach_DISCHARGE_1based"], res["reach_GAUGE_1based"]),
}
maw = s2.get_model("valley").get_package("DW")
cd = maw.connectiondata.get_data()
same["bore_connections"] = [[int(c["cellid"][0]) + 1, float(c["scrn_top"]), float(c["scrn_bot"])] for c in cd] == \
                           [c for b in res["bores"] for c in b["connections_node_top_bottom"]]
pdm = maw.perioddata.get_data(1)
same["bore_rates"] = np.allclose(sorted(-float(r[2]) for r in pdm), sorted(b["rate_m3_per_d"] for b in res["bores"]))
res["identical_to_model_py"] = same
(HERE / "selfcheck.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
assert all(same.values()), same
