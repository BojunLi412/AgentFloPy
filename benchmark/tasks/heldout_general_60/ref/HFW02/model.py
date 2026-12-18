"""HFW02 reference: calibrate sand hydraulic conductivity K and recharge R of a 3-layer valley aquifer to
three deep-piezometer heads and a seepage-run gain on a river sub-reach.

Grid (prescribed): 3 layers, 40 rows x 30 cols, 50 m cells; x east from the river (west edge), y north.
Layer 1 40-18 m upper sand (unconfined, Kh = K, Kv = K/10); layer 2 18-15 m silt (Kh 0.05, Kv 0.005 m/d);
layer 3 15-0 m lower sand (Kh = K, Kv = K/10).  River: RIV in layer-1 cells of column 1, stage linear from
22.0 m (north edge, y = 2000) to 20.0 m (south edge, y = 0) evaluated at the cell centre, bottom = stage - 1.5,
conductance 40 m2/d per metre of river length (x 50 m per cell).  Other edges no-flow.  Uniform recharge R
over the whole top.  Well in layer 3 at (925, 1125), 9 L/s.
Observations (synthetic, generated with K = 14 m/d, R = 280 mm/yr, then rounded): heads in layer 3 at
OB1 (325, 1625), OB2 (775, 575), OB3 (1275, 1325); river gain between gauges at y = 1600 and y = 400
(rows whose centres lie between them).

Variants (trap fits): confined_l1, obs_layer1, riv_cond_per_length, total_gain
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NR, NC, D = 40, 30, 50.0
TOPS = [40.0, 18.0, 15.0, 0.0]
KSILT_H, KSILT_V = 0.05, 0.005
S_N, S_S = 22.0, 20.0
CRIV_PER_M = 40.0
QW = 9.0e-3 * 86400.0
WELL = (925.0, 1125.0)
OBS = {"OB1": (325.0, 1625.0), "OB2": (775.0, 575.0), "OB3": (1275.0, 1325.0)}
GAUGE_N, GAUGE_S = 1600.0, 400.0
K_TRUE, R_TRUE = 14.0, 280.0


def rc(x, y):
    return int((NR * D - y) // D), int(x // D)


def simulate(K, R_mmyr, variant="reference", tag="run"):
    ws = RUNROOT / "HFW02" / tag
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="hfw02", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-11,
                         outer_maximum=500, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hfw02", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=NR, ncol=NC, delr=D, delc=D, top=TOPS[0], botm=TOPS[1:])
    ict = [0, 0, 0] if variant == "confined_l1" else [1, 0, 0]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=ict, k=[K, KSILT_H, K], k33=[K / 10, KSILT_V, K / 10])
    flopy.mf6.ModflowGwfic(gwf, strt=25.0)
    yc = NR * D - (np.arange(NR) + 0.5) * D
    stage = S_S + (S_N - S_S) * yc / (NR * D)
    c = CRIV_PER_M if variant == "riv_cond_per_length" else CRIV_PER_M * D
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, i, 0), stage[i], c, stage[i] - 1.5] for i in range(NR)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=R_mmyr / 1000.0 / 365.0)
    i, j = rc(*WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(2, i, j), -QW]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="hfw02.hds", budget_filerecord="hfw02.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed")
    h = gwf.output.head().get_data()
    lay = 0 if variant == "obs_layer1" else 2
    heads = {k: float(h[lay][rc(*xy)]) for k, xy in OBS.items()}
    riv = gwf.output.budget().get_data(text="RIV")[0]
    qn = {int(n): -float(q) for n, q in zip(riv["node"], riv["q"])}   # + = aquifer -> river
    rows = [i for i in range(NR) if GAUGE_S < yc[i] < GAUGE_N]
    if variant == "total_gain":
        rows = list(range(NR))
    gain = sum(qn[i * NC + 1] for i in rows)      # node = i*NC + 0 + 1 (layer 1, column 1)
    return {"heads": heads, "gain_L_per_s": gain / 86.4, "h1min": float(h[0].min()),
            "wt_min_minus_bot": float((h[0] - TOPS[1]).min())}


def observations():
    p = HERE / "observations.json"
    if p.exists():
        return json.loads(p.read_text())
    s = simulate(K_TRUE, R_TRUE, tag="truth")
    obs = {k: round(v, 2) for k, v in s["heads"].items()}
    obs["gain_L_per_s"] = round(s["gain_L_per_s"], 1)
    p.write_text(json.dumps(obs, indent=1))
    return obs


def fit(variant="reference", obs=None):
    obs = obs or observations()
    names = list(OBS)
    def resid(p):
        K, R = np.exp(p)
        s = simulate(K, R, variant, tag=f"fit_{variant}")
        r = [(s["heads"][n] - obs[n]) / 0.01 for n in names]
        r.append((s["gain_L_per_s"] - obs["gain_L_per_s"]) / 0.1)
        return np.array(r)
    sol = least_squares(resid, x0=np.log([8.0, 200.0]), x_scale=1.0, diff_step=1e-3, xtol=1e-10, ftol=1e-10)
    K, R = np.exp(sol.x)
    s = simulate(K, R, variant, tag=f"fit_{variant}")
    return {"K_sand_m_per_d": float(K), "recharge_mm_per_yr": float(R), "cost": float(sol.cost),
            "nfev": int(sol.nfev), "residuals": resid(sol.x).tolist(), "sim": s}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    a = ap.parse_args()
    print("obs", observations())
    res = fit(a.variant)
    print(json.dumps(res, indent=1))
    if a.variant == "reference":
        (HERE / "answer.json").write_text(json.dumps(
            {"K_sand_m_per_d": res["K_sand_m_per_d"], "recharge_mm_per_yr": res["recharge_mm_per_yr"]}, indent=1))
