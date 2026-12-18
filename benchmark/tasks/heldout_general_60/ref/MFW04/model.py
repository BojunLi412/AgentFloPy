"""MFW04 reference: groundwater mound beneath a managed-aquifer-recharge basin; UZF delays the
infiltration through a 12 m vadose zone; basin operates 40 days, then is dry for 80 days.

Grid (prescribed): 1 layer, 101 x 101 cells of 20 m, land surface 50 m, base 0 m, unconfined (K 15 m/d,
Sy 0.25, Ss 1e-5 1/m); perimeter CHD at the initial water table 38 m.  Basin = 5 x 5 centre cells
(100 m x 100 m), 6,000 m3/d of water -> 0.6 m/d per unit area.  UZF on the basin cells: vks 1.0 m/d,
thtr 0.05, thts 0.30, thti 0.08, eps 4.0.  Periods: 40 d (basin on, 40 steps), 80 d (basin off, 80 steps).

Variants: iconvert0 (STO ICONVERT default 0), volumetric_finf (finf = 6000 / 25 m3/d per cell entered as a
          rate), uzf_persist (no period-2 UZF data -> MF6 keeps applying the period-1 infiltration)
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

N, D = 101, 20.0
TOP, BOT, H0 = 50.0, 0.0, 38.0
K, SY, SS = 15.0, 0.25, 1e-5
QB = 6000.0
VKS, THTR, THTS, THTI, EPS = 1.0, 0.05, 0.30, 0.08, 4.0
T_ON, T_OFF = 40.0, 80.0
OBS_DX = 160.0


def run(variant="reference", sub=1):
    ws = RUNROOT / "MFW04" / f"{variant}_s{sub}"
    ws.mkdir(parents=True, exist_ok=True)
    ic = N // 2
    basin = [(0, i, j) for i in range(ic - 2, ic + 3) for j in range(ic - 2, ic + 3)]
    sim = flopy.mf6.MFSimulation(sim_name="mfw04", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(T_ON, int(T_ON) * sub, 1.0), (T_OFF, int(T_OFF) * sub, 1.0)],
                          time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mfw04", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOT, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
    iconv = 0 if variant == "iconvert0" else 1
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv, ss=SS, sy=SY, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    chd = [[(0, i, j), H0] for i in range(N) for j in range(N) if i in (0, N - 1) or j in (0, N - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    finf = QB / (len(basin) * D * D)
    if variant == "volumetric_finf":
        finf = QB / len(basin)
    pd = [[n, c, 1, -1, 0.5, VKS, THTR, THTS, THTI, EPS] for n, c in enumerate(basin)]
    per = {0: [[n, finf, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for n in range(len(basin))]}
    if variant != "uzf_persist":
        per[1] = [[n, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for n in range(len(basin))]
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=len(basin), ntrailwaves=15, nwavesets=60, packagedata=pd,
                            perioddata=per, budget_filerecord="mfw04.uzf.cbc", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mfw04.hds", budget_filerecord="mfw04.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed {variant}"
    hf = gwf.output.head()
    times = np.array(hf.get_times())
    jo = ic + int(round(OBS_DX / D))
    ts_c = hf.get_ts((0, ic, ic))
    obs = hf.get_ts((0, ic, jo))[:, 1]      # observation well 160 m east of the basin centre (cell centre)
    i40 = int(np.argmin(np.abs(times - T_ON)))
    i120 = int(np.argmin(np.abs(times - (T_ON + T_OFF))))
    ipk = int(np.argmax(ts_c[:, 1]))
    ub = flopy.utils.CellBudgetFile(str(ws / "mfw04.uzf.cbc"))
    dts = np.diff(np.concatenate([[0.0], times]))
    inf = np.array([float(r["q"].sum()) for r in ub.get_data(text="INFILTRATION")])
    rech = np.array([-float(r["q"].sum()) for r in ub.get_data(text="GWF")])
    rej = np.array([float(r["q"].sum()) for r in ub.get_data(text="REJ-INF")]) if "REJ-INF" in [t.decode().strip() for t in ub.textlist] else np.zeros_like(inf)
    res = {"rise_centre_40d_m": float(ts_c[i40, 1] - H0),
           "rise_obs160_120d_m": float(obs[i120] - H0),
           "peak_rise_centre_m": float(ts_c[ipk, 1] - H0), "t_peak_centre_d": float(times[ipk]),
           "rise_obs160_40d_m": float(obs[i40] - H0),
           "max_head": float(ts_c[:, 1].max()),
           "cum_infiltration_m3": float(np.sum(inf * dts)), "cum_recharge_m3": float(np.sum(rech * dts)),
           "cum_rejected_m3": float(np.sum(np.abs(rej) * dts)), "first_recharge_d": float(times[np.argmax(rech > 1.0)])}
    for f in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")):
        f.unlink()
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--sub", type=int, default=1)
    a = ap.parse_args()
    res = run(a.variant, a.sub)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.sub == 1:
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("rise_centre_40d_m", "rise_obs160_120d_m")}, indent=1))
