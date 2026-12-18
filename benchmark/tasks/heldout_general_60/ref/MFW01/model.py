"""MFW01 reference: transient pumping from a multi-aquifer well (MAW) screened in an unconfined sand
and a confined gravel separated by a clay aquitard; damaged (skin) zone around the screen.

Grid (prescribed in the task): 3 layers, 201 x 201 uniform 25 m cells, well in the centre cell.
Layer 1 60-40 m (water table, K 12 m/d, Sy 0.20, Ss 1e-5), layer 2 40-34 m (clay, K 0.02 m/d, Ss 1e-4),
layer 3 34-10 m (gravel, K 35 m/d, Ss 4e-6).  Perimeter of layers 1 and 3 = CHD 55 m.
MAW: radius 0.2 m, skin radius 0.6 m, skin K 5 m/d -> CONDEQN CUMULATIVE (Thiem + skin).
Pumping 2,600 m3/d (30.09 L/s... task gives 30 L/s) for 20 days.

Variants (trap runs):
  skin_only       CONDEQN SKIN (MF6 SKIN omits the Thiem term)
  iconvert0       STO ICONVERT left at default 0 for the water-table layer
  cell_head       well level reported from the GWF cell (layer 3) instead of the MAW head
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

N, DX = 201, 25.0
TOPS = [60.0, 40.0, 34.0, 10.0]
KH = [12.0, 0.02, 35.0]
SS = [1e-5, 1e-4, 4e-6]
SY = 0.20
H0 = 55.0
Q = 30.0e-3 * 86400.0          # 30 L/s
RW, RSK, KSK = 0.2, 0.6, 5.0
TEND = 20.0


def run(variant="reference", nstp=40, tsmult=1.12, n=N, dx=DX):
    ws = RUNROOT / "MFW01" / f"{variant}_n{n}_s{nstp}"
    ws.mkdir(parents=True, exist_ok=True)
    ic = n // 2
    sim = flopy.mf6.MFSimulation(sim_name="mfw01", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(TEND, nstp, tsmult)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-7,
                         outer_maximum=200, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mfw01", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=dx, delc=dx, top=TOPS[0], botm=TOPS[1:],
                            length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH)
    iconv = [0, 0, 0] if variant == "iconvert0" else [1, 0, 0]
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv, ss=SS, sy=SY, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    chd = []
    for k in (0, 2):
        for i in range(n):
            for j in range(n):
                if i in (0, n - 1) or j in (0, n - 1):
                    chd.append([(k, i, j), H0])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    condeqn = "SKIN" if variant == "skin_only" else "CUMULATIVE"
    conn = [[0, 0, (0, ic, ic), TOPS[0], TOPS[1], KSK, RSK],
            [0, 1, (2, ic, ic), TOPS[2], TOPS[3], KSK, RSK]]
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[[0, RW, TOPS[3], H0, condeqn, 2]],
                            connectiondata=conn, perioddata=[[0, "rate", -Q]],
                            head_filerecord="mfw01.maw.hds", budget_filerecord="mfw01.maw.cbc",
                            save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mfw01.hds", budget_filerecord="mfw01.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    hmaw = float(gwf.maw.output.head().get_data().ravel()[0])
    h = gwf.output.head().get_data()
    mcbc = flopy.utils.CellBudgetFile(str(ws / "mfw01.maw.cbc"))
    rec = mcbc.get_data(text="GWF")[-1]           # per-connection MAW-GWF flows (last step)
    q1 = q3 = 0.0
    lay = {int(n1): None for n1 in rec["node2"]}
    for r in rec:
        node = int(r["node2"]) - 1
        k = node // (n * n)
        if k == 0:
            q1 += float(r["q"])
        else:
            q3 += float(r["q"])
    # q is flow from the aquifer into the well? MAW GWF term: negative = to GWF? normalise by sign
    tot = q1 + q3
    pct_lower = 100.0 * q3 / tot
    level = hmaw
    if variant == "cell_head":
        level = float(h[2, ic, ic])
    res = {"wellbore_drawdown_20d_m": H0 - level, "pct_from_lower_aquifer_20d": pct_lower,
           "maw_head": hmaw, "cell_h1": float(h[0, ic, ic]), "cell_h3": float(h[2, ic, ic]),
           "q_conn1": q1, "q_conn3": q3, "h1_edge_mid": float(h[0, ic, 1])}
    for f in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")):
        f.unlink()
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--nstp", type=int, default=40)
    ap.add_argument("--tsmult", type=float, default=1.12)
    a = ap.parse_args()
    res = run(a.variant, a.nstp, a.tsmult)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.nstp == 40:
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("wellbore_drawdown_20d_m", "pct_from_lower_aquifer_20d")}, indent=1))
