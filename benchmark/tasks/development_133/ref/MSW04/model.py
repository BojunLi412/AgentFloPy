"""MSW04 reference: tilted V-catchment storm hydrograph (OLF, DIS2D).  Meters and seconds.

Geometry: two 800 m x 1000 m planes draining laterally (slope 0.05) to a 20 m wide central channel;
everything also slopes 0.02 toward the outlet edge y = 0.  Rain 36 mm/h for 20 min, simulate 120 min.
Trap flags: rain_stop (empty PCP block in period 2), dt (time-step length, s).
(A run without STO does not converge in this 2-D model, so it is not a silent trap here.)"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, run, write_dfw, write_dis2d, write_ic, write_list_pkg, write_sim, write_sto_swf,
                  write_swf_nam, write_swf_oc)

LP, WCH, LY = 800.0, 20.0, 1000.0
SX, SY = 0.05, 0.02
N_PLANE, N_CH = 0.015, 0.15
RAIN = 36.0 / 1000.0 / 3600.0
T_RAIN, T_END = 20 * 60.0, 120 * 60.0
Z_OUT = 100.0          # channel bed elevation at the outlet edge y = 0


def grid(dxp):
    npl = int(round(LP / dxp))
    delr = np.r_[np.full(npl, dxp), WCH, np.full(npl, dxp)]
    xe = np.r_[0.0, np.cumsum(delr)]
    xc = 0.5 * (xe[:-1] + xe[1:])
    return delr, xc, npl


def build(ws, dxp=20.0, dy=20.0, dt=2.0, sto=True, rain_stop=True):
    import flopy
    ws = Path(ws)
    delr, xc, npl = grid(dxp)
    ncol = len(delr)
    nrow = int(round(LY / dy))
    yc = LY - (np.arange(nrow) + 0.5) * dy           # row 1 at the top (y = 1000 m)
    xch = LP + WCH / 2
    # bed: channel at Z_OUT + SY*y, planes rise SX away from the channel banks
    dist = np.clip(np.abs(xc - xch) - WCH / 2, 0, None)
    bot = Z_OUT + SY * yc[:, None] + SX * dist[None, :]
    nman = np.where(np.abs(xc - xch) < WCH / 2, N_CH, N_PLANE)
    nman2 = np.tile(nman, (nrow, 1))
    jch = npl                                          # 0-based channel column
    pk = [("DIS2D6", "olf.dis2d", "dis"), ("DFW6", "olf.dfw", "dfw"), ("IC6", "olf.ic", "ic"),
          ("OC6", "olf.oc", "oc"), ("PCP6", "olf.pcp", "pcp"), ("ZDG6", "olf.zdg", "zdg")]
    if sto:
        pk.append(("STO6", "olf.sto", "sto"))
        write_sto_swf(ws, "olf.sto", {1: "TRANSIENT"})
    write_swf_nam(ws, "olf", pk, newton=True)
    write_dis2d(ws, "olf.dis2d", nrow, ncol, delr, dy, bot)
    write_dfw(ws, "olf.dfw", nman2)
    write_ic(ws, "olf.ic", bot)
    write_swf_oc(ws, "olf.oc", "olf")
    rows = [f"{i + 1} {j + 1} {RAIN:.12g}" for i in range(nrow) for j in range(ncol)]
    write_list_pkg(ws, "olf.pcp", {1: rows, 2: []} if rain_stop else {1: rows})
    write_list_pkg(ws, "olf.zdg", {1: [f"{nrow} {jch + 1} 0 {WCH} {SY} {N_CH}"]})
    n1, n2 = int(round(T_RAIN / dt)), int(round((T_END - T_RAIN) / dt))
    write_sim(ws, [("OLF6", "olf.nam", "olf")], solutions=[("sim.ims", ["olf"])],
              perioddata=((T_RAIN, n1, 1.0), (T_END - T_RAIN, n2, 1.0)),
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-6, rclose=1e-6, outer_maximum=200,
                                             inner_maximum=500, linear="BICGSTAB")})
    run(ws)
    cb = flopy.utils.CellBudgetFile(str(ws / "olf.bud"), precision="double")
    t = np.array(cb.get_times())
    q = np.array([-r["q"].sum() for r in cb.get_data(text="ZDG")])
    return {"t": t, "q": q}


def answer_from(o):
    return {"peak_discharge_m3_per_s": float(o["q"].max())}


if __name__ == "__main__":
    here = Path(__file__).parent
    o = build(here / "run")
    ans = answer_from(o)
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans, "q at 20, 60, 120 min", np.interp([1200, 3600, 7200], o["t"], o["q"]))
