"""MSW03 reference: flood routing through a compound channel (CHF, DISV1D, CXS with floodplain
roughness fractions) into a lake held at a fixed level.  Model units: meters and hours.

Trap flags: time_conversion (3600 for hours), sto (transient storage), composite (floodplain n via
MANFRACTION; False = main-channel n for the whole section)."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_cxs, write_dfw, write_disv1d, write_ic, write_list_pkg,
                  write_sim, write_sto_swf, write_swf_nam, write_swf_oc, write_ts)

L, S, Z_UP = 20000.0, 0.0005, 30.0
# compound section: (station m, height above thalweg m)
STATIONS = [0.0, 10.0, 100.0, 106.0, 126.0, 132.0, 222.0, 232.0]
HEIGHTS = [5.0, 3.0, 3.0, 0.0, 0.0, 3.0, 3.0, 5.0]
N_MAIN, N_FP = 0.035, 0.10
SEG_IS_FP = [True, True, False, False, False, True, True]   # segment i between points i and i+1
Q_BASE, Q_PEAK, T_PEAK, T_BACK = 30.0, 400.0, 12.0, 36.0     # m3/s, m3/s, h, h
LAKE_DEPTH = 2.0                                             # m above thalweg at the last cell
T_SIM = 72.0                                                 # h after start of the hydrograph


def hydrograph(t):
    return np.interp(t, [0.0, T_PEAK, T_BACK, 1e9], [Q_BASE, Q_PEAK, Q_BASE, Q_BASE])


def build(ws, dx=200.0, dt=0.1, time_conversion=3600.0, sto=True, composite=True):
    import flopy
    ws = Path(ws)
    n = int(round(L / dx))
    xc = (np.arange(n) + 0.5) * dx
    bot = Z_UP - S * xc
    width = STATIONS[-1]
    pts = []
    for i, (s_, h_) in enumerate(zip(STATIONS, HEIGHTS)):
        seg = min(i, len(SEG_IS_FP) - 1)
        mf = (N_FP / N_MAIN) if (composite and SEG_IS_FP[seg]) else 1.0
        pts.append((s_ / width, h_, mf))
    write_cxs(ws, "chf.cxs", [pts])
    verts = [(i * dx, 0.0) for i in range(n + 1)]
    cells = [(0.5, [i + 1, i + 2]) for i in range(n)]
    pk = [("DISV1D6", "chf.disv1d", "disv1d"), ("DFW6", "chf.dfw", "dfw"), ("CXS6", "chf.cxs", "cxs"),
          ("IC6", "chf.ic", "ic"), ("OC6", "chf.oc", "oc"), ("FLW6", "chf.flw", "flw"), ("CHD6", "chf.chd", "chd")]
    if sto:
        pk.append(("STO6", "chf.sto", "sto"))
        write_sto_swf(ws, "chf.sto", {1: "STEADY-STATE", 2: "TRANSIENT"})
    write_swf_nam(ws, "chf", pk, newton=True)
    write_disv1d(ws, "chf.disv1d", verts, cells, width, bot)
    write_dfw(ws, "chf.dfw", N_MAIN, idcxs=[1] * n, time_conversion=time_conversion)
    write_ic(ws, "chf.ic", np.maximum(bot + 1.5, bot[-1] + LAKE_DEPTH))
    write_swf_oc(ws, "chf.oc", "chf")
    # period 1: 1-h steady base-flow spin-up; hydrograph t = 0 at the end of period 1
    tts = np.array([0.0, 1.0, 1.0 + T_PEAK, 1.0 + T_BACK, 1.0 + T_SIM + 1.0])
    vts = np.array([Q_BASE, Q_BASE, Q_PEAK, Q_BASE, Q_BASE]) * 3600.0   # m3/h (model runs in hours)
    write_ts(ws, "chf.flw.ts", ["qin"], tts, [vts])
    write_list_pkg(ws, "chf.flw", {1: ["1 qin"]}, extra_opts=["TS6 FILEIN chf.flw.ts"])
    write_list_pkg(ws, "chf.chd", {1: [f"{n} {bot[-1] + LAKE_DEPTH:.10g}"]})
    nstp = int(round(T_SIM / dt))
    write_sim(ws, [("CHF6", "chf.nam", "chf")], solutions=[("sim.ims", ["chf"])], time_units="HOURS",
              perioddata=((1.0, 1, 1.0), (T_SIM, nstp, 1.0)),
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-6, rclose=1e-2, outer_maximum=300)})
    run(ws)
    cb = flopy.utils.CellBudgetFile(str(ws / "chf.bud"), precision="double")
    t = np.array(cb.get_times()) - 1.0
    qout = np.array([-r["q"].sum() for r in cb.get_data(text="CHD")]) / 3600.0
    _, v = read_dv(ws / "chf.stg")
    stg_mid = np.array([x[2][n // 2] - bot[n // 2] for x in v])
    return {"t": t, "qout": qout, "dmid": stg_mid, "xmid": xc[n // 2]}


def answer_from(o):
    t, q = o["t"], o["qout"]
    ip = int(np.argmax(q))
    # parabolic refinement of the peak time from the three samples around the maximum
    if 0 < ip < len(q) - 1:
        y0, y1, y2 = q[ip - 1], q[ip], q[ip + 1]
        h = t[ip + 1] - t[ip]
        den = y0 - 2 * y1 + y2
        tp = t[ip] + (0.5 * h * (y0 - y2) / den if den != 0 else 0.0)
    else:
        tp = t[ip]
    return {"peak_inflow_to_lake_m3_per_s": float(q[ip]), "time_of_peak_h": float(tp)}


if __name__ == "__main__":
    here = Path(__file__).parent
    o = build(here / "run")
    ans = answer_from(o)
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans, "q at t=0", o["qout"][0], "max mid depth", o["dmid"].max())
