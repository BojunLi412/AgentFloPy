"""HSW01 reference: flood wave in a channel (CHF) with bank storage in an unconfined aquifer (GWF),
CHF6-GWF6 exchange, transient.  Model units: meters and days.

Period 1: 1-day steady-state spin-up with base flow (both models steady).  Period 2: 10 days transient.
Trap flags: time_conversion, chf_sto (transient CHF storage), cfact_mode ('length'|'area'),
gwf_iconvert (1 correct, 0 = confined storage only)."""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_cxs, write_dfw, write_disv1d, write_exg, write_gwf, write_ic,
                  write_list_pkg, write_sim, write_sto_swf, write_swf_nam, write_swf_oc, write_ts)

LX, LY, DX = 5000.0, 2000.0, 100.0
TOP, BOT = 14.0, 0.0
K_AQ, SY, SS = 25.0, 0.20, 1e-5
H_EDGE = 8.0                         # m, north and south aquifer edges
Z0, Z1 = 10.0, 8.0                   # bed elevation at x = 0 and x = 5000 m
WCH, BANK, N_MAN = 15.0, 4.0, 0.035
KBED, BBED = 0.05, 1.0               # m/d, m
Q_BASE, Q_PEAK, T_PEAK, T_BACK = 10.0, 120.0, 1.0, 3.0   # m3/s, m3/s, d, d
LAKE = 9.2                           # m, lake level held in an extra channel cell beyond x = 5000 m
T_SIM = 10.0                         # d
Y_CH = 1050.0                        # channel centreline (centre of GWF row 10)
OBS_XY = (2550.0, 1150.0)            # observation well (100 m north of the channel)


def build(ws, dx=DX, dt=0.02, time_conversion=86400.0, chf_sto=True, cfact_mode="length", gwf_iconvert=1,
          spinup=True):
    import flopy
    ws = Path(ws)
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    row_ch = int(round((LY - Y_CH) / dx + 0.5))
    xc = (np.arange(ncol) + 0.5) * dx
    chd = {1: [f"1 1 {j + 1} {H_EDGE}" for j in range(ncol)] + [f"1 {nrow} {j + 1} {H_EDGE}" for j in range(ncol)]}
    sto = {"iconvert": gwf_iconvert, "ss": SS, "sy": SY,
           "periods": {1: "STEADY-STATE", 2: "TRANSIENT"} if spinup else {1: "TRANSIENT"}}
    write_gwf(ws, "gwf", 1, nrow, ncol, dx, dx, TOP, BOT, K_AQ, icelltype=1, strt=9.0, chd=chd, sto=sto)
    nch = ncol + 1
    xch = (np.arange(nch) + 0.5) * dx
    bot = Z0 + (Z1 - Z0) * xch / LX
    write_cxs(ws, "chf.cxs", [[(0.0, BANK, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, BANK, 1.0)]])
    pk = [("DISV1D6", "chf.disv1d", "disv1d"), ("DFW6", "chf.dfw", "dfw"), ("CXS6", "chf.cxs", "cxs"),
          ("IC6", "chf.ic", "ic"), ("OC6", "chf.oc", "oc"), ("FLW6", "chf.flw", "flw"), ("CHD6", "chf.chd", "chd")]
    if chf_sto:
        pk.append(("STO6", "chf.sto", "sto"))
        write_sto_swf(ws, "chf.sto", {1: "STEADY-STATE", 2: "TRANSIENT"} if spinup else {1: "TRANSIENT"})
    write_swf_nam(ws, "chf", pk, newton=True)
    write_disv1d(ws, "chf.disv1d", [(i * dx, Y_CH) for i in range(nch + 1)],
                 [(0.5, [i + 1, i + 2]) for i in range(nch)], WCH, bot)
    write_dfw(ws, "chf.dfw", N_MAN, idcxs=[1] * nch, time_conversion=time_conversion)
    write_ic(ws, "chf.ic", np.maximum(bot + 1.0, LAKE))
    write_swf_oc(ws, "chf.oc", "chf")
    off = 1.0 if spinup else 0.0
    tts = np.array([0.0, off, off + T_PEAK, off + T_BACK, off + 1.0 + T_SIM])
    vts = np.array([Q_BASE, Q_BASE, Q_PEAK, Q_BASE, Q_BASE]) * 86400.0
    write_ts(ws, "chf.flw.ts", ["qin"], tts, [vts])
    write_list_pkg(ws, "chf.flw", {1: ["1 qin"]}, extra_opts=["TS6 FILEIN chf.flw.ts"])
    write_list_pkg(ws, "chf.chd", {1: [f"{nch} {LAKE}"]})
    cf = dx if cfact_mode == "length" else dx * WCH
    write_exg(ws, "chfgwf.exg", [f"{j + 1} 1 {row_ch} {j + 1} {KBED / BBED} {cf}" for j in range(ncol)])
    nstp = int(round(T_SIM / dt))
    write_sim(ws, [("CHF6", "chf.nam", "chf"), ("GWF6", "gwf.nam", "gwf")],
              exchanges=[("CHF6-GWF6", "chfgwf.exg", "chf", "gwf")],
              solutions=[("sim.ims", ["chf", "gwf"])], time_units="DAYS",
              perioddata=((1.0, 1, 1.0), (T_SIM, nstp, 1.0)) if spinup else ((T_SIM, nstp, 1.0),),
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-6, rclose=1e-1, outer_maximum=300,
                                             inner_maximum=500, linear="BICGSTAB")})
    run(ws)
    return extract(ws, nrow, ncol, dx, row_ch, off)


def extract(ws, nrow, ncol, dx, row_ch, off=1.0):
    import flopy
    cb = flopy.utils.CellBudgetFile(str(ws / "chf.bud"), precision="double")
    t = np.array(cb.get_times()) - off
    qin = np.array([r["q"].sum() for r in cb.get_data(text="FLW")])
    qout = np.array([-r["q"].sum() for r in cb.get_data(text="CHD")])
    sto = np.array([np.asarray(r).sum() for r in cb.get_data(text="STORAGE")]) if "STORAGE" in \
        [x.decode().strip() for x in cb.get_unique_record_names()] else np.zeros_like(qin)
    leak = qin - qout + sto            # channel -> aquifer (m3/d); STORAGE q > 0 means release from storage
    hf = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    r, c = int((LY - OBS_XY[1]) // dx), int(OBS_XY[0] // dx)
    th = np.array(hf.get_times()) - off
    hobs = np.array([hf.get_data(totim=tt + off)[0, r, c] for tt in th])
    if off == 0.0:   # no spin-up: initial head is the uniform starting head
        th, hobs = np.r_[0.0, th], np.r_[9.0, hobs]
    return {"t": t, "leak": leak, "th": th, "hobs": hobs, "qout": qout, "ws": ws}


def answer_from(o):
    t, leak = o["t"], o["leak"]
    # transient steps only (t > 0); step-wise volumes
    m = t > 1e-9
    dt = np.diff(np.r_[0.0, t[m]])
    vol = float(np.sum(leak[m] * dt))
    hm = o["hobs"][o["th"] > 1e-9]
    h0 = o["hobs"][0]
    return {"net_channel_to_aquifer_volume_0_10d_m3": vol,
            "max_head_rise_obs_well_m": float(hm.max() - h0)}


if __name__ == "__main__":
    here = Path(__file__).parent
    o = build(here / "run")
    ans = answer_from(o)
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans, "peak qout m3/s", o["qout"].max() / 86400, "leak t0", o["leak"][0], "h0", o["hobs"][0])
