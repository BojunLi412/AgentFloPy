"""MSW02 reference: storm runoff and infiltration on a hillslope; OLF (DIS2D) coupled to an unconfined
aquifer (GWF) with an OLF6-GWF6 exchange.  Model units: meters and seconds.

Flags for trap runs: olf_sto (OLF storage package present), rain_stop (empty PCP block after the storm),
gwf_iconvert (1 = unconvertible->convertible correct, 0 = confined storage)."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_dfw, write_dis2d, write_exg, write_gwf, write_ic,
                  write_list_pkg, write_sim, write_sto_swf, write_swf_nam, write_swf_oc)

DAY = 86400.0
LX, LY, DX = 300.0, 100.0, 10.0
Z_TOP_UP, SLOPE = 20.0, 0.02          # land surface 20 m at x = 0, falling 2 % toward x = 300 m
N_MAN = 0.08                          # s m^-1/3
RAIN = 50.0 / 1000.0 / 3600.0         # m/s for the first 40 min
T_RAIN, T_END = 40 * 60.0, 3 * 3600.0
KSOIL_UP, KSOIL_LO, BSOIL = 0.20, 0.05, 1.0     # m/d (x < 150 m / x >= 150 m), m
K_AQ, SY, SS = 10.0, 0.15, 1e-5       # m/d, -, 1/m
AQ_THICK, DTW0 = 12.0, 3.0            # aquifer bottom 12 m below land surface, water table 3 m below at t=0


def build(ws, dx=DX, dt=10.0, olf_sto=True, rain_stop=True, gwf_iconvert=1):
    import flopy
    ws = Path(ws)
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = (np.arange(ncol) + 0.5) * dx
    zs = Z_TOP_UP - SLOPE * xc
    zs2 = np.tile(zs, (nrow, 1))
    n1, n2 = int(round(T_RAIN / dt)), int(round((T_END - T_RAIN) / dt))
    # OLF
    pk = [("DIS2D6", "olf.dis2d", "dis"), ("DFW6", "olf.dfw", "dfw"), ("IC6", "olf.ic", "ic"),
          ("OC6", "olf.oc", "oc"), ("PCP6", "olf.pcp", "pcp"), ("ZDG6", "olf.zdg", "zdg")]
    if olf_sto:
        pk.append(("STO6", "olf.sto", "sto"))
        write_sto_swf(ws, "olf.sto", {1: "TRANSIENT"})
    write_swf_nam(ws, "olf", pk, newton=True)
    write_dis2d(ws, "olf.dis2d", nrow, ncol, dx, dx, zs2)
    write_dfw(ws, "olf.dfw", N_MAN)
    write_ic(ws, "olf.ic", zs2)
    write_swf_oc(ws, "olf.oc", "olf")
    rows = [f"{i + 1} {j + 1} {RAIN:.12g}" for i in range(nrow) for j in range(ncol)]
    write_list_pkg(ws, "olf.pcp", {1: rows, 2: []} if rain_stop else {1: rows})
    write_list_pkg(ws, "olf.zdg", {1: [f"{i + 1} {ncol} 0 {dx} {SLOPE} {N_MAN}" for i in range(nrow)]})
    # GWF
    botm = zs2 - AQ_THICK
    k = K_AQ / DAY
    strt = zs2 - DTW0
    chd = {1: [f"1 {i + 1} {ncol} {strt[i, -1]:.10g}" for i in range(nrow)]}
    sto = {"iconvert": gwf_iconvert, "ss": SS, "sy": SY, "periods": {1: "TRANSIENT"}}
    write_gwf(ws, "gwf", 1, nrow, ncol, dx, dx, zs2, botm[None], k, icelltype=1, strt=strt[None], chd=chd, sto=sto)
    # exchange: bedleak = Ksoil/b (1/s), cfact = overlapping area (m2)
    exg = []
    for i in range(nrow):
        for j in range(ncol):
            bl = (KSOIL_UP if xc[j] < 150.0 else KSOIL_LO) / BSOIL / DAY
            exg.append(f"{i + 1} {j + 1} 1 {i + 1} {j + 1} {bl:.10g} {dx * dx:.10g}")
    write_exg(ws, "olfgwf.exg", exg)
    write_sim(ws, [("OLF6", "olf.nam", "olf"), ("GWF6", "gwf.nam", "gwf")],
              exchanges=[("OLF6-GWF6", "olfgwf.exg", "olf", "gwf")],
              solutions=[("sim.ims", ["olf", "gwf"])], time_units="SECONDS",
              perioddata=((T_RAIN, n1, 1.0), (T_END - T_RAIN, n2, 1.0)),
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-7, rclose=1e-9, outer_maximum=200,
                                             inner_maximum=300, linear="BICGSTAB")})
    run(ws)
    cb = flopy.utils.CellBudgetFile(str(ws / "olf.bud"), precision="double")
    t = np.array(cb.get_times())
    qout = np.array([-r["q"].sum() for r in cb.get_data(text="ZDG")])
    # infiltration = rain - runoff - change in surface storage (from the OLF budget per step)
    sto_ = cb.get_data(text="STORAGE") if olf_sto else None
    pcp = np.array([r["q"].sum() for r in cb.get_data(text="PCP")])
    return {"t": t, "qout": qout, "pcp": pcp, "ws": ws, "dt": dt}


def infiltration_volume(o):
    """Cumulative OLF -> GWF exchange volume read from the OLF listing file (CUMULATIVE VOLUME column)."""
    import re
    txt = (Path(o["ws"]) / "olf.lst").read_text()
    blk = txt[txt.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
    m = re.findall(r"FLOW-JA-FACE\s*=\s*([-\d.E+]+)\s+FLOW-JA-FACE\s*=\s*([-\d.E+]+)\s+OLF-GWF", blk)
    cum_in, cum_out = float(m[0][0]), float(m[1][0])
    return cum_out - cum_in


def answer_from(o):
    t, q = o["t"], o["qout"]
    ip = int(np.argmax(q))
    return {"peak_outflow_L_per_s": float(q[ip] * 1000.0),
            "infiltration_volume_0_3h_m3": float(infiltration_volume(o))}


if __name__ == "__main__":
    here = Path(__file__).parent
    o = build(here / "run")
    ans = answer_from(o)
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    ip = int(np.argmax(o["qout"]))
    print(ans, "t_peak_min", o["t"][ip] / 60, "rain vol", RAIN * T_RAIN * LX * LY,
          "runoff vol", np.sum(o["qout"]) * o["dt"])
