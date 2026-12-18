"""HSW02 reference: calibrate the vertical hydraulic conductivity of the soil layer below a small
V-shaped catchment so that the simulated 4-h outflow volume matches the observed volume.
OLF (DIS2D) + GWF (unconfined) + OLF6-GWF6 exchange; meters and seconds.

Trap flags: olf_sto, rain_stop, gwf_iconvert, cfact_mode ('area' correct, 'unit' = 1.0)."""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, run, write_dfw, write_dis2d, write_exg, write_gwf, write_ic, write_list_pkg,
                  write_sim, write_sto_swf, write_swf_nam, write_swf_oc)

DAY = 86400.0
NCOL, NROW, DX = 31, 20, 20.0          # 620 m x 400 m, outlet at the south edge of column 16
Z_OUT, SY_LONG, SX_SIDE = 50.0, 0.03, 0.04
N_MAN = 0.06
RAIN = 30.0 / 1000.0 / 3600.0          # m/s for 60 min
T_RAIN, T_END = 3600.0, 4 * 3600.0
B_SOIL = 0.5                           # m, soil layer thickness between ponded water and aquifer
K_AQ, SY, SS = 1.0, 0.10, 1e-5         # m/d, -, 1/m
AQ_THICK, DTW0 = 15.0, 1.0             # aquifer bottom 15 m below surface; initial water table 1 m below
V_OBS = 2650.0                         # m3, observed outflow volume 0-4 h


def surface(dx=DX):
    ncol, nrow = int(round(NCOL * DX / dx)), int(round(NROW * DX / dx))
    xc = (np.arange(ncol) + 0.5) * dx
    yc = nrow * dx - (np.arange(nrow) + 0.5) * dx      # row 1 = north edge
    xm = ncol * dx / 2
    z = Z_OUT + SY_LONG * yc[:, None] + SX_SIDE * np.abs(xc - xm)[None, :]
    return ncol, nrow, z


def build(ws, ksoil_m_per_d, dx=DX, dt=10.0, olf_sto=True, rain_stop=True, gwf_iconvert=1, cfact_mode="area"):
    ws = Path(ws)
    ncol, nrow, z = surface(dx)
    jout = ncol // 2
    pk = [("DIS2D6", "olf.dis2d", "dis"), ("DFW6", "olf.dfw", "dfw"), ("IC6", "olf.ic", "ic"),
          ("OC6", "olf.oc", "oc"), ("PCP6", "olf.pcp", "pcp"), ("ZDG6", "olf.zdg", "zdg")]
    if olf_sto:
        pk.append(("STO6", "olf.sto", "sto"))
        write_sto_swf(ws, "olf.sto", {1: "TRANSIENT"})
    write_swf_nam(ws, "olf", pk, newton=True)
    write_dis2d(ws, "olf.dis2d", nrow, ncol, dx, dx, z)
    write_dfw(ws, "olf.dfw", N_MAN)
    write_ic(ws, "olf.ic", z)
    write_swf_oc(ws, "olf.oc", "olf")
    rows = [f"{i + 1} {j + 1} {RAIN:.12g}" for i in range(nrow) for j in range(ncol)]
    write_list_pkg(ws, "olf.pcp", {1: rows, 2: []} if rain_stop else {1: rows})
    write_list_pkg(ws, "olf.zdg", {1: [f"{nrow} {jout + 1} 0 {dx} {SY_LONG} {N_MAN}"]})
    sto = {"iconvert": gwf_iconvert, "ss": SS, "sy": SY, "periods": {1: "TRANSIENT"}}
    write_gwf(ws, "gwf", 1, nrow, ncol, dx, dx, z, (z - AQ_THICK)[None], K_AQ / DAY, icelltype=1,
              strt=(z - DTW0)[None], sto=sto)
    bl = ksoil_m_per_d / B_SOIL / DAY
    cf = dx * dx if cfact_mode == "area" else 1.0
    write_exg(ws, "olfgwf.exg", [f"{i + 1} {j + 1} 1 {i + 1} {j + 1} {bl:.12g} {cf:.10g}"
                                 for i in range(nrow) for j in range(ncol)])
    n1, n2 = int(round(T_RAIN / dt)), int(round((T_END - T_RAIN) / dt))
    write_sim(ws, [("OLF6", "olf.nam", "olf"), ("GWF6", "gwf.nam", "gwf")],
              exchanges=[("OLF6-GWF6", "olfgwf.exg", "olf", "gwf")],
              solutions=[("sim.ims", ["olf", "gwf"])], time_units="SECONDS",
              perioddata=((T_RAIN, n1, 1.0), (T_END - T_RAIN, n2, 1.0)),
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-7, rclose=1e-8, outer_maximum=200,
                                             inner_maximum=300, linear="BICGSTAB")})
    run(ws)
    txt = (ws / "olf.lst").read_text()
    blk = txt[txt.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
    zdg_out = float(re.findall(r"\bZDG\s*=\s*([-\d.E+]+)\s+ZDG\s*=", blk)[1])
    return zdg_out


def calibrate(ws_root, lo=0.01, hi=2.0, tol=1e-4, scan=False, kmax=1e4, **kw):
    """Bisection in log K on V(K) - V_OBS (V decreases with K).
    scan=True: bracket by doubling K from `lo` (used for the trap runs, where the root can be far away and
    very large K may not converge); runs that fail are recorded as None."""
    ws_root = Path(ws_root)
    hist = []
    def f(k):
        try:
            v = build(ws_root / "cal_run", k, **kw)
        except RuntimeError:
            hist.append((k, None))
            raise
        hist.append((k, v))
        return v - V_OBS
    if scan:
        flo = f(lo)
        if flo < 0:
            return None, hist
        k = lo
        while True:
            k2 = k * 2.0
            if k2 > kmax:
                return None, hist
            try:
                f2 = f(k2)
            except RuntimeError:
                return None, hist
            if f2 <= 0:
                lo, hi = k, k2
                break
            k, flo = k2, f2
    else:
        flo, fhi = f(lo), f(hi)
        if flo * fhi > 0:
            return None, hist
    a, b = np.log(lo), np.log(hi)
    for _ in range(60):
        c = 0.5 * (a + b)
        fc = f(np.exp(c))
        if (fc > 0) == (flo > 0):
            a, flo = c, fc
        else:
            b = c
        if b - a < tol:
            break
    return float(np.exp(0.5 * (a + b))), hist


if __name__ == "__main__":
    here = Path(__file__).parent
    if len(sys.argv) > 1 and sys.argv[1] == "forward":
        print(build(here / "fwd", float(sys.argv[2])))
        sys.exit()
    k, hist = calibrate(here / "run")
    ans = {"soil_vertical_K_m_per_d": k}
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    (here / "calibration_history.json").write_text(json.dumps(hist, indent=1))
    print(ans)
