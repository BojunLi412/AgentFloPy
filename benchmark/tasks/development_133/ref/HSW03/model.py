"""HSW03 reference: storm ponding at a curb inlet on a triangulated parking lot (OLF, DISV2D).
Meters and seconds.  Rain hyetograph (block intensities) applied with stress periods; the inlet is a
critical-depth (CDB) boundary of width 0.6 m on the inlet triangle.

Trap flags: sto, hyeto ('periods' correct | 'ts_linear' = time series with LINEAR interpolation |
'no_stop' = periods but no rain-off block), outlet ('CDB' | 'ZDG')."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_dfw, write_disv2d, write_ic, write_list_pkg, write_sim,
                  write_sto_swf, write_swf_nam, write_swf_oc, write_ts)

LX, LY, H = 120.0, 80.0, 10.0
SX, SY, Y_LOW = 0.015, 0.010, 45.0
N_MAN = 0.016
BLOCKS = [(600.0, 20.0), (600.0, 50.0), (600.0, 100.0), (1800.0, 0.0)]   # (duration s, mm/h)
W_INLET = 0.6
THRESH = 0.05


def zsurf(x, y):
    return 10.0 + SX * x + SY * np.abs(y - Y_LOW)


def mesh(h=H):
    nx, ny = int(round(LX / h)), int(round(LY / h))
    verts = [(i * h, j * h) for j in range(ny + 1) for i in range(nx + 1)]
    vid = lambda i, j: j * (nx + 1) + i + 1
    cells = []
    for j in range(ny):
        for i in range(nx):
            sw, se, ne, nw = vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)
            for tri in ([sw, nw, ne], [sw, ne, se]):          # clockwise: upper-left, lower-right
                xs = np.mean([verts[k - 1][0] for k in tri])
                ys = np.mean([verts[k - 1][1] for k in tri])
                cells.append((xs, ys, tri))
    return verts, cells


def inlet_cell(cells, h=H):
    # upper-left triangle of the square x in [0, h], y in [40, 50] (touches the west edge)
    for k, (xs, ys, tri) in enumerate(cells):
        if xs < h / 2 and 40.0 < ys < 50.0 and abs(xs - h / 3) < 1e-6:
            return k
    raise RuntimeError


def build(ws, h=H, dt=5.0, sto=True, hyeto="periods", outlet="CDB", one_step=False):
    import flopy
    ws = Path(ws)
    verts, cells = mesh(h)
    bot = np.array([zsurf(x, y) for x, y, _ in cells])
    kin = inlet_cell(cells, h)
    nc = len(cells)
    pk = [("DISV2D6", "olf.disv2d", "dis"), ("DFW6", "olf.dfw", "dfw"), ("IC6", "olf.ic", "ic"),
          ("OC6", "olf.oc", "oc"), ("PCP6", "olf.pcp", "pcp"), (f"{outlet}6", f"olf.{outlet.lower()}", "out")]
    if sto:
        pk.append(("STO6", "olf.sto", "sto"))
        write_sto_swf(ws, "olf.sto", {1: "TRANSIENT"})
    write_swf_nam(ws, "olf", pk, newton=True)
    write_disv2d(ws, "olf.disv2d", verts, cells, bot)
    write_dfw(ws, "olf.dfw", N_MAN)
    write_ic(ws, "olf.ic", bot)
    write_swf_oc(ws, "olf.oc", "olf")
    if hyeto == "ts_linear":
        # same block values given as points at the block starts, linearly interpolated
        tt, vv, t0 = [], [], 0.0
        for d, r in BLOCKS:
            tt.append(t0); vv.append(r / 1000 / 3600); t0 += d
        tt.append(t0); vv.append(0.0)
        write_ts(ws, "olf.pcp.ts", ["rain"], tt, [vv], method="LINEAR")
        write_list_pkg(ws, "olf.pcp", {1: [f"{k + 1} rain" for k in range(nc)]}, extra_opts=["TS6 FILEIN olf.pcp.ts"])
        pdata = ((sum(d for d, _ in BLOCKS), int(round(sum(d for d, _ in BLOCKS) / dt)), 1.0),)
    else:
        per = {}
        for ip, (d, r) in enumerate(BLOCKS):
            if r > 0:
                per[ip + 1] = [f"{k + 1} {r / 1000 / 3600:.12g}" for k in range(nc)]
            elif hyeto == "periods":
                per[ip + 1] = []
        write_list_pkg(ws, "olf.pcp", per, maxbound=nc)
        pdata = tuple((d, 1 if one_step else int(round(d / dt)), 1.0) for d, _ in BLOCKS)
    if outlet == "CDB":
        write_list_pkg(ws, "olf.cdb", {1: [f"{kin + 1} 0 {W_INLET}"]})
    else:
        write_list_pkg(ws, "olf.zdg", {1: [f"{kin + 1} 0 {W_INLET} {SX} {N_MAN}"]})
    write_sim(ws, [("OLF6", "olf.nam", "olf")], solutions=[("sim.ims", ["olf"])], perioddata=pdata,
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-7, rclose=1e-8, outer_maximum=200)})
    run(ws)
    t, v = read_dv(ws / "olf.stg")
    d = np.array([x[2][kin] for x in v]) - bot[kin]
    return {"t": np.array(t), "d": d, "kin": kin, "bot": bot}


def crossings(t, d, thr=THRESH):
    """Return (first upward crossing, last downward crossing) times, linear interpolation between
    saved steps; t = 0 has depth 0 (dry start)."""
    t = np.r_[0.0, t]
    d = np.r_[0.0, d]
    above = d >= thr
    i = int(np.argmax(above))
    t_up = np.interp(thr, [d[i - 1], d[i]], [t[i - 1], t[i]])
    j = len(d) - 1 - int(np.argmax(above[::-1]))       # last index above
    t_dn = np.interp(thr, [d[j + 1], d[j]], [t[j + 1], t[j]]) if j < len(d) - 1 else np.inf
    return t_up, t_dn


def answer_from(o):
    t, d = o["t"], o["d"]
    t_up, t_dn = crossings(t, d)
    return {"max_depth_at_inlet_m": float(d.max()), "duration_depth_above_5cm_min": float((t_dn - t_up) / 60.0)}


if __name__ == "__main__":
    here = Path(__file__).parent
    o = build(here / "run")
    ans = answer_from(o)
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans, "inlet cell", o["kin"] + 1, "t of max", o["t"][np.argmax(o["d"])] / 60)
