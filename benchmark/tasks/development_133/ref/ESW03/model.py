"""ESW03 reference: drawdown (M2) profile to a free overfall, CHF with a critical-depth boundary (CDB).
Meters and seconds (CDB/ZDG in the develop build ignore DFW unit conversions)."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_dfw, write_disv1d, write_ic, write_list_pkg, write_sim,
                  write_swf_nam, write_swf_oc)

L, W, S, N_MAN, Q, Z_UP = 3000.0, 25.0, 0.0005, 0.030, 40.0, 50.0


def build(ws, dx=50.0, outlet="CDB"):
    n = int(round(L / dx))
    xc = (np.arange(n) + 0.5) * dx
    bot = Z_UP - S * xc
    verts = [(i * dx, 0.0) for i in range(n + 1)]
    cells = [(0.5, [i + 1, i + 2]) for i in range(n)]
    write_sim(ws, [("CHF6", "chf.nam", "chf")], solutions=[("sim.ims", ["chf"])],
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-9, rclose=1e-8, outer_maximum=500)})
    write_swf_nam(ws, "chf", [("DISV1D6", "chf.disv1d", "disv1d"), ("DFW6", "chf.dfw", "dfw"),
                              ("IC6", "chf.ic", "ic"), ("OC6", "chf.oc", "oc"), ("FLW6", "chf.flw", "flw"),
                              (f"{outlet}6", f"chf.{outlet.lower()}", outlet.lower())], newton=True)
    write_disv1d(ws, "chf.disv1d", verts, cells, W, bot)
    write_dfw(ws, "chf.dfw", N_MAN)
    write_ic(ws, "chf.ic", bot + 1.5)
    write_swf_oc(ws, "chf.oc", "chf")
    write_list_pkg(ws, "chf.flw", {1: [f"1 {Q}"]})
    if outlet == "CDB":
        write_list_pkg(ws, "chf.cdb", {1: [f"{n} 0 {W}"]})
    else:
        write_list_pkg(ws, "chf.zdg", {1: [f"{n} 0 {W} {S} {N_MAN}"]})
    run(ws)
    _, v = read_dv(Path(ws) / "chf.stg")
    return xc, bot, v[-1][2]


def answer_from(xc, bot, stage):
    d = stage - bot
    return {"depth_outfall_cell_m": float(d[-1]),
            "depth_at_x2525m_m": float(np.interp(2525.0, xc, d))}


if __name__ == "__main__":
    here = Path(__file__).parent
    ans = answer_from(*build(here / "run"))
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)
