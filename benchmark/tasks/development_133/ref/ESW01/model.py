"""ESW01 reference: steady backwater profile in a wide channel, US customary units (feet, seconds).

CHF model (DISV1D, DFW, FLW, CHD).  Manning n is given in SI (s m^-1/3), so DFW needs
LENGTH_CONVERSION 3.28081 when the model length unit is feet.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_dfw, write_disv1d, write_ic, write_list_pkg, write_sim,
                  write_swf_nam, write_swf_oc)

L, W, S, N_MAN, Q = 60000.0, 200.0, 0.0004, 0.030, 3000.0   # ft, ft, -, s/m^(1/3), cfs
Z_UP, H_RES = 124.0, 112.0                                    # ft


def build(ws, ncell=300, length_conversion=3.28081):
    dx = L / ncell
    xc = (np.arange(ncell) + 0.5) * dx
    bot = Z_UP - S * xc
    verts = [(i * dx, 0.0) for i in range(ncell + 1)]
    cells = [(0.5, [i + 1, i + 2]) for i in range(ncell)]
    write_sim(ws, [("CHF6", "chf.nam", "chf")], solutions=[("sim.ims", ["chf"])],
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-8, rclose=1e-6, outer_maximum=500)})
    write_swf_nam(ws, "chf", [("DISV1D6", "chf.disv1d", "disv1d"), ("DFW6", "chf.dfw", "dfw"),
                              ("IC6", "chf.ic", "ic"), ("OC6", "chf.oc", "oc"), ("FLW6", "chf.flw", "flw"),
                              ("CHD6", "chf.chd", "chd")], newton=True)
    write_disv1d(ws, "chf.disv1d", verts, cells, W, bot, length_units="FEET")
    write_dfw(ws, "chf.dfw", N_MAN, length_conversion=length_conversion)
    write_ic(ws, "chf.ic", np.maximum(bot + 5.0, H_RES))
    write_swf_oc(ws, "chf.oc", "chf")
    write_list_pkg(ws, "chf.flw", {1: [f"1 {Q}"]})
    write_list_pkg(ws, "chf.chd", {1: [f"{ncell} {H_RES}"]})
    run(ws)
    _, v = read_dv(Path(ws) / "chf.stg")
    stage = v[-1][2]
    return xc, bot, stage


def answer_from(xc, bot, stage):
    x10k = L - 10000.0
    return {"depth_upstream_ft": float(stage[0] - bot[0]),
            "depth_10000ft_upstream_of_dam_ft": float(np.interp(x10k, xc, stage) - (Z_UP - S * x10k))}


if __name__ == "__main__":
    here = Path(__file__).parent
    ans = answer_from(*build(here / "run"))
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)
