"""XRD07: checks of the handed-over flow model itself (added to verify.json under "flow_model"):
ghost-node data, effect of the ghost nodes, comparison with a uniform 20 m grid of the same aquifer."""
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
from scipy.spatial import cKDTree
import site_model as S

HERE = Path(__file__).resolve().parent


def run(gnc, gp=None):
    ws = Path(tempfile.mkdtemp(prefix="xrd07flow_", dir=S.tmp_base()))
    sim, g, geo = S.build_flow(ws, gp=gp, gnc=gnc)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hf = flopy.utils.HeadFile(str(ws / "valley.hds"))
    h = hf.get_data().ravel()
    hf.close()
    cb = flopy.utils.CellBudgetFile(str(ws / "valley.cbc"), precision="double")
    riv = float(cb.get_data(text="RIV")[0]["q"].sum())
    chd = float(cb.get_data(text="CHD")[0]["q"].sum())
    cb.close()
    lst = (ws / "valley.lst").read_text()
    disc = float(lst[lst.rfind("PERCENT DISCREPANCY"):].split("=")[1].split()[0])
    shutil.rmtree(ws, ignore_errors=True)
    return h, geo, riv, chd, disc, g


if __name__ == "__main__":
    h1, geo, r1, c1, d1, gp = run(True)
    h0, _, r0, c0, d0, _ = run(False)
    gd = S.gnc_data(gp, geo)
    hu, geu, ru, cu, du, _ = run(False, S.grid(uniform=2))
    sel = np.where((geo["w"] < 21) & (geo["lay"] == 0))[0]
    selu = np.where(geu["lay"] == 0)[0]
    d, idx = cKDTree(np.c_[geu["xc"][selu], geu["yc"][selu]]).query(np.c_[geo["xc"][sel], geo["yc"][sel]])
    out = {
        "nodes": int(geo["nodes"]), "cells_by_size_m": {str(int(k)): int(v) for k, v in zip(*np.unique(np.round(geo["w"]), return_counts=True))},
        "ghost_nodes": len(gd), "alpha_values": sorted({round(float(g[3]), 4) for g in gd}),
        "with_gnc": {"river_m3_s": r1, "chd_m3_s": c1, "recharge_m3_s": S.RCH * S.LX * S.LY, "budget_discrepancy_pct": d1,
                     "head_min_max_m": [float(h1.min()), float(h1.max())]},
        "without_gnc": {"river_m3_s": r0, "max_head_change_m": float(np.abs(h1 - h0).max())},
        "uniform_20m_grid": {"nodes": int(geu["nodes"]), "river_m3_s": ru,
                             "head_difference_in_fine_box_layer1_rms_m": float(np.sqrt(np.mean((h1[sel] - hu[selu][idx]) ** 2))),
                             "head_difference_in_fine_box_layer1_max_m": float(np.abs(h1[sel] - hu[selu][idx]).max()),
                             "note": "the difference comes from the 80 m and 40 m cells outside the depot area "
                                     "(K sampled at their centres, river cells 80 m long), not from the ghost nodes"},
    }
    p = HERE / "verify.json"
    v = json.loads(p.read_text()) if p.exists() else {}
    v["flow_model"] = out
    p.write_text(json.dumps(v, indent=1))
    print(json.dumps(out, indent=1))
