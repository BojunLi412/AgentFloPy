"""XRD07: generate what is handed to the solver (inputs/XRD07/).

  model/                 calibrated steady-state flow model of the valley aquifer on a nested (quadtree) DISU grid
                         with ghost-node correction; metres and SECONDS; text input files only
  benzene_2026.csv       start plume: node,benzene_ug_L  (node numbers as in the MODFLOW files, i.e. from 1;
                         nodes not listed: 0)
  source_footprint.geojson   footprint of the residual source soil (x, y in model coordinates, metres)
  monitoring_wells.csv   name,x_m,y_m,layer

The start plume comes from a 15-year history run (leachate of 20,000 ug/L through the footprint), rounded to
0.1 ug/L.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
import site_model as S

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD07"
WELLS = {"MW-A": (1130.0, 810.0, 1), "MW-B": (1330.0, 810.0, 1), "MW-C": (1130.0, 810.0, 2)}

if __name__ == "__main__":
    INPUTS.mkdir(parents=True, exist_ok=True)
    out = INPUTS / "model"
    if out.exists():
        shutil.rmtree(out)
    sim, gp, geo = S.build_flow(out)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    for p in list(out.iterdir()):
        if p.suffix.lower() in (".hds", ".cbc", ".lst", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    # ---- history run
    ws = Path(tempfile.mkdtemp(prefix="xrd07h_", dir=S.tmp_base()))
    fp = S.footprint(geo)
    assert len(fp) == 6
    crch = np.zeros(geo["nodes"])
    crch[fp] = 20000.0
    sim, _, _ = S.build_flow(ws, gp=gp, periods=[(15 * S.YEAR_S, 180)], rch_conc={0: crch})
    S.add_transport(sim, gp, 0.0)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, (ws / "mfsim.lst").read_text()[-2000:]
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = np.round(u.get_data().ravel(), 1)
    u.close()
    hf = flopy.utils.HeadFile(str(ws / "valley.hds"))
    h = hf.get_data().ravel()
    hf.close()
    shutil.rmtree(ws, ignore_errors=True)
    c[c < 0.5] = 0.0
    with open(INPUTS / "benzene_2026.csv", "w") as f:
        f.write("node,benzene_ug_L\n")
        for n in np.nonzero(c)[0]:
            f.write(f"{n + 1},{c[n]:.1f}\n")
    b = S.SRC_BOX
    gj = {"type": "FeatureCollection", "features": [{
        "type": "Feature", "properties": {"name": "residual_source_soil", "layer": 1},
        "geometry": {"type": "Polygon", "coordinates": [[[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]], [b[0], b[1]]]]}}]}
    (INPUTS / "source_footprint.geojson").write_text(json.dumps(gj, indent=1))
    (INPUTS / "monitoring_wells.csv").write_text(
        "name,x_m,y_m,layer\n" + "".join(f"{k},{v[0]},{v[1]},{v[2]}\n" for k, v in WELLS.items()))
    print("files:", sorted(p.name for p in out.iterdir()), round(sum(p.stat().st_size for p in out.iterdir()) / 1e6, 2), "MB")
    print("nodes", geo["nodes"], "per layer", geo["npl"], "footprint nodes (1-based)", [int(n) + 1 for n in fp])
    print("plume: nodes listed", int((c > 0).sum()), "max L1", c[:geo["npl"]].max(), "max L2", c[geo["npl"]:].max())
    for thr in (1000, 100, 10, 1):
        s = np.where(c > thr)[0]
        print(f"  > {thr}: n={len(s)} x {geo['xc'][s].min():.0f}-{geo['xc'][s].max():.0f} y {geo['yc'][s].min():.0f}-{geo['yc'][s].max():.0f} widths {sorted(set(np.round(geo['w'][s])))}")
    for k, (x, y, lay) in WELLS.items():
        n = np.where((geo["lay"] == lay - 1) & (geo["xmin"] < x) & (x < geo["xmax"]) & (geo["ymin"] < y) & (y < geo["ymax"]))[0]
        print(k, "node", int(n[0]) + 1, "c0", c[n[0]], "head", round(float(h[n[0]]), 2))
    print("head at footprint", round(float(h[fp].mean()), 2), "min sat thickness L1", round(float((h[:geo['npl']] - 35.0).min()), 2))
