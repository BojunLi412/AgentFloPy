"""MFL08 verification: alternative window representations and Voronoi grid refinement."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for lab, kw in (("window as active layer-2 cells with upper-sand K", dict(window="fill_upper")),
                ("window as active layer-2 cells with lower-sand K", dict(window="fill_lower")),
                ("finer grid (2500/150 m2)", dict(maxarea=2500, maxfine=150)),
                ("coarser grid (10000/600 m2)", dict(maxarea=10000, maxfine=600))):
    r = model.run(os.path.join(here, "ws_v"), **kw)
    out[lab] = {k: r[k] for k in ("dd_wetland_m", "window_down_flow_m3_per_d", "_ncpl")}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
