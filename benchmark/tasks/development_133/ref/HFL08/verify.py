"""HFL08 verification: Voronoi grid and time-step refinement."""
import json, os, warnings
warnings.filterwarnings("ignore")
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for lab, kw in (("coarse grid 6000/250 m2, 73 steps", dict(maxarea=6000, maxfine=250, nstp=73)),
                ("reference grid, 730 steps", dict(nstp=730)),
                ("reference grid, 73 steps (5 d)", dict(nstp=73)),
                ("fine grid 1500/50 m2, 365 steps", dict(maxarea=1500, maxfine=50)),
                ("fine grid 1500/50 m2, 730 steps", dict(maxarea=1500, maxfine=50, nstp=730))):
    r = model.run(os.path.join(here, "ws_v"), **kw)
    out[lab] = {k: r[k] for k in ("t40_days", "depletion_fraction_180d", "_ncpl", "_nriv")}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
