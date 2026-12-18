"""MFL02 verification: Voronoi grid refinement (background / refined max triangle area, m2)."""
import json, os, warnings
warnings.filterwarnings("ignore")
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for ma, mf in ((4000, 300), (2000, 150), (1000, 80), (600, 40), (300, 20)):
    out[f"maxarea={ma},fine={mf}"] = model.run(os.path.join(here, "ws_v"), maxarea=ma, maxarea_fine=mf)
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
