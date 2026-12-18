import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"analytic": {"h_center_m": model.analytic(0.0), "h_r600_m": model.analytic(600.0)}}
for ma, ns in ((1600.0, 64), (400.0, 128), (100.0, 256)):
    out[f"maxarea={ma},nseg={ns}"] = model.run(os.path.join(here, "ws_v"), maxarea=ma, nseg=ns)
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
