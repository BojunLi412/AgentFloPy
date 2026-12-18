"""EPT04 trap: US gpm / ft/d conversions."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE, GPM, FT
ref = json.load(open(os.path.join(HERE, "answer.json")))["capture_fraction"]
res = {}
for name, kw in {"gpm_as_imperial_gpm": dict(q_m3d=-82.5 * 0.00454609 * 1440),
                 "gpm_converted_as_L_per_min": dict(q_m3d=-82.5 * 1.44),
                 "K_ft_per_d_not_converted": dict(k=82.0)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "abs_shift": abs(a["capture_fraction"] - ref)}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(res)
