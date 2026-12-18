"""EPK05 verification: image-well closed form, grid/domain refinement, unit trap."""
import json, os, math
from model import run, K, TOP, BOT, H0, D, RW, FWELEV, FWCOND
d = os.path.dirname(os.path.abspath(__file__))
T = K * (TOP - BOT)
a = math.log(2 * D / RW) / (2 * math.pi * T)
Q = (H0 - FWELEV) / (a + 1 / FWCOND)
out = {"analytical_image_well": {"flow_rate_L_per_s": Q / 86.4, "well_water_level_m": FWELEV + Q / FWCOND}}
for tag, kw in {"dx20": dict(dx=20.0), "dx10": dict(dx=10.0), "dx5": dict(dx=5.0), "dx10_far12km": dict(dx=10.0, far=12000.0)}.items():
    out[tag] = run(os.path.join(d, "verify", tag), **kw)
out["trap_fwcond_as_m2d"] = run(os.path.join(d, "verify", "trap_units"), trap="fwcond_units")
json.dump(out, open(os.path.join(d, "verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
