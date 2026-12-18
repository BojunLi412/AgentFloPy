"""HHT06 verification: time-step doubling (600 steps), the analytical 1-D layered geotherm used directly as the
initial state instead of the 1e5-d spin-up (checks that the spin-up reproduces the undisturbed state), the
geotherm values themselves, and the basal-flux sensitivity (mW vs W). The 10-m grid is prescribed in the text
(the BHE-cell temperature is grid dependent by construction, as for any line source in a finite cell)."""
import json, os
from model import *
out = {"geotherm_layer_centres_C": geotherm_linear().tolist()}
for k, kw in {"ref": {}, "nstp600": dict(nstp=600), "ic_analytical_geotherm": dict(ic="linear")}.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
    print(k, out[k], flush=True)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
