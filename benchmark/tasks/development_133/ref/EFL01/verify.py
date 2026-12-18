"""EFL01 verification: analytical Dupuit solution + grid refinement."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"analytic": model.analytic()}
for dx in (10.0, 5.0, 2.0, 1.0, 0.5):
    out[f"dx={dx}"] = model.run(os.path.join(here, "ws_verify"), dx=dx)
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
