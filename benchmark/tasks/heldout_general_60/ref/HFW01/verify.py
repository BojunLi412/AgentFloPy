"""HFW01 verification: 2x finer time steps, solver-preset independence (MODERATE / SIMPLE / COMPLEX without
backtracking), and the event water balance (storm rejected infiltration + lake rain vs weir outflow)."""
import json
import os
import model
out = {"reference": model.run("reference", 1), "steps_x2": model.run("reference", 2)}
for ims in ("simple", "complex"):
    os.environ["HFW01_IMS"] = ims
    out[f"ims_{ims}"] = model.run("reference", 1)
os.environ["HFW01_IMS"] = "moderate"
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
