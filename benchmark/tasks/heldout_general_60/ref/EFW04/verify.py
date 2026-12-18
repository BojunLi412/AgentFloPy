"""EFW04 verification: de Glee closed form (K0) and grid refinement (core 1.25 m, growth 1.075; core 5 m)."""
import json
import model
out = {"reference": model.run("reference", 1, 2.5), "refined_f2": model.run("reference", 2, 2.5),
       "coarse_core5": model.run("reference", 1, 5.0), "de_glee": {k: float(v) for k, v in model.analytic().items()}}
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
