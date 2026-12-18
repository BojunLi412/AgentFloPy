"""EFW05 verification: kinematic-wave closed form (Brooks-Corey) and 4x finer time steps."""
import json
import model
out = {"reference": model.run("reference", 1), "steps_x4": model.run("reference", 4),
       "kinematic_wave": {k: float(v) for k, v in model.analytic().items()}}
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
