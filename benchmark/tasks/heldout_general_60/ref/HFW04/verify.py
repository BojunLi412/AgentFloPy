"""HFW04 verification: time-step refinement (75, 300, 600 steps) and the bound depletion <= pumping rate."""
import json
import model
out = {"steps_300_reference": model.answer("reference", 300, 1.0075), "steps_600": model.answer("reference", 600, 1.00375),
       "steps_75": model.answer("reference", 75, 1.03), "outlet_depletion_150d_L_per_s": model.answer("outlet_gauge")["depletion_150d_L_per_s"],
       "pumping_L_per_s": 25.0}
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
