"""EFW03 verification: exact series-resistance solution (aquifer + fault + aquifer) for the prescribed grid."""
import json
import model
out = {"reference": model.run("reference"), "analytic": model.analytic()}
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
