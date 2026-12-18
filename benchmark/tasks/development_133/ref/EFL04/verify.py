import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"analytic": model.analytic(), "nrow=10 (2-D grid)": model.run(os.path.join(here, "ws_v"), nrow=10)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
