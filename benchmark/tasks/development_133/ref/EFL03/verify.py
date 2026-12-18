import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"analytic": model.analytic(), "n=21": model.run(os.path.join(here, "ws_v"), n=21),
       "n=81": model.run(os.path.join(here, "ws_v"), n=81)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
