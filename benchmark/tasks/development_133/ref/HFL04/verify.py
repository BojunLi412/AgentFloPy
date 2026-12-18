"""HFL04 verification: grid and time-step refinement of the optimum, and a forward check."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
q = json.load(open(os.path.join(here, "answer.json")))["Q_max_L_per_s"]
out = {"dd at Q*": model.drawdown(os.path.join(here, "ws_v"), q),
       "dd at 0.97 Q*": model.drawdown(os.path.join(here, "ws_v"), 0.97 * q),
       "dd at 1.03 Q*": model.drawdown(os.path.join(here, "ws_v"), 1.03 * q),
       "Q* with 25 m cells": model.optimise(os.path.join(here, "ws_v"), d=25.0),
       "Q* with 100 m cells": model.optimise(os.path.join(here, "ws_v"), d=100.0),
       "Q* with 60 time steps": model.optimise(os.path.join(here, "ws_v"), nstp=60)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
