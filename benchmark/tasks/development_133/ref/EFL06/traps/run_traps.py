"""EFL06 trap: layer left confined (icelltype=0) -> transmissivity fixed at K*(top-bot) = K*30 m."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = model.run(os.path.join(here, "ws_confined"), confined=True)
json.dump({"trap": "icelltype=0", "answer": res, "reference": ref}, open(os.path.join(here, "trap_confined.json"), "w"), indent=2)
print(res, ref)
