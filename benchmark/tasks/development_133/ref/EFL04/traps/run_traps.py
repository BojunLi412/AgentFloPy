"""EFL04 trap: fault conductivity entered as HYDCHR (not divided by fault width)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = model.run(os.path.join(here, "ws_hydchr"), hydchr_trap=True)
json.dump({"trap": "hydchr = Kf", "answer": res, "reference": ref}, open(os.path.join(here, "trap_hydchr_equals_K.json"), "w"), indent=2)
print(res, ref)
