"""EFL02 trap: storativity S entered as specific storage (Ss = S instead of S/b)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = model.run(os.path.join(here, "ws_ss"), ss_trap=True)
json.dump({"trap": "Ss = S (storativity not divided by thickness)", "answer": res, "reference": ref},
          open(os.path.join(here, "trap_ss_equals_S.json"), "w"), indent=2)
print(res, ref)
