"""EFL03 trap: rotated anisotropy without the XT3D option."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = model.run(os.path.join(here, "ws_noxt3d"), xt3d=False)
json.dump({"trap": "no XT3D", "answer": res, "reference": ref}, open(os.path.join(here, "trap_no_xt3d.json"), "w"), indent=2)
print(res, ref)
