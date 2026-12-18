"""EHD03 trap: thermal conductivities entered in W/m/K while the model time unit is days (flux in m/d)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as m
r = m.run(os.path.join(m.WSROOT, "trap1_conductivity_W_with_days"), kunit=1.0)
res = {"trap1_conductivity_W_with_days": {str(k): v for k, v in r.items()}}
json.dump(res, open(os.path.join(HERE, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
