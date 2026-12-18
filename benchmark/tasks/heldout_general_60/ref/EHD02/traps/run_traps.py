"""EHD02 trap: the stated DRY BULK density (1.70 g/cm3) entered as the EST grain density (density_solid)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as m
r = m.run(os.path.join(m.WSROOT, "trap1_bulk_density_as_grain_density"), rhos=1700.0)
res = {"trap1_bulk_density_as_grain_density": {str(k): v for k, v in r.items()}}
json.dump(res, open(os.path.join(HERE, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
