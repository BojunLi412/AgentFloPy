"""EHD04 trap: preconsolidation offset (13 psi = 30 ft of water) entered with the wrong sign for the
head-based formulation (+30 => treated as normally consolidated), or left in psi (-13)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as m
res = {"trap1a_pcs0_positive_sign": m.run(os.path.join(m.WSROOT, "trap1a_pcs0_positive_sign"), pcs0=+m.PCS_FT),
       "trap1b_pcs0_left_in_psi": m.run(os.path.join(m.WSROOT, "trap1b_pcs0_left_in_psi"), pcs0=-13.0)}
json.dump(res, open(os.path.join(HERE, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
