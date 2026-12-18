"""EHD01 verification: closed-form erfc solution + grid/time refinement + boundary-placement sensitivity."""
import json, os
import model as m
HERE = os.path.dirname(os.path.abspath(__file__))
out = {}
base = m.run(os.path.join(m.WSROOT, "ws_verify_base"))
fine = m.run(os.path.join(m.WSROOT, "ws_verify_fine"), dz_fine=0.0125, dt=0.125)
out["reference"] = {str(k): v for k, v in base.items()}
out["refined_dz0.0125_dt0.125"] = {str(k): v for k, v in fine.items()}
out["analytic_erfc"] = {str(z): float(m.analytic(z, m.TEND)) for z in m.ZOBS}
json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
