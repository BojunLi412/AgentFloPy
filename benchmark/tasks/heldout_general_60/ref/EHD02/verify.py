"""EHD02 verification: third-type-inlet Ogata-Banks (van Genuchten & Alves) closed form + grid/time refinement."""
import json, os
import model as m
HERE = os.path.dirname(os.path.abspath(__file__))
out = {"reference_dx0.1_dt0.1_TVD": m.run(os.path.join(m.WSROOT, "ws_v1")),
       "refined_dx0.05_dt0.05_TVD": m.run(os.path.join(m.WSROOT, "ws_v2"), dx=0.05, dt=0.05),
       "coarser_dx0.25_dt0.25_TVD": m.run(os.path.join(m.WSROOT, "ws_v3"), dx=0.25, dt=0.25),
       "analytic_flux_inlet": {t: float(m.analytic(m.XOBS, t)) for t in m.TOBS},
       "analytic_dirichlet_inlet": {t: float(m.analytic(m.XOBS, t, inlet="dirichlet")) for t in m.TOBS}}
out = {k: {str(t): v for t, v in d.items()} for k, d in out.items()}
json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
