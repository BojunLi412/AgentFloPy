"""EHD03 verification: Bredehoeft-Papadopulos closed form, grid refinement, and transient approach to steady state."""
import json, os
import model as m
HERE = os.path.dirname(os.path.abspath(__file__))
out = {"reference_dz0.5_single_long_step": m.run(os.path.join(m.WSROOT, "ws_v1")),
       "refined_dz0.1": m.run(os.path.join(m.WSROOT, "ws_v2"), dz=0.1),
       "coarse_dz2": m.run(os.path.join(m.WSROOT, "ws_v3"), dz=2.0),
       "transient_50000yr_200steps": m.run(os.path.join(m.WSROOT, "ws_v4"), tsteady=50000 * 365.25, nstp=200),
       "analytic": {z: float(m.analytic(z)) for z in m.ZOBS},
       "no_flow_conductive_only": {z: float(m.analytic(z, qup_m_d=0.0 + 1e-12)) for z in m.ZOBS}}
out = {k: {str(z): v for z, v in d.items()} for k, d in out.items()}
json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
