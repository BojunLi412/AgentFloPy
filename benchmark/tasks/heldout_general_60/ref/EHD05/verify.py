"""EHD05 verification: Terzaghi closed form (double drainage, c_v = Kv/(Ssv + theta*gammaw*beta)),
delay-cell / time-step refinement and coarsening."""
import json, os
import model as m
HERE = os.path.dirname(os.path.abspath(__file__))
out = {"reference_ndelay79_dt0.5d": m.run(os.path.join(m.WSROOT, "ws_v1")),
       "ndelay39_dt1d": m.run(os.path.join(m.WSROOT, "ws_v2"), ndelay=39, nstp=730),
       "ndelay19_dt10d": m.run(os.path.join(m.WSROOT, "ws_v3"), ndelay=19, nstp=73),
       "analytic_terzaghi": {t: m.analytic(t) for t in m.TOBS}}
out = {k: {str(t): float(v) for t, v in d.items()} for k, d in out.items()}
json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
