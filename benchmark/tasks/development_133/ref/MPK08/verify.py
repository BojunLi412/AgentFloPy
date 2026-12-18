"""MPK08 verification: time-step halving (10 d -> 5 d) and advection-scheme sensitivity (TVD vs upstream)."""
import json, os
from model import run
here = os.path.dirname(os.path.abspath(__file__))
strip = lambda d: {k: v for k, v in d.items() if k != "_bud"}
out = {"reference_dt10": strip(run(os.path.join(here, "run"))),
       "dt5": strip(run(os.path.join(here, "verify_dt5"), dt=5.0)),
       "upstream_scheme": strip(run(os.path.join(here, "verify_upstream"), scheme="UPSTREAM"))}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(out)
