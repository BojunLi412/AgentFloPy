"""MFL05 verification: grid refinement + analytical (infinite-aquifer Thiem in transformed coordinates) drawdown difference."""
import json, os
import numpy as np
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"coarse(10 m, x1.15, 100 m)": model.run(os.path.join(here, "ws_v"), d0=10, fac=1.15, dmax=100),
       "fine(2.5 m, x1.04, 25 m)": model.run(os.path.join(here, "ws_v"), d0=2.5, fac=1.04, dmax=25)}
ref = json.load(open(os.path.join(here, "answer.json")))
an = model.analytic_infinite_ellipse()
c, rA = an["dd_A_m"]; _, rB = an["dd_B_m"]
out["sA-sB analytic (infinite, Thiem in transformed coords)"] = float(c * np.log(rB / rA))
out["sA-sB model"] = ref["dd_A_m"] - ref["dd_B_m"]
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
