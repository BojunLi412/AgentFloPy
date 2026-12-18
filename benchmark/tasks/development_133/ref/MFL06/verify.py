"""MFL06 verification: grid / time-step refinement and a mass-balance check of the delivered volume."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"coarse(10 m, x1.2, 10+10 steps)": model.run(os.path.join(here, "ws_v"), d0=10, fac=1.2, nstp=(10, 10)),
       "fine(2.5 m, x1.05, 60+60 steps)": model.run(os.path.join(here, "ws_v"), d0=2.5, fac=1.05, nstp=(60, 60))}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
