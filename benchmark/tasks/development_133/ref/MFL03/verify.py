"""MFL03 verification: grid/time refinement and river-column width sensitivity."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"coarse(dmin=5,fac=1.3,nstp=15)": model.run(os.path.join(here, "ws_v"), dmin=5, fac=1.3, nstp=15),
       "fine(dmin=1,fac=1.08,nstp=80)": model.run(os.path.join(here, "ws_v"), dmin=1, fac=1.08, nstp=80),
       "river CHD column 50 m wide (centre 25 m)": model.run(os.path.join(here, "ws_v"), wchd=50.0)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
