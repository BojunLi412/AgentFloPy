"""EFL02 verification: Theis solution and grid/time refinement."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"theis": {"s_obs_1d_m": float(model.theis(1.0)), "s_obs_10d_m": float(model.theis(10.0))},
       "coarse(d0=4,fac=1.2,nstp=20/40)": model.run(os.path.join(here, "ws_v"), d0=4.0, fac=1.2, nstp=(20, 40)),
       "fine(d0=1,fac=1.06,nstp=120/240)": model.run(os.path.join(here, "ws_v"), d0=1.0, fac=1.06, nstp=(120, 240))}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(out)
