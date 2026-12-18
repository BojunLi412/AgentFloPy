import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {"analytic": {"rise_2d_m": float(model.analytic(2.0)), "rise_8d_m": float(model.analytic(8.0))},
       "coarse(dx=10,nstp=40/60)": model.run(os.path.join(here, "ws_v"), dx=10.0, nstp=(40, 60)),
       "fine(dx=2.5,nstp=200/400)": model.run(os.path.join(here, "ws_v"), dx=2.5, nstp=(200, 400))}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)
