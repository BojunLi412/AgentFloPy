"""XSI05, second review: the two readings of the channel conductance in the first wording of the request.
Reading 1 (reference, now the only one the text allows): 0.2 x plan area for each of the four layer cells of a channel
cell.  Reading 2: 0.2 x plan area per channel cell in total, shared by its four layers (0.05 x area per layer cell).
Runs the 20-year stage and two channel stages (about 2 minutes):   python channel_conductance_readings_check.py
"""
import json
import shutil
from pathlib import Path

import model as m

HERE = Path(__file__).resolve().parent
W = HERE / "readings_work"
sim0 = m.load(m.INPUTS / "model")
mg, zc, gal = m.grid_info(sim0)
i2 = mg.intersect(*m.MW2)
c_today, d0 = m.stage_today(W / "today")
out = {"lens_depth_mw2_today_m": m.lens_depth(c_today, zc, i2)}
for name, cond in (("reading1_0.2_per_layer_cell", 0.2), ("reading2_0.2_per_column_split_over_4_layers", 0.05)):
    m.CH_COND_PER_M2 = cond
    c, d = m.stage_channel(W / "ch", c_today)
    out[name] = out["lens_depth_mw2_today_m"] - m.lens_depth(c, zc, i2)
ref = json.load(open(HERE / "answer.json"))["lens_thinning_mw2_channel_m"]
out["reading2_shift_in_tol (rel 0.10)"] = (out["reading2_0.2_per_column_split_over_4_layers"] - ref) / (0.10 * ref)
print(json.dumps(out, indent=1))
json.dump(out, open(HERE / "channel_conductance_readings_check.json", "w"), indent=1)
shutil.rmtree(W, ignore_errors=True)
