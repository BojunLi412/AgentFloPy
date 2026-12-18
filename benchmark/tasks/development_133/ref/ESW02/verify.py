"""ESW02 verification: grid / time-step refinement and the kinematic-wave closed form
q(t) = (S^0.5/n) (i t)^(5/3) for t < te, te = (n L / (S^0.5 i^(2/3)))^0.6."""
import json
from pathlib import Path
from model import L, N_MAN, RAIN, S, answer_from, build
here = Path(__file__).parent
res = {"ref_dx1_dt2": json.loads((here / "answer.json").read_text())}
res["dx0.5_dt1"] = answer_from(*build(here / "verify_fine", dx=0.5, dt=1.0))
res["dx1_dt1"] = answer_from(*build(here / "verify_dt1", dx=1.0, dt=1.0))
te = (N_MAN * L / (S ** 0.5 * RAIN ** (2 / 3))) ** 0.6
res["kinematic_q5min_L_per_s_per_m"] = S ** 0.5 / N_MAN * (RAIN * 300.0) ** (5 / 3) * 1000
res["kinematic_te_min"] = te / 60
res["kinematic_t90_min"] = 0.9 ** 0.6 * te / 60
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
