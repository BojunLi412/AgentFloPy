import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model  # noqa: E402

TMP = HERE / "_tmp"


def save(res):
    shutil.rmtree(TMP, ignore_errors=True)
    (HERE / "verify.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


# SST22 verification: Ogata-Banks solution with retardation (constant concentration at x = 0, the centre of the
# source cell); grid and time-step refinement; the TVD scheme instead of upstream weighting; default solver.
from scipy.special import erfc

ref = json.loads((HERE / "answer.json").read_text())
key = "conc_200m_mg_per_L"
v, alpha, R, x, t, c0 = 0.15 / 0.3, 5.0, 1.0 + 1500.0 * 2.0e-4 / 0.3, 200.0, 800.0, 100.0
D = alpha * v


def ogata(R):
    vr, Dr = v / R, D / R
    return float(c0 * 0.5 * (erfc((x - vr * t) / (2 * np.sqrt(Dr * t)))
                             + np.exp(v * x / D) * erfc((x + vr * t) / (2 * np.sqrt(Dr * t)))))


an = ogata(R)
runs = {"grid_x3_300_steps": model.build_run(TMP / "a", k=3, nstp=300)[key],
        "400_steps": model.build_run(TMP / "b", nstp=400)[key],
        "50_steps": model.build_run(TMP / "c", nstp=50)[key],
        "tvd_scheme": model.build_run(TMP / "d", scheme="tvd")[key],
        "default_closure_bicgstab": model.build_run(TMP / "e", tight=False)[key]}
res = {"reference": ref, "retardation_factor": R, "ogata_banks_mg_per_L": an,
       "rel_diff_ogata_banks": abs(ref[key] / an - 1),
       "variants_mg_per_L": {k: float(v_) for k, v_ in runs.items()},
       "rel_diff_variants": {k: abs(v_ / ref[key] - 1) for k, v_ in runs.items()},
       "ogata_banks_without_retardation_mg_per_L": ogata(1.0)}
save(res)
