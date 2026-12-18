"""XTH03 trap T2 via the offline (executable) coupling: the libmf6 API run of this variant segfaults in 6.8.1 at
stress period 136 (plume without decay reaching the east CHD), so the trap is evaluated with offline_chain.py,
which gives keys identical to the API coupling for the reference (see verification.json, "offline"). Without decay the
classic-TVD outer iterations of VC enter a limit cycle next to PW-4 late in the run (convergence failure), so this
trap run uses UTVD (scheme sensitivity of the reference keys is ~1%, far below the trap shift)."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import offline_chain as O  # noqa: E402
import model as M  # noqa: E402

r = O.build_run(HERE / "ws" / "T2_offline", {"no_decay_kw": "all", "scheme": "utvd"})
vc = np.array(r["_pw4"]["VC"])
yr = M.T0 + np.arange(1, len(vc) + 1) * (M.YEAR / 4.0) / M.YEAR
out = {"vc_pw4_2030_ug_per_L": float(vc[-1]), "cdce_pw4_2030_ug_per_L": float(r["_pw4"]["DCE"][-1]),
       "vc_pw4_peak_ug_per_L": float(vc.max())}
i = int(np.where(vc > M.VC_LEVEL)[0][0])
out["year_vc_pw4_first_exceeds_10_ug_per_L"] = float(yr[i - 1] + (M.VC_LEVEL - vc[i - 1]) / (vc[i] - vc[i - 1]) * (yr[i] - yr[i - 1]))
(HERE / "ws" / "T2_decay_keyword_missing.result.json").write_text(json.dumps(out))
print(out)
