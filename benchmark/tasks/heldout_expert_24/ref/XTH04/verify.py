"""XTH04 verification: time-step and grid refinement, advection-scheme check (TVD with relaxed closure, upstream),
an energy balance of the stored heat, and the ATV value used for vertical flow.  Writes verification.json."""
from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

RUNS = {"base": {}, "nstp12": {"nstp": 12}, "refine2": {"refine": 2}, "tvd_dv0.05": {"scheme": "tvd", "dvclose": 0.05},
        "upstream": {"scheme": "upstream"}}


def one(name):
    try:
        r = M.build_run(HERE / "ws_verify" / name, RUNS[name])
    except RuntimeError as e:                      # classic TVD: expected convergence failure
        return name, {"failed": str(e)[:200]}
    return name, {k: r[k] for k in M.KEYS}


def main():
    with ProcessPoolExecutor(max_workers=5) as ex:
        res = dict(ex.map(one, list(RUNS)))
    base = res["base"]
    out = {"base": base}
    for nm in RUNS:
        if nm != "base" and "failed" not in res[nm]:
            out[nm] = res[nm] | {"_change": {k: res[nm][k] - base[k] for k in M.KEYS}}
            print(nm, {k: round(out[nm]["_change"][k], 4) for k in M.KEYS}, flush=True)
        elif nm != "base":
            out[nm] = res[nm]
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    # then: python verify_post.py (adds the energy balance from ws_verify/base)


if __name__ == "__main__":
    main()
