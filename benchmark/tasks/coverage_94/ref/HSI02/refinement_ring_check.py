"""HSI02, second review: refinement that keeps the fixed edge ring as the one outermost 250-ft cell (the same boundary
node as on the prescribed grid) and refines the interior and the layers; own reproduction of the reviewer's check, plus
the dispersion formulation XT3D_OFF.  Heavy (the last case runs 15 minutes): compute node,
    srun ... -c 8 python refinement_ring_check.py        -> refinement_ring_check.json
"""
import json
import shutil
from multiprocessing import Pool
from pathlib import Path

import model as m

HERE = Path(__file__).resolve().parent
W = HERE / "ring_work"
TOL = {"days_to_250_seasonal": 0.06, "cl_end_season2_mgL": 0.15}          # relative
inner = m.WIDTHS[1:-1]
w33 = [250.0]
for i, w in enumerate(inner):
    w33 += [5.0, 10.0, 5.0] if i == 7 else [w / 2, w / 2]                 # the 20-ft well cell stays centred
w33 += [250.0]
assert len(w33) == 33 and abs(sum(w33) - 1360.0) < 1e-9
CASES = {
    "ref_17x17x16_dt5": dict(),
    "17x17x32_dt2.5": dict(nlay=32, dt=2.5),
    "17x17x64_dt2.5": dict(nlay=64, dt=2.5),
    "ring250_33x33x32_dt2.5": dict(widths=w33, nlay=32, dt=2.5),
    "ring250_33x33x64_dt2.5": dict(widths=w33, nlay=64, dt=2.5),
    "xt3d_off": dict(xt3d_off=True),
}


def job(k):
    r = m.run(W / k, schedule="A", **CASES[k])
    out = {"case": k, "days_to_250_seasonal": r["t_exceed_d"], "cl_end_season2_mgL": r["season_end_mgL"][1],
           "season_end": r["season_end_mgL"], "sec": r["diag"]["mf6_seconds"]}
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    with Pool(6) as p:
        res = p.map(job, list(CASES), chunksize=1)
    ref = res[0]
    for r in res:
        r["shift_in_tol"] = {k: round((r[k] - ref[k]) / (TOL[k] * ref[k]), 3) for k in TOL}
    json.dump(res, open(HERE / "refinement_ring_check.json", "w"), indent=1)
    shutil.rmtree(W, ignore_errors=True)
