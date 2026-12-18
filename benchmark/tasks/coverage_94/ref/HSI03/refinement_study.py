"""HSI03, second review: refinement runs (stage-1 toe; pumped TDS and toe at 125, 130, 135, 150 m3/d per km) and XT3D off.
Run on a compute node with 8 cores (about 40 minutes); writes refinement_study.json."""
import json, sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from multiprocessing import Pool
from pathlib import Path
import model as m
W = Path(__file__).resolve().parent / "_refine_tmp"
CASES = {
    "ref_100x20": dict(),
    "100x40": dict(nlay=40),
    "100x60": dict(nlay=60),
    "100x80": dict(nlay=80),
    "200x20": dict(dx=5.0),
    "200x60_dt24": dict(dx=5.0, nlay=60, nstp_per_year=24),
    "xt3d_off": dict(xt3d_off=True),
    "100x60_xt3d_off": dict(nlay=60, xt3d_off=True),
}
def job(k):
    opt = CASES[k]
    s1, c1 = m.run(W / k / "s1", m.T1, **opt)
    r = {"case": k, "toe_stage1": s1["toe_m"], "sec_stage1": s1["mf6_seconds"]}
    for q in (125.0, 130.0, 135.0, 150.0):
        rr, _ = m.run(W / k / "s2", m.T2, c0=c1, q_km=q, **opt)
        r[f"q{int(q)}"] = {"tds_max": rr["cw_max"], "toe": rr["toe_m"]}
    print(json.dumps(r), flush=True)
    return r
if __name__ == "__main__":
    names = sys.argv[1:] or list(CASES)
    with Pool(8) as p:
        res = p.map(job, names, chunksize=1)
    json.dump(res, open(W.parent / "refinement_study.json", "w"), indent=1)
    __import__("shutil").rmtree(W, ignore_errors=True)
