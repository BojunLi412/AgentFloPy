"""XSU06 verification. Usage: python verify.py [dt] [closure] [monotone] [balance]
The grid is that of the delivered model, so refinement is in time only. Results are merged into verify.json."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402
from common import over_tol, save  # noqa: E402


def stats(**kw):
    a = m.statistics(m.run_ensemble(m.Q_PLAN_LS, **kw))
    p0 = m.statistics(m.run_ensemble(0.0, **kw))["prob_below_min"]
    a["max_wellfield_rate_Ls"] = None if p0 > m.P_TARGET else -1.0
    return a, p0


if __name__ == "__main__":
    what = sys.argv[1:] or ["dt", "closure", "monotone", "balance"]
    if "dt" in what:
        a, p0 = stats(nstp_mult=2)
        save("time_step_halved", {"answer": a, "prob_below_min_without_wellfield": p0, "change_over_tol": over_tol(a)})
        print("dt/2", over_tol(a), p0, flush=True)
    if "closure" in what:
        a, p0 = stats(closure="file")
        save("closure_of_the_delivered_model", {"answer": a, "prob_below_min_without_wellfield": p0, "change_over_tol": over_tol(a)})
        print("delivered closure", over_tol(a), p0, flush=True)
    if "monotone" in what:
        rows, prev = [], None
        for q in (0.0, 15.0, 30.0, 45.0):
            g = np.array([r["gauge"] for r in m.run_ensemble(q)])
            rows.append({"wellfield_Ls": q, "prob_below_min": float((g < m.Q_MIN_LS).sum() / len(g)),
                         "gauge_mean_Ls": float(g.mean()),
                         "all_sets_lower_than_at_previous_rate": bool(prev is None or (g < prev).all())})
            prev = g
            print(rows[-1], flush=True)
        save("infeasibility_proof_monotone_response", rows)
    if "balance" in what:
        import flopy
        import tempfile
        rows = []
        sets = m.read_sets()
        for i in (0, 9, 19, 29):
            tot = {}
            for q in (m.Q_PLAN_LS, 0.0):
                w = tempfile.mkdtemp(prefix="xsu06b_")
                r = m.simulate(sets[i], q, keep=w)
                cb = flopy.utils.CellBudgetFile(w + "/alder.cbc")
                last = cb.get_kstpkper()[-1]
                t = {}
                for name in ("SFR", "GHB", "STO-SS", "STO-SY", "WEL", "RCHA"):
                    t[name] = float(sum(np.asarray(a["q"] if a.dtype.names else a).sum() for a in cb.get_data(text=name, kstpkper=last)))
                tot[q] = t
                cb.close()
                import shutil
                shutil.rmtree(w, ignore_errors=True)
            d = {k: tot[m.Q_PLAN_LS][k] - tot[0.0][k] for k in tot[0.0]}
            rows.append({"set": i + 1, "wellfield_m3d": -d["WEL"], "from_stream_m3d": d["SFR"], "from_lake_m3d": d["GHB"],
                         "from_storage_m3d": d["STO-SS"] + d["STO-SY"], "recharge_change_m3d": d["RCHA"],
                         "residual_m3d": d["WEL"] + d["SFR"] + d["GHB"] + d["STO-SS"] + d["STO-SY"] + d["RCHA"]})
            print(rows[-1], flush=True)
        save("sources_of_wellfield_water_at_end_of_drought", rows)
