"""MSU01 verification: halved perturbation, grid x3 and time step x2 refinement, Newton formulation, mass balance.
Writes verify.json. Run on a compute node if the fine grid is too slow for the login node (about 2 minutes)."""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402

TOL = json.loads((HERE / "tol.json").read_text())


def rel(a, b):
    return {k: (a[k] - b[k]) / abs(b[k]) for k in b}


if __name__ == "__main__":
    out = {}
    t0 = time.time()
    ref = m.answer_from(m.sensitivities())
    out["reference"] = ref
    out["runtime_reference_s"] = round(time.time() - t0, 1)
    cases = {
        "halved_perturbation_0.5pct": dict(frac=0.005),
        "central_like_minus1pct": dict(frac=-0.01),
        "time_steps_x2": dict(nstp_mult=2),
        "newton": dict(newton=True),
        "grid_x3_time_x2": dict(refine=3, nstp_mult=2),
    }
    for name, kw in cases.items():
        t1 = time.time()
        a = m.answer_from(m.sensitivities(**kw))
        r = rel(a, ref)
        out[name] = {"answer": a, "rel_change": r, "change_over_tol": {k: abs(r[k]) / TOL[k][1] for k in r},
                     "seconds": round(time.time() - t1, 1)}
        print(name, {k: round(v, 3) for k, v in out[name]["change_over_tol"].items()}, flush=True)
    b = m.simulate(m.BASE)
    out["mass_balance"] = {"q_m3d": b["q"], "river_depletion_m3d": b["riv1"] - b["riv0"], "storage_release_m3d": b["sto_release"],
                           "sum_minus_q": b["riv1"] - b["riv0"] + b["sto_release"] - b["q"]}
    print(out["mass_balance"])
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
