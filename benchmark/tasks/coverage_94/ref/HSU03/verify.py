"""HSU03 verification. Usage: python verify.py [halved] [dt] [grid] [variants] [balance]
Results are merged into verify.json."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402

TOL = json.loads((HERE / "tol.json").read_text())
OUTF = HERE / "verify.json"


def save(key, val):
    out = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    out[key] = val
    OUTF.write_text(json.dumps(out, indent=1))


def over_tol(a):
    ref = json.loads((HERE / "answer.json").read_text())
    return {k: abs(a[k] - ref[k]) / (TOL[k][1] * abs(ref[k])) for k in ref}


def case(name, **kw):
    fac = kw.pop("factor", 1.02)
    a = m.answer_from(m.sensitivities(fac, **kw))
    save(name, {"answer": a, "change_over_tol": over_tol(a)})
    print(name, {k: round(v, 3) for k, v in over_tol(a).items()}, flush=True)


if __name__ == "__main__":
    what = sys.argv[1:] or ["halved", "dt", "variants", "balance"]
    if "halved" in what:
        case("halved_perturbation_factor_1.01", factor=1.01)
        case("minus_2pct", factor=1 / 1.02)
    if "dt" in what:
        case("time_step_halved", dt_div=2)
    if "variants" in what:
        case("dsp_xt3d_off", xt3d_off=True)
    if "grid" in what:
        case("grid_x2_time_step_halved", refine=2, dt_div=2)      # 2.5 m x 0.5 m cells
    if "balance" in what:
        # mass balance of chloride above background in the base run, from the transport budget file
        import tempfile
        import flopy
        w = tempfile.mkdtemp(prefix="hsu03b_")
        r = m.simulate(m.BASE, keep=w)
        lst = flopy.utils.Mf6ListBudget(w + "/gwt.lst", budgetkey="MASS BUDGET FOR ENTIRE MODEL")
        inc = lst.get_cumulative()[-1]
        names = lst.get_cumulative().dtype.names
        bud = {n: float(inc[n]) for n in names if n not in ("totim", "time_step", "stress_period")}
        save("gwt_cumulative_budget_base_run", bud)
        print(bud)
        import shutil
        shutil.rmtree(w, ignore_errors=True)
