"""MSU01 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402

TOL = json.loads((HERE.parent / "tol.json").read_text())
REF = json.loads((HERE.parent / "answer.json").read_text())


def record(name, ttype, what, ans):
    shift = {k: abs(ans[k] - REF[k]) / (TOL[k][1] * abs(REF[k])) for k in REF}
    out = {"trap": what, "trap_type": ttype, "answer": ans, "reference": REF, "shift_over_tol": shift,
           "moves_a_key_beyond_tol": max(shift.values()) > 1.0}
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: round(v, 2) for k, v in shift.items()}, "OK" if out["moves_a_key_beyond_tol"] else "** NOT A TRAP **", flush=True)


def sens_own_vs_base_steady(frac=0.01):
    """Drawdown / depletion of every perturbed run measured against the pre-pumping state of the BASE run."""
    base = m.simulate(m.BASE)
    res = {"base": base}
    for p in m.PARS:
        par = dict(m.BASE); par[p] *= 1 + frac
        r = m.simulate(par)
        dd = base["h0_ow"] - r["h1_ow"]
        depl = (r["riv1"] - base["riv0"]) / 86.4
        res[p] = dict(dd=(dd - base["drawdown"]) / frac, depl=(depl - base["depletion"]) / frac)
    return m.answer_from(res)


if __name__ == "__main__":
    # 1 unit conversion: 35 L/s entered as 35 * 3.6 = 126 m3/h and used as m3/d ... or the m/s values not converted.
    record("01_unit_conversion_rate", "unit_conversion",
           "pumping rate 35 L/s converted with 3.6 (m3/h) instead of 86.4 (m3/d)",
           m.answer_from(m.sensitivities(q_m3d=35.0 * 3.6)))
    par = dict(m.BASE); par["kv_aquitard"] = 2.0e-8 * 3600.0
    m_base = dict(m.BASE)
    m.BASE.update(par)
    record("01b_unit_conversion_kv", "unit_conversion",
           "aquitard Kv 2e-8 m/s converted to m/h (x3600) instead of m/d (x86400)", m.answer_from(m.sensitivities()))
    m.BASE.update(m_base)
    # 2 mf6_behavior: STO ICONVERT left at its default 0 -> SY silently unused in the unconfined sand
    record("02_mf6_behavior_iconvert", "mf6_behavior",
           "STO ICONVERT left at the default 0 for layer 1 (NPF icelltype=1 set): specific yield is silently ignored",
           m.answer_from(m.sensitivities(iconvert_top=0)))
    # 3 solver_convergence: the 1 % forward differences need a tight flow solution. With the MF6 default closure the
    #   sensitivities carry noise that depends on the starting head (second review); a 1e-4 m closure is far off too.
    runs = {}
    for strt in (56.0, 58.3, 60.0, 65.0):
        a = m.answer_from(m.sensitivities(closure="default", strt=strt))
        runs[f"default_ims_strt_{strt}"] = {"answer": a, "max_shift_over_tol": max(abs(a[k] - REF[k]) / (TOL[k][1] * abs(REF[k])) for k in REF)}
        print("default IMS, strt", strt, round(runs[f"default_ims_strt_{strt}"]["max_shift_over_tol"], 2), flush=True)
    worst = max(runs, key=lambda k: runs[k]["max_shift_over_tol"])
    record("03_solver_convergence_default_ims", "solver_convergence",
           "IMS left at the MF6 defaults (outer/inner dvclose 1e-3 m): the 1 % finite differences carry noise that depends on the "
           "starting head; this file holds the worst of four starting heads (56, 58.3, 60, 65 m), all four are in "
           "03_solver_convergence_all_runs.json", runs[worst]["answer"])
    (HERE / "03_solver_convergence_all_runs.json").write_text(json.dumps(runs, indent=1))
    record("03b_solver_convergence_dvclose_1e-4", "solver_convergence",
           "closure of 1e-4 m (inner and outer) with rclose 1e-2: fine for heads, not for 1 % differences",
           m.answer_from(m.sensitivities(closure="loose")))
    # 4 objective_definition: perturbed drawdown measured against the base run's pre-pumping state
    record("04_objective_definition_base_steady", "objective_definition",
           "drawdown and depletion of the perturbed runs measured against the pre-pumping state of the unperturbed run",
           sens_own_vs_base_steady())
