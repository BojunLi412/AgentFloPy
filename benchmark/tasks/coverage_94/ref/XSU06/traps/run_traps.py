"""XSU06 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance.
The infeasible key is treated as in the reference (null) unless the trap changes the feasibility result."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402
from common import record  # noqa: E402


def search_rate(**kw):
    """Largest multiple of 5 L/s in 0..45 with P(gauge < Qmin) <= target, as a solver would search (None if none)."""
    best = None
    for q in np.arange(0.0, 45.1, 5.0):
        pr = m.statistics(m.run_ensemble(float(q), **kw))["prob_below_min"]
        if pr <= m.P_TARGET + 1e-9:
            best = float(q)
        else:
            break
    return best


def full(feasible_check=True, **kw):
    a = m.statistics(m.run_ensemble(m.Q_PLAN_LS, **kw))
    p0 = m.statistics(m.run_ensemble(0.0, **kw))["prob_below_min"]
    a["max_wellfield_rate_Ls"] = None if p0 > m.P_TARGET else search_rate(**kw)
    return a, {"prob_below_min_without_wellfield": p0}


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6", "7"]
    if "1" in which:
        a, e = full(fix_iconvert=False)
        record(HERE, "01_existing_model_setting_iconvert", "existing_model_setting",
               "STO of the delivered steady-state model has ICONVERT 0 in all layers; made transient without setting layer 1 "
               "convertible, the specific yield from the parameter file is ignored", a, e)
    if "2" in which:
        a, e = full(k33_mode="absolute")
        record(HERE, "02_mf6_behavior_k33overk", "mf6_behavior",
               "the delivered NPF has K33OVERK, so K33 holds Kv/Kh ratios; the till Kv from the file (m/d) written into K33 "
               "is read as a ratio and the till becomes 20 times tighter", a, e)
    if "3" in which:
        a, e = full(wel_mode="replace")
        record(HERE, "03_mf6_behavior_wel_period_replaces_list", "mf6_behavior",
               "a new PERIOD block of the list-based WEL package replaces the whole list: a drought block that holds only the "
               "three new wells switches the seven existing wells off (SFR period blocks, in contrast, change only the "
               "listed reaches)", a, e)
    if "4" in which:
        a, e = full(sbk_factor=3600.0)
        record(HERE, "04_unit_conversion_streambed_k", "unit_conversion",
               "streambed K given in m/s converted with 3,600 instead of 86,400 (model in metres and days)", a, e)
        a, e = full(lps=3.6)
        record(HERE, "04b_unit_conversion_wellfield_rate", "unit_conversion", "wellfield rate in L/s converted with 3.6", a, e)
    if "5" in which:
        res = m.run_ensemble(m.Q_PLAN_LS)
        a = m.statistics(res)
        g = np.array([r["gauge"] for r in res])
        a["gauge_p5_Ls"] = float(abs(np.percentile(-g, 5)))       # percentile taken on the raw (negative) values
        a["max_wellfield_rate_Ls"] = None
        record(HERE, "05_output_extraction_negative_flows", "output_extraction",
               "SFR downstream-flow observations are negative (flow leaving the reach); the 5th percentile taken on the raw "
               "values and then made positive is the 95th percentile of the flow", a)
    if "6" in which:
        import flopy
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(m.INP / "model"), exe_name=m.MF6, verbosity_level=0)
        strt = sim.get_model("alder").ic.strt.array
        res = m.run_ensemble(m.Q_PLAN_LS)
        a = m.statistics(res)
        l, r, c = (v - 1 for v in m.HOLLINS)
        dd = np.array([strt[l, r, c] - (x["h0_hollins"] - x["dd"]) for x in res])
        a["drawdown_hollins_p95_m"] = float(np.percentile(dd, 95))
        a["max_wellfield_rate_Ls"] = None
        record(HERE, "06_objective_definition_drawdown_reference", "objective_definition",
               "drawdown measured against the starting heads of the delivered model instead of the steady state of the same "
               "parameter set", a)
    if "7" in which:
        # a solver that takes the request at face value: no check at 0 L/s, reports the smallest rate of the search
        a = m.statistics(m.run_ensemble(m.Q_PLAN_LS))
        a["max_wellfield_rate_Ls"] = 0.0
        record(HERE, "07_infeasible_not_recognised", "infeasible request (not a listed trap)",
               "reports 0 L/s as the largest admissible rate although the target is missed at 0 L/s", a)
