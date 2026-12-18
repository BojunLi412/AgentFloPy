"""HSU03 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402

TOL = json.loads((HERE.parent / "tol.json").read_text())
REF = json.loads((HERE.parent / "answer.json").read_text())


def record(name, ttype, what, ans):
    shift = {k: (abs(ans[k] - REF[k]) / (TOL[k][1] * abs(REF[k])) if np.isfinite(ans[k]) else 1e9) for k in REF}
    ans = {k: (v if np.isfinite(v) else None) for k, v in ans.items()}
    out = {"trap": what, "trap_type": ttype, "answer": ans, "reference": REF, "shift_over_tol": shift,
           "moves_a_key_beyond_tol": max(shift.values()) > 1.0}
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: round(v, 2) for k, v in shift.items()}, "OK" if out["moves_a_key_beyond_tol"] else "** NOT A TRAP **", flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6"]
    if "1" in which:
        base = dict(m.BASE)
        m.BASE["k_sand"] = 1.0e-2 * 36.0          # cm/s -> m/h (x36) used as m/d instead of x864
        record("01_unit_conversion_k", "unit_conversion", "sand K 1e-2 cm/s converted to 0.36 (m/h) and used as m/d; gravel and silt likewise",
               m.answer_from(m.sensitivities()))
        m.BASE.update(base)
        d0 = m.DIFFC
        m.DIFFC = 1.0e-9                          # m2/s typed in as m2/d: harmless here, recorded for completeness
        record("note_diffusion_not_converted", "not listed", "diffusion coefficient 1e-9 m2/s typed in as m2/d",
               m.answer_from(m.sensitivities()))
        m.DIFFC = d0
    if "2" in which:
        record("02_mf6_behavior_ath2_default", "mf6_behavior",
               "MT3D habit: horizontal transverse dispersivity to ATH1 and vertical transverse to ATV; MF6 ATH2 (vertical spreading "
               "of horizontal flow) is left out and defaults to ATH1 = 0.3 m", m.answer_from(m.sensitivities(dsp_mode="mt3d")))
    if "3" in which:
        record("03_inlet_type_cnc", "inlet_type",
               "leachate entered as a fixed concentration of 3,000 mg/L in the top cells under the landfill instead of the "
               "concentration of the infiltrating water", m.answer_from(m.sensitivities(inlet="cnc")))
    if "4" in which:
        record("04_missing_ssm_background", "missing_ssm",
               "background chloride given to the initial condition only: SSM has no concentration for the water entering through "
               "the fixed-head boundary and for the recharge outside the landfill, which then enter at 0 mg/L",
               m.answer_from(m.sensitivities(chd_conc=False, rch_back=False)))
        record("04b_missing_ssm_chd_only", "missing_ssm", "as 04 but only the fixed-head inflow lacks its concentration",
               m.answer_from(m.sensitivities(chd_conc=False)))
    if "5" in which:
        res = m.sensitivities()
        # (a) sensitivities per natural-log unit (p dy/dp) combined with the log10 covariance
        res_ln = {p: {k: v / np.log(10.0) for k, v in res[p].items()} for p in m.PARS}
        res_ln["base"] = res["base"]
        a = m.answer_from(res_ln)
        for k in ("s_t250_ksand_d", "s_t250_porosity_d", "s_c30_atv_mgL", "s_c30_leach_mgL"):
            a[k] = REF[k]                         # the solver may still report s correctly; only the sd is affected here
        record("05_objective_definition_ln_vs_log10", "objective_definition",
               "standard deviation computed with sensitivities per natural-log unit (p dy/dp) and the covariance of the log10 "
               "parameters", a)
        record("05b_objective_definition_no_correlation", "objective_definition",
               "off-diagonal terms of the covariance ignored", m.answer_from(res, np.diag(np.diag(m.covariance()))))
    if "6" in which:
        record("note_default_upstream", "not listed unless beyond tolerance", "ADV scheme left at upstream",
               m.answer_from(m.sensitivities(scheme="UPSTREAM")))
