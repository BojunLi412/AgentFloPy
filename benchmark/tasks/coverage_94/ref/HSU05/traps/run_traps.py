"""HSU05 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402
from common import clean, over_tol, ref  # noqa: E402


def record(name, ttype, what, ans):
    shift = over_tol(ans)
    out = {"trap": what, "trap_type": ttype, "answer": clean(ans), "reference": ref(), "shift_over_tol": shift,
           "moves_a_key_beyond_tol": max(shift.values()) > 1.0}
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: round(v, 2) for k, v in shift.items()}, "OK" if out["moves_a_key_beyond_tol"] else "** NOT A TRAP **", flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6", "7"]
    if "1" in which:
        record("01_mf6_behavior_bulk_as_solid", "mf6_behavior",
               "bulk thermal conductivity and bulk volumetric heat capacity typed in as KTS and as HEAT_CAPACITY_SOLID x "
               "DENSITY_SOLID: MF6 adds the water share on top (bulk = n*water + (1-n)*solid)",
               m.answer_from(m.sensitivities(mode="naive")))
    if "2" in which:
        record("02_unit_conversion_conductivity_W", "unit_conversion",
               "thermal conductivities in W/m/K typed in without the factor 86,400 in a model that runs in days",
               m.answer_from(m.sensitivities(w_to_jd=1.0)))
        record("02b_unit_conversion_kwh", "unit_conversion", "kWh converted to J with 3.6e3 (kJ) instead of 3.6e6",
               m.answer_from(m.sensitivities(kwh_to_j=3.6e3)))
    if "3" in which:
        record("03_objective_definition_porosity", "objective_definition",
               "porosity perturbed in the EST/CND input while the solid-phase values computed for the base porosity are kept: "
               "the bulk conductivity and heat capacity, which are parameters in their own right, change with it",
               m.answer_from(m.sensitivities(pert_mode="fixed_solid")))
    if "4" in which:
        record("04_sign_convention_esl", "sign_convention",
               "file value (positive = heat taken from the ground) entered as a positive ESL rate, which adds energy",
               m.answer_from(m.sensitivities(sign=1.0)))
    if "5" in which:
        record("05_missing_ssm_inflow_temperature", "missing_ssm",
               "absolute temperatures (initial 11 C) but no temperature for the water entering through the fixed-head "
               "boundary: it enters at 0 C", m.answer_from(m.sensitivities(absolute=True, chd_aux=False)))
    if "6" in which:
        record("06_time_discretization_annual_mean_load", "time_discretization", "constant annual mean load instead of the monthly loads",
               m.answer_from(m.sensitivities(annual_mean=True)))
    if "7" in which:     # second review: upstream weighting instead of the TVD scheme the request asks for
        record("07_default_values_upstream_weighting", "default_values",
               "ADV scheme left at the MF6 default (upstream) instead of TVD", m.answer_from(m.sensitivities(scheme="UPSTREAM")))
