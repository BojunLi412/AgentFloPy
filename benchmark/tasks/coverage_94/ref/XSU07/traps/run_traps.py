"""XSU07 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402
from common import record  # noqa: E402

if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6", "7", "8"]
    sd, cand = m.read_tables()
    base, J = m.jacobian()
    if "1" in which:
        sd_u, cand_u = m.read_tables(correct_issue=False)
        record(HERE, "01_data_issue_error_unit", "data_issue",
               "candidate C used with the error as listed (0.04 ug/L) instead of the 40 ug/L of the request: the measurement "
               "looks almost exact", m.fosm(base, J, sd_u, cand_u))
    if "2" in which:
        record(HERE, "02_existing_model_setting_output_times", "existing_model_setting",
               "the output control of the delivered model saves concentrations only at the end of the two stress periods "
               "(end of 2015 and end of 2040); the candidate concentrations are taken from the saved output nearest to the "
               "sampling date, the end of 2015, instead of the end of 2026", m.fosm(base, J, sd, cand, obs_suffix="_alt"))
        b2, J2 = m.jacobian(closure="delivered")
        record(HERE, "note_delivered_closure", "not listed (moves no key beyond tolerance)",
               "finite differences taken with the solver closure of the delivered model (flow 1e-2 m, transport 1e-3 mg/L)",
               m.fosm(b2, J2, sd, cand))
    if "3" in which:
        b3, J3 = m.jacobian(decay_mode="dissolved_only")
        record(HERE, "03_mf6_behavior_decay_sorbed", "mf6_behavior",
               "half-life perturbed in DECAY only; MF6 keeps a separate DECAY_SORBED array for the sorbed phase, which stays "
               "at the base rate", m.fosm(b3, J3, sd, cand))
    if "4" in which:
        record(HERE, "04_mf6_behavior_mwt_well_concentration", "mf6_behavior",
               "PW-2 is a multi-aquifer well with an MWT package: the pumped concentration is the well concentration of MWT "
               "(flow-weighted mix of both screened layers); the concentration of the layer-2 cell is read instead",
               m.fosm(base, J, sd, cand, ykey="pw2_l2"))
    if "5" in which:
        record(HERE, "05_unit_conversion_ugL_mgL", "unit_conversion",
               "model concentrations (mg/L) combined with measurement errors in ug/L without conversion",
               m.fosm(base, J, sd, cand, noise_in_model_units=True))
    if "6" in which:
        record(HERE, "06_objective_definition_ln_vs_log10", "objective_definition",
               "sensitivities per natural-log unit (p dy/dp) combined with standard deviations of log10 parameters",
               m.fosm(base, J, sd, cand, ln_scale=True))
        record(HERE, "06b_objective_definition_no_noise", "objective_definition",
               "measurement error left out of the posterior formula", m.fosm(base, J, sd, cand, use_noise=False))
    if "7" in which:
        b7, J7 = m.jacobian(dsp_mode="alh_only")
        record(HERE, "note_dispersivity_alh_only", "not listed unless beyond tolerance",
               "only ALH multiplied for the dispersivity parameter (ALV and the transverse values left)", m.fosm(b7, J7, sd, cand))
        b8, J8 = m.jacobian(k_mode="k_only")
        record(HERE, "note_k33_not_scaled", "not listed unless beyond tolerance",
               "only K (not K33) of the channel zone multiplied", m.fosm(b8, J8, sd, cand))
    if "8" in which:     # added after the second review
        b9, J9 = m.jacobian(decay_mode="rate_multiplied")
        record(HERE, "07_objective_definition_rate_instead_of_half_life", "objective_definition",
               "the parameter is the half-life; multiplying the decay rate by 1.02 instead (a 2 % shorter half-life) flips the "
               "sign of the half-life sensitivity", m.fosm(b9, J9, sd, cand))
