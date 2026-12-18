"""XSU08 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402
from common import record  # noqa: E402

if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6"]
    if "1" in which:
        record(HERE, "01_mf6_behavior_mwe_injection_temperature", "mf6_behavior",
               "the delivered MWE package sets an injection temperature (RATE) for the warm well only; the cold well, which "
               "starts to inject in the first winter, is given flow rates in MAW but no temperature in MWE and injects at 0 C",
               m.statistics(m.run_ensemble(cold_inj_temp=False)))
    if "2" in which:
        record(HERE, "02_mf6_behavior_rest_periods_persist", "mf6_behavior",
               "PERIOD data of the advanced MAW package persist until changed: with no RATE 0 entries for the rest phases the "
               "wells keep pumping at the rate of the phase before", m.statistics(m.run_ensemble(rest_rates=False)))
    if "3" in which:
        res = m.run_ensemble()
        record(HERE, "03_output_extraction_energy_relative_to_zero", "output_extraction",
               "recovered heat taken as flow x rho c x well temperature (the reference of the MF6 energy budget is 0 C) instead "
               "of the temperature above ambient", m.statistics(res, rec_key="e_rec_abs"))
        record(HERE, "07_cell_vs_wellbore_cell_temperature", "cell_vs_wellbore",
               "temperature of the lower-aquifer cell of the warm well instead of the MWE well temperature",
               m.statistics(res, rec_key="e_rec_cell"))
    if "4" in which:
        record(HERE, "04_unit_conversion_pumping_rate", "unit_conversion",
               "well rates of the schedule (m3/h) written into the model, which runs in days, without the factor 24; the "
               "all energies come out 24 times too small", m.statistics(m.run_ensemble(m3h=1.0)))
        record(HERE, "note_thermal_conductivity_not_converted", "not listed unless beyond tolerance",
               "solid thermal conductivity of the parameter file (W/m/K) written into KTS without the factor 86,400",
               m.statistics(m.run_ensemble(w_to_jd=1.0)))
    if "5" in which:
        record(HERE, "05_exchange_setup_local_model_only", "exchange_setup",
               "parameters of the set written into the local model only; the regional model, which controls the flow through "
               "the well field, keeps the delivered values", m.statistics(m.run_ensemble(both_models=False)))
    if "6" in which:
        record(HERE, "06_existing_model_setting_upstream_advection", "existing_model_setting",
               "the delivered heat models use upstream weighting; the ADV files of both GWE models are left as they are "
               "although the request asks for the TVD scheme", m.statistics(m.run_ensemble(adv="delivered")))
