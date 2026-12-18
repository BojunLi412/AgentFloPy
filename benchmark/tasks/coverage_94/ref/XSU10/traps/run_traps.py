"""XSU10 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402
from common import record  # noqa: E402

if __name__ == "__main__":
    record(HERE, "01_mf6_behavior_uze_infiltration_temperature", "mf6_behavior",
           "no INFILTRATION temperature in the UZE period data: MF6 lets rain and irrigation water enter the soil at 0 C, and "
           "the irrigation water the soil rejects reaches the brook through the mover at 0 C",
           m.answer_from(m.sensitivities(uze_temps="none")))
    record(HERE, "02_mf6_behavior_sfe_runoff_temperature", "mf6_behavior",
           "SFE given the temperature of the reach INFLOW only: the two tile-drain outfalls are RUNOFF in the SFR package and "
           "enter at 0 C unless a RUNOFF temperature is set", m.answer_from(m.sensitivities(runoff_temp=False)))
    record(HERE, "03_unit_conversion_W_to_J_per_day", "unit_conversion",
           "thermal conductivities (streambed, water, solids) in W/m/K typed in without the factor 86,400",
           m.answer_from(m.sensitivities(w_to_jd=1.0)))
    res = m.sensitivities()
    record(HERE, "04_output_extraction_energy_reference", "output_extraction",
           "heat load computed as flow x rho c x temperature (reference 0 C, as in the MF6 energy budget) instead of the excess "
           "above 16 C", m.answer_from(res, ekey="e_abs"))
    record(HERE, "05_output_extraction_cell_temperature", "output_extraction",
           "temperature of the aquifer cell under the gauge reach read from the GWE temperature file instead of the reach "
           "temperature of SFE", m.answer_from(res, tkey="t_cell_under_gauge"))
    record(HERE, "06_sign_convention_sfr_outflow", "sign_convention",
           "SFR downstream-flow observations and budget terms are negative for water leaving a reach; used as they come, the "
           "gauge flow, its sensitivity and the heat load change sign", m.answer_from(res, qsign=-1.0))
    record(HERE, "03b_unit_conversion_flow", "unit_conversion",
           "gauge flow reported in m3/d instead of L/s", m.answer_from(res, qfac=86.4))
    record(HERE, "note_ghb_temperature_missing", "not listed unless beyond tolerance",
           "hillslope inflow without temperature (0 C)", m.answer_from(m.sensitivities(ghb_temp=False)))
    record(HERE, "note_upstream_advection", "not listed unless beyond tolerance", "ADV scheme upstream",
           m.answer_from(m.sensitivities(scheme="UPSTREAM")))
