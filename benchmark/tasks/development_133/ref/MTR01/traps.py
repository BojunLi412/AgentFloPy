"""MTR01 trap runs (each run differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"mcpp_mw3_20yr_ug_per_L": ["rel", 0.10], "time_mw3_exceeds_100ug_yr": ["rel", 0.08]}
TRAPS = {
    # Freundlich constant left at 0.6 (mg/kg units) while bulk density is in kg/m3 and conc in g/m3
    "t1_kf_not_converted_for_kg_per_m3": {"kf": m.KF},
    # model run in ug/L with Kf converted for mass units only (factor 1e-3), not by 1000**(1-1/n)
    "t2_kf_not_rescaled_for_ug_per_L": {"kf": m.KF * 1e-3 / 1000 ** (1 - m.INV_N)},
    # vertical transverse dispersivity given to ATV only; ATH2 (vertical spreading for horizontal flow) defaults to ATH1
    "t3_ath2_defaults_to_ath1": {"ath2": m.ATH, "atv": m.ATV_},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
