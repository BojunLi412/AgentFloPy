"""HTR01 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"cis_dce_supply_well_ug_per_L": ["rel", 0.05], "tce_to_creek_kg_per_yr": ["rel", 0.05]}
TRAPS = {
    "t1_no_molar_mass_yields": {"yields": False},
    "t2_decay_dissolved_phase_only": {"sorbed": False},
    "t3_half_life_used_as_rate_constant": {"units_ok": False},
    "t4_well_conc_unweighted_mean_of_screens": {"blend": "arith"},
    # vertical transverse dispersivity given only as ATV; ATH2 defaults to ATH1 (1.0 m)
    "t5_ath2_defaults_to_ath1": {"ath2": m.ATH},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
