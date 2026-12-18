"""MTR06 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"age_supply_well_yr": ["rel", 0.05], "age_shallow_obs_yr": ["rel", 0.05]}
TRAPS = {
    # western regional inflow not listed in SSM -> enters with age 0
    "t1a_west_inflow_missing_from_ssm": {"west_ssm": False},
    # inflow age entered as 60 (years) while the age clock runs in days
    "t1b_inflow_age_in_years_not_days": {"age_west": m.AGE_WEST_YR},
    # recharge enters with age 0 (unsaturated-zone delay ignored)
    "t2_recharge_age_zero": {"age_rch": 0.0},
    # vertical transverse dispersivity given only as ATV; ATH2 defaults to ATH1 (2 m)
    "t3_ath2_defaults_to_ath1": {"ath2": m.AT},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
