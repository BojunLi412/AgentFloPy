"""MTR04 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"plant_blend_no3n_15yr_mg_per_L": ["rel", 0.05], "pw2_no3n_15yr_mg_per_L": ["rel", 0.05]}
TRAPS = {
    "t1_north_inflow_missing_from_ssm": {"chd_ssm": False},
    "t2_river_leakage_missing_from_ssm": {"riv_ssm": False},
    "t3_plant_blend_arithmetic_mean": {"blend": "arith"},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
