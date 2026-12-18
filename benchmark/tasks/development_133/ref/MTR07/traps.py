"""MTR07 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"years_after_removal_to_5ug": ["rel", 0.06], "tce_5yr_after_removal_ug_per_L": ["rel", 0.08]}
TRAPS = {
    # free-solution diffusion coefficient left in m2/s in a model run in days
    "t1_diffusion_left_in_m2_per_s": {"d0": m.D0},
    # free-solution coefficient used directly as DIFFC (tortuosity factors ignored)
    "t2_no_tortuosity": {"tau": False},
    # time reported from the start of the simulation instead of from source removal
    "t3_time_from_simulation_start": {"time_from_start": True},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
