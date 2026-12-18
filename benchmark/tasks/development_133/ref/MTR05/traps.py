"""MTR05 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"nh4_well_steady_mg_per_L": ["rel", 0.06], "no3_well_steady_mg_per_L": ["rel", 0.05]}
TRAPS = {
    # nitrate production computed 1:1 by mass (as if both species were expressed as N)
    "t1_no_molar_mass_yield": {"yield_": 1.0},
    # nitrification also applied to sorbed ammonium (decay_sorbed = decay)
    "t2_sorbed_nh4_nitrified": {"nh4_sorbed_decay": True},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
