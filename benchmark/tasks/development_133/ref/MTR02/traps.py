"""MTR02 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"time_well_exceeds_0p10_mgP_yr": ["rel", 0.05], "p_well_8yr_mg_per_L": ["rel", 0.12]}
TRAPS = {
    "t1_particle_density_used_as_bulk_density": {"rhob": m.RHO_S},
    "t2_smax_left_in_mg_per_kg": {"smax": m.SMAX},
    "t3_langmuir_constants_swapped": {"swap": True},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
