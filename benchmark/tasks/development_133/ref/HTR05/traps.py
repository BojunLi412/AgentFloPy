"""HTR05 trap runs: each trap is a full re-calibration with one setting wrong."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"kd_fitted_L_per_kg": ["rel", 0.08], "half_life_fitted_yr": ["rel", 0.08],
       "supply_well_exceeds_0p5ug_yr": ["rel", 0.05]}
TRAPS = {
    # pond infiltration 0.6 in/d entered as 0.6 m/d
    "t1_infiltration_not_converted": {"infil_m_d": 0.6},
    # degradation applied to dissolved DEA only
    "t2_decay_dissolved_only": {"sorbed": False},
    # pond represented as fixed-concentration (CNC) cells instead of a flux of pond water
    "t3_pond_as_fixed_concentration": {"pond_cnc": True},
    # sample times counted from 1 Jan 2016 instead of 1 Apr 2016 (91 days)
    "t4_sample_times_from_jan1": {"day_offset": 91.0},
}


def one(item):
    name, kw = item
    return name, m.run(HERE / "traps" / name, **kw)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(one, TRAPS.items()))
    print(json.dumps(run_traps(HERE, lambda ws, **kw: res[ws.name], {k: {} for k in TRAPS}, TOL), indent=2))
