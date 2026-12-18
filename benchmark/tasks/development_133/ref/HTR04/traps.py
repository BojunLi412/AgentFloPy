"""HTR04 trap runs (each differs from the reference in one setting only)."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"wellfield_chloride_20yr_mg_per_L": ["rel", 0.03], "road_salt_share_20yr_percent": ["abs", 1.0]}
TRAPS = {
    "t1_salt_mass_as_NaCl_not_Cl": {"salt_as_cl": False},
    "t2_river_infiltration_missing_from_ssm": {"riv_ssm": False},
    "t3_background_inflow_missing_from_ssm": {"chd_ssm": False},
    "t4_wellfield_unweighted_mean": {"blend": "arith"},
}


def one(item):
    name, kw = item
    return name, m.run(HERE / "traps" / name, **kw)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(one, TRAPS.items()))
    print(json.dumps(run_traps(HERE, lambda ws, **kw: res[ws.name], {k: {} for k in TRAPS}, TOL), indent=2))
