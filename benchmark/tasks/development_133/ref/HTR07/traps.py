"""HTR07 trap runs (each differs from the reference in one setting only)."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"wellfield_nitrate_25yr_mg_per_L_as_NO3": ["rel", 0.05], "denitrification_year25_kgN_per_yr": ["rel", 0.05]}
TRAPS = {
    # zero-order rate (per m3 of aquifer) entered as MF6 DECAY (per m3 of water) without dividing by porosity
    "t1_rate_not_divided_by_porosity": {"per_water": False},
    # rate per year entered in a model run in days
    "t2_rate_per_year_used_per_day": {"per_day": False},
    # wellfield nitrate reported as N instead of NO3
    "t3_reported_as_N": {"as_no3": False},
    # wellfield nitrate as arithmetic mean of the two wells
    "t4_unweighted_wellfield_mean": {"blend": "arith"},
}


def one(item):
    name, kw = item
    return name, m.run(HERE / "traps" / name, **kw)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(one, TRAPS.items()))
    print(json.dumps(run_traps(HERE, lambda ws, **kw: res[ws.name], {k: {} for k in TRAPS}, TOL), indent=2))
