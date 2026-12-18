"""HTR06 trap runs (each differs from the reference in one setting only)."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"recovery_days_to_250mg_L": ["rel", 0.06], "mean_cl_recovered_mg_per_L": ["rel", 0.08]}
TRAPS = {
    # injection well not listed in SSM -> injected water enters at zero chloride
    "t1_injection_missing_from_ssm": {"inj_ssm": False},
    # 0.30 MGD misread as 0.30 million litres/day -> 300 m3/d
    "t2_mgd_as_megalitres": {"q_m3d": 300.0},
    # dispersivities given in feet used as metres
    "t3_dispersivity_ft_as_m": {"disp_fac": 1.0},
    # recovery time counted from the start of the simulation instead of the start of recovery
    "t4_time_from_simulation_start": {"time_from_start": True},
}


def one(item):
    name, kw = item
    return name, m.run(HERE / "traps" / name, **kw)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(one, TRAPS.items()))
    print(json.dumps(run_traps(HERE, lambda ws, **kw: res[ws.name], {k: {} for k in TRAPS}, TOL), indent=2))
