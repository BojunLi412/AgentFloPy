"""HTR02 trap runs (each differs from the reference in one setting only); traps run in parallel."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m
from trcommon import run_traps, YEAR

HERE = Path(__file__).resolve().parent
TOL = {"min_interception_rate_L_per_s": ["rel", 0.06], "max_dca_mw_no_pumping_ug_per_L": ["rel", 0.06]}
TRAPS = {
    # Koc x foc kept in mL/g (= L/kg) while bulk density is in kg/m3
    "t1_kd_not_converted": {"kd": m.KOC * m.FOC},
    # degradation applied to dissolved DCA only
    "t2_decay_dissolved_only": {"sorbed": False},
    # 3 kg/yr loading entered as 3000 g/yr treated as g/d / 365 (i.e. 365-d vs mass-unit slip): use kg/yr->g/d without x1000
    "t3_loading_not_converted_to_grams": {"load_g_d": m.LOAD_KG_YR / m.YEAR},
    # compliance checked only at the end of the 30 years instead of at every time
    "t4_compliance_at_final_time_only": {"metric": "final"},
}


def one(item):
    name, kw = item
    return name, m.run(HERE / "traps" / name, **kw)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(one, TRAPS.items()))
    # record shifts with the shared helper (re-reads the stored results; no re-run)
    print(json.dumps(run_traps(HERE, lambda ws, **kw: res[ws.name], {k: {} for k in TRAPS}, TOL), indent=2))
