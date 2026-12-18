"""XSU09 verification (the grid is that of the delivered model; particle tracking has no time step).
1. Alternative formulation of the capture rule: default tracking (particles pass weak sinks) with all track events saved;
   a particle is captured when its path enters a wellfield cell before it has entered any other cell with a well, the
   river or the creek, within 25 years. Must reproduce the reference capture fractions of the base case and all corners.
2. Release just below the water table (0.99 of the saturated thickness) instead of exactly at it.
3. Water balance of the base flow model and the river key from the listing file.
Results go to verify.json."""
import sys
import tempfile
import shutil
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402
from common import over_tol, save  # noqa: E402


def capture_by_path(p):
    w = tempfile.mkdtemp(prefix="xsu09v_")
    m.simulate(p, stop_weak=False, keep=w)
    sim = flopy.mf6.MFSimulation.load(sim_ws=w, exe_name=m.MF6, verbosity_level=0)
    gwf, prt = sim.get_model("sutter"), sim.get_model("prt")
    prt.oc.track_release = None; prt.oc.track_terminate = None; prt.oc.track_weaksink = None     # all events
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    nrow, ncol = gwf.dis.nrow.get_data(), gwf.dis.ncol.get_data()
    sinks, wf = set(), set()
    for r in gwf.get_package("WEL").stress_period_data.get_data(0):
        sinks.add(tuple(r["cellid"]))
        if r["boundname"].upper() in m.WELLFIELD:
            wf.add(tuple(r["cellid"]))
    for pk in ("RIVER", "CREEK"):
        for r in gwf.get_package(pk).stress_period_data.get_data(0):
            sinks.add(tuple(r["cellid"]))
    t = np.genfromtxt(w + "/prt.trk.csv", delimiter=",", names=True)
    n = 0
    for pid in np.unique(t["irpt"]):
        a = t[t["irpt"] == pid]
        a = a[np.argsort(a["t"], kind="stable")]
        for rec in a:
            lay, rem = divmod(int(rec["icell"]) - 1, nrow * ncol)
            c = (lay,) + divmod(rem, ncol)
            if c in sinks:
                n += int(c in wf and rec["t"] <= m.TOT_YEARS * m.YEAR)
                break
    shutil.rmtree(w, ignore_errors=True)
    return n / len(m.read_points())


if __name__ == "__main__":
    ans, det = m.analyse()
    rng = m.read_ranges()
    rows = [{"case": "base", "reference": det["base"]["frac"], "by_path": capture_by_path(m.BASE)}]
    for c in det["corners"]:
        rows.append({"case": c["par"], "reference": c["frac"], "by_path": capture_by_path(c["par"])})
    worst = max(abs(r["reference"] - r["by_path"]) for r in rows)
    save("capture_by_path_through_cells", {"largest_difference": worst, "cases": rows})
    print("alternative capture rule: largest difference", worst)
    a, _ = m.analyse(zloc=0.99)
    save("release_at_0.99_of_saturated_thickness", {"answer": a, "change_over_tol": over_tol(a)})
    print("z 0.99", over_tol(a))
    w = tempfile.mkdtemp(prefix="xsu09b_")
    b = m.simulate(m.BASE, keep=w)
    lst = flopy.utils.Mf6ListBudget(w + "/sutter.lst")
    inc = lst.get_incremental()[-1]
    bud = {n: float(inc[n]) for n in inc.dtype.names if n not in ("totim", "time_step", "stress_period")}
    save("flow_budget_base_ft3_per_d", {"listing": bud, "river_key_cfs": b["river_cfs"],
                                       "river_from_listing_cfs": [bud[k] / 86400.0 for k in bud if "RIV" in k and k.endswith("OUT")],
                                       "physical_state": {"min_saturated_thickness_layer1_ft": b["sat_l1_min"],
                                                          "min_depth_to_water_ft": b["dtw_min"]}})
    print({k: round(v, 1) for k, v in bud.items()}, b["river_cfs"])
    shutil.rmtree(w, ignore_errors=True)
