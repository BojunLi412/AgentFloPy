"""XSS12 trap runs: one variant of the reference per listed trap -> trap<n>_<name>.json (shift of every key / tolerance).
Run:  drafts/special_sites/sr <scratch> <this file>     (about 4 minutes, most of it the time limit of one PRT run)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import model as M  # noqa: E402
from common import scratch, save_trap, clean_binaries, DRAFT  # noqa: E402

TOL = {"median_travel_time_yr": ["rel", 0.06], "fraction_older_50yr": ["abs", 0.012],
       "wellfield_capture_fraction": ["abs", 0.030], "river_net_gain_m3_per_d": ["rel", 0.03]}
ref = json.loads((M.HERE / "answer.json").read_text())
state = json.loads((M.HERE / "reference_state.json").read_text())


def run(name, var):
    r = M.solve(var, ws=scratch("XSS12", "t_" + name))
    clean_binaries(DRAFT / "scratch" / "XSS12" / ("t_" + name))
    return {k: r.get(k) for k in TOL}, r


def fmt(r):
    return {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k in TOL or k in ("_n_well_river_lake_other", "_status_counts")}


# 1 data_issue: W-4 as given lies outside the basin
a, r = run("w4_dropped", dict(w4="drop"))
_, r2 = run("w4_nearest", dict(w4="nearest"))
save_trap("XSS12", 1, "well_w4_outside_basin", "data_issue",
          "wells.csv gives W-4 at (1710, 3320), 0.5 km outside the basin: x and y are interchanged. Used as given no cell "
          "contains the well; a script that skips wells without a cell loses 40 m3/h of pumping (this run).",
          ref, a, TOL, note="a script that snaps the well to the nearest cell centre instead puts it on the northern edge: %s" % fmt(r2))

# 2 unit_conversion: rates in m3/h
a, r = run("rates_as_m3_per_d", dict(rate_factor=1.0))
save_trap("XSS12", 2, "well_rates_m3_per_h", "unit_conversion",
          "Well rates of wells.csv (m3/h) entered as m3/d (factor 24 missing) while K (m/s), recharge (mm/yr) and travel "
          "times (years) are converted.", ref, a, TOL)

# 3 mf6_behavior: XT3D is off by default
a, r = run("no_xt3d", dict(xt3d=False))
_, r2 = run("no_xt3d_tri2500", dict(xt3d=False, max_area=2500.0))
save_trap("XSS12", 3, "anisotropy_without_xt3d", "mf6_behavior",
          "NPF without XT3D: K22 and ANGLE1 are accepted, but the two-point conductance uses only the conductivity along each "
          "cell connection, which misrepresents anisotropy that is not aligned with the connections of a Voronoi grid.",
          ref, a, TOL, note="the error does not go away with another mesh (largest triangle 2500 m2): %s" % fmt(r2))

# 4 mf6_behavior: boundary flows are internal sinks for PRT unless IFLOWFACE is given
# (every run with a time limit: particles can circle for ever inside weak-sink Voronoi cells)
a, r = run("river_internal_sink_tri1000", dict(iflow_riv=None, max_area=1000.0, prt_time_limit=300.0))
assert a["median_travel_time_yr"] is not None, "the pass-through run did not finish on the 1000 m2 mesh"
_, r1 = run("river_internal_sink_refmesh", dict(iflow_riv=None, prt_time_limit=300.0))
_, r2 = run("river_internal_sink_weak", dict(iflow_riv=None, stop="weak", prt_time_limit=300.0))
_, r3 = run("river_internal_sink_nostop", dict(iflow_riv=None, stop="none", prt_time_limit=120.0))
done = lambda x: ("did not finish within %.0f s" % x["_prt_not_finished_after_s"]) if "_prt_not_finished_after_s" in x else ("finished: %s" % fmt(x))
save_trap("XSS12", 4, "river_internal_sink", "mf6_behavior",
          "RIV written without IFLOWFACE: for PRT the river is then a sink spread inside the cell, gaining river cells are weak "
          "sinks and particles are passed through them (default), so nothing leaves at the river bed except in cells without any "
          "outflow. This run: stop zones at the wells and the lake as the request says, mesh with a largest triangle of 1000 m2 "
          "(on which the correct model differs from the reference by less than 0.2 x tol).",
          ref, a, TOL, note="the same on the reference mesh (500 m2): %s; with STOP_AT_WEAK_SINK instead of stop zones (every particle "
          "stops in the first gaining river cell it enters): %s; without any stop option: %s. A PRT run that does not finish has "
          "particles circling inside weak-sink Voronoi cells." % (done(r1), done(r2), done(r3)))

# 5 mf6_behavior: recharge is an internal source for PRT by default
a, r = run("recharge_internal_source", dict(iflow_rch=None))
save_trap("XSS12", 5, "recharge_internal_source", "mf6_behavior",
          "RCH written without IFLOWFACE (default 0): recharge is a source spread inside the cell, the vertical velocity at the "
          "water table is zero and particles released on it stay near the top of the aquifer.", ref, a, TOL)

# 6 default_values: ICELLTYPE defaults to 0
a, r = run("confined_default", dict(icelltype1=0))
save_trap("XSS12", 6, "icelltype_default_confined", "default_values",
          "ICELLTYPE left at 0: layer 1 is confined with its full 40 m (75 to 35 m) instead of the 18 to 26 m below the water "
          "table: about twice the transmissivity and water volume.", ref, a, TOL,
          note="water table %.2f-%.2f m" % tuple(r["_head_l1_min_max"]))

# 7 output_extraction: the RIV budget holds flows in both directions
a = dict(ref)
a["river_net_gain_m3_per_d"] = state["_river_gross_gain_m3_per_d"]
save_trap("XSS12", 7, "river_gain_not_net", "output_extraction",
          "River gain read as the sum of the outflows to the river only (the RIV 'OUT' total of the budget): the river also "
          "loses water in its upper reach and next to the wellfield (RIV 'IN'), which the net gain must subtract.",
          ref, a, TOL, note="reference run: gross gain %.1f, loss %.1f m3/d" % (state["_river_gross_gain_m3_per_d"], state["_river_loss_m3_per_d"]))

# 8 sign_convention: bearing versus ANGLE1
a, r = run("bearing_as_angle1", dict(angle1=70.0))
save_trap("XSS12", 8, "bearing_as_angle1", "sign_convention",
          "ANGLE1 set to the bearing (70) instead of 90 - 70 = 20 degrees: ANGLE1 is measured counter-clockwise from the x "
          "axis (east), a bearing clockwise from north.", ref, a, TOL)
