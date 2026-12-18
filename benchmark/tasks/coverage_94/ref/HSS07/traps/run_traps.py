"""HSS07 trap runs: one variant of the reference per listed trap -> trap<n>_<name>.json (shift of every key / tolerance).
Run:  drafts/special_sites/sr <scratch> <this file>     (about 3 minutes)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import model as M  # noqa: E402
from common import scratch, save_trap, clean_binaries, DRAFT  # noqa: E402

TOL = {"mean_age_pumped_water_yr": ["rel", 0.04], "median_travel_time_yr": ["rel", 0.04], "area_100yr_zone_ha": ["rel", 0.06]}
ref = json.loads((M.HERE / "answer.json").read_text())


def run(name, var):
    r = M.solve(var, ws=scratch("HSS07", "t_" + name))
    clean_binaries(DRAFT / "scratch" / "HSS07" / ("t_" + name))
    a = {k: r.get(k, ref[k]) for k in TOL}     # a key that the variant does not touch keeps the reference value
    return a, r


def fmt(r):
    return {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()
            if k in ("mean_age_pumped_water_yr", "median_travel_time_yr", "area_100yr_zone_ha", "_n_well", "_status_counts")}


# 1 mf6_behavior: recharge is an internal source for PRT unless RCH carries IFLOWFACE = -1
a, r = run("iflowface", dict(iflowface=None, run_gwt=False))
_, r2 = run("iflowface_mid", dict(iflowface=None, release="mid", run_gwt=False))
save_trap("HSS07", 1, "recharge_internal_source", "mf6_behavior",
          "RCH written without the IFLOWFACE auxiliary: PRT treats recharge as a source spread inside the cell, the vertical "
          "velocity at the water table is zero and particles released there stay on it (they sink only through round-off).",
          ref, a, TOL, note="same error with particles started at mid-depth of layer 1 instead: %s" % fmt(r2))

# 2 weak_sink: by default particles pass through weak-sink cells
a, r = run("weak_sink", dict(stop="none", run_gwt=False))
save_trap("HSS07", 2, "weak_sink_pass_through", "weak_sink",
          "No stop option: the well cells of layers 4 and 5 pass a little water down to the next well cell, so they are weak "
          "sinks; particles drift through them for years and end only in the layer-6 well cell.",
          ref, a, TOL, note="status counts %s" % r["_status_counts"])

# 3 mf6_behavior: particles end with the simulation unless EXTEND_TRACKING
a, r = run("no_extend_200yr", dict(extend=False, prt_perlen=200 * M.YEAR, run_gwt=False))
_, r1 = run("no_extend_1d", dict(extend=False, run_gwt=False))
_, r3 = run("no_extend_100yr", dict(extend=False, prt_perlen=100 * M.YEAR, run_gwt=False))
save_trap("HSS07", 3, "no_extend_tracking", "mf6_behavior",
          "No EXTEND_TRACKING: every particle still under way at the end of the simulation is terminated (istatus 10). Here "
          "the stress period of the particle model is 200 years long; particles that need longer are lost from the statistics.",
          ref, a, TOL, note="with the 1-day steady period of the flow model: %s; with 100 years: %s" % (fmt(r1), fmt(r3)))

# 4 default_values: ICELLTYPE defaults to 0 (confined)
a, r = run("confined_default", dict(icelltype1=0))
save_trap("HSS07", 4, "icelltype_default_confined", "default_values",
          "ICELLTYPE left at its default 0: layer 1 is confined with its full thickness of 25 m (land surface to 20 m) instead "
          "of the saturated 10 to 14 m, which adds transmissivity and, above all, water volume.",
          ref, a, TOL, note="water table range %.2f-%.2f m" % (r["_h_min_l1"], r["_h_max_l1"]))

# 5 time_discretization: GWT has no steady state; the age cannot exceed the simulated time
a, r = run("age_200yr", dict(t_end_yr=200.0, nstp=100, tsmult=1.0, run_prt=False))
_, r1 = run("age_100yr", dict(t_end_yr=100.0, nstp=100, tsmult=1.0, run_prt=False))
_, r3 = run("age_300yr", dict(t_end_yr=300.0, nstp=100, tsmult=1.0, run_prt=False))
save_trap("HSS07", 5, "age_run_too_short", "time_discretization",
          "Transport model stopped after 200 years: the age of the pumped water is still rising (the oldest water in the "
          "model is more than 300 years old).",
          ref, a, TOL, note="after 100 years %.2f yr, after 300 years %.2f yr (change over the last 10 %% of the run: %.3f)"
          % (r1["mean_age_pumped_water_yr"], r3["mean_age_pumped_water_yr"], r3["_age_change_last10pct"]))

# 6 grid_numbering: cells addressed by row-column arithmetic of the base grid
a, r = run("structured_index", dict(structured_index=True))
save_trap("HSS07", 6, "structured_cell_index", "grid_numbering",
          "River and well cells addressed as row * 48 + column of the 100 m base grid: in a nested vertex grid the cell "
          "numbers follow the order in which the cells were written, so the boundary conditions land in other cells.",
          ref, a, TOL)
