"""Run every XPS01 trap variant (one wrong-but-plausible setup at a time) and record the key shifts.
Writes traps/<trap>/result.json.  Usage: python run_traps.py [trap ...]"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M          # noqa: E402
import _trapkit as K        # noqa: E402

TRAPS = {
    "T1_rch_distributed": ("mf6_behavior",
        "Recharge not assigned to the top cell face. MF6 PRT distributes stress-package flows through the cell "
        "volume unless an auxiliary named IFLOWFACE is set (-1 = top); a MODPATH-style IFACE=6 auxiliary is "
        "silently ignored. Particles released at the water table then sit on a zero-velocity top face.",
        dict(rch_face="IFACE6")),
    "T2_riv_distributed_stop": ("mf6_behavior",
        "River outflow not assigned to the river-bed (top) face; with STOP_AT_WEAK_SINK every particle entering a "
        "river cell stops (river cells become weak sinks), so particles that should pass beneath the river are "
        "counted as river discharge.",
        dict(riv_face=None, weak_stop=True)),
    "T3_release_fill_forward": ("mf6_behavior",
        "Release scheduled with a PRP PERIOD block (FIRST in the first transient period). PRP period settings "
        "fill forward, so a particle is released from every point at the start of every later stress period "
        "(the dfn says the block applies only to that period); fractions are then computed over ~119k particles.",
        dict(release="period_first")),
    "T4_no_extension": ("default_values",
        "No tracking beyond the record: by default PRT terminates particles at the end of the final time step "
        "(status 10), so 'ultimate' capture equals capture within the record.",
        dict(ultimate=False)),
    "T5_extend_last_transient_step": ("time_discretization",
        "EXTEND_TRACKING switched on without appending a steady-state period with the 2024-average rates: PRT "
        "extends the flows of the last (December 2024, low-pumping, transient) time step indefinitely.",
        dict(final="extend_last")),
    "T6_travel_time_from_sim_time": ("output_extraction",
        "Travel time taken as the PRT 't' column (simulation time) instead of t - trelease; the release is at "
        "t = 365.25 d after the steady 2014 period.",
        dict(tt_origin="t")),
    "T7_riv_distributed_passthrough": ("weak_sink",
        "River left as a distributed sink and the default weak-sink behaviour (pass through) kept: particles enter "
        "the gaining-river cells and continue beneath the river to the east boundary; none discharge to the river.",
        dict(riv_face=None, weak_stop=False)),
}


def main(sel):
    for name in sel:
        ttype, desc, opts = TRAPS[name]
        folder = os.path.join(HERE, name)
        os.makedirs(folder, exist_ok=True)
        ans = M.run_case(os.path.join(HERE, "..", "work", "trap_" + name), **opts)
        diag = ans.pop("_diag")
        K.write_result(folder, name, ttype, desc, opts, ans, extra={"diagnostics": diag})


if __name__ == "__main__":
    main(sys.argv[1:] or list(TRAPS))
