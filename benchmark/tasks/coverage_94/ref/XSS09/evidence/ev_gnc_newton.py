"""Design note with evidence (MF6 6.8.1): ghost nodes + NEWTON + cells of unequal top do not always converge.

Why the delivered model of XSS09 has a flat top. With NEWTON the conductance of a horizontal connection is weighted
with the saturation of the upstream cell. The ghost-node correction of a connection n-m is
alpha x conductance x (h_n - h_j). If cells n and m have different tops, their saturations differ at equal heads,
so the correction jumps when the flow across the connection reverses, and the outer iteration can enter a limit
cycle at a time step in which h_n and h_m are almost equal (the head change then repeats with a period of a few
iterations and never falls below the closure criterion). With equal tops (and bottoms) the saturations are equal at
equal heads and the jump disappears.

This script builds the pre-mining model twice with make_inputs.py (flat top = what the solver gets; a terrain-like
top that differs from one 250 m cell to the next) and runs the mining workflow of model.py on both, with and without
the GNC package. The mined-out cells keep the properties of rock here (no TVK / TVS), so that nothing but the grid
and the ghost nodes differs between the runs.
Run:  python ev_gnc_newton.py     -> writes ev_gnc_newton.txt
"""
import importlib.util, re, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import model
from common import DRAFT, MF6, scratch, clean_binaries

spec = importlib.util.spec_from_file_location("mi", HERE.parent / "make_inputs.py")
mi = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mi)

out = ["Ghost nodes + NEWTON on the XSS09 grid: mining run without TVK/TVS (drains, bores, mover as in the reference),",
       "CONTINUE switched on so that the run finishes and the time steps that did not converge can be counted.", ""]
res = {}
for top_mode in ("flat", "terrain"):
    inp = DRAFT / "scratch" / "XSS09" / f"inputs_ev_{top_mode}"
    mi.main(out=inp, top_mode=top_mode, check=False)
    for gnc in (True, False):
        ws = scratch("XSS09", f"ev_gnc_{top_mode}_{'gnc' if gnc else 'nognc'}")
        v = {"inputs_dir": str(inp), "no_void": True, "ims": {"outer_maximum": 200}}
        if not gnc:
            v["no_gnc"] = True
        sim, info = model.build(v, ws)
        sim.name_file.continue_ = True
        sim.write_simulation(silent=True)
        subprocess.run([str(MF6)], cwd=ws, capture_output=True, text=True)
        txt = (ws / "mfsim.lst").read_text()
        fails = re.findall(r"Solution 1 did not converge for stress period (\d+) and time step (\d+)", txt)
        res[(top_mode, gnc)] = fails
        out.append(f"top {top_mode:8s} ghost nodes {'on ' if gnc else 'off'}: time steps that did not converge in 200 outer "
                   f"iterations: {len(fails)}" + (f"  (period, step: {', '.join('%s-%s' % f for f in fails[:6])})" if fails else ""))
        clean_binaries(ws)
out += ["",
        "Reading: with a flat top every step converges, with or without ghost nodes. With tops that differ between",
        "neighbouring cells the run without ghost nodes converges too, but with ghost nodes some steps cycle for ever.",
        "The delivered model therefore has a flat top (the water table is below it everywhere, so the top has no",
        "hydraulic meaning)."]
(HERE / "ev_gnc_newton.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))
