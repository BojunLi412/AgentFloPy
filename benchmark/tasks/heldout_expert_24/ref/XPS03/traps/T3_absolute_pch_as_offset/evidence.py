"""Evidence: PCS0 is a RELATIVE offset unless SPECIFIED_INITIAL_INTERBED_STATE or
SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS is given.  Head-based formulation, initial head 100 m, intended
preconsolidation head 85 m (overconsolidated by 15 m), head lowered to 60 m.
Analytical: b*(Ske*15 + Skv*25) = 20*(1e-5*15 + 1e-3*25) = 0.5030 m; normally consolidated 0.8000 m.
Run: python evidence.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import csub_evidence_common as E
lines = []
for tag, pcs0, opts in [("PCS0=-15 (relative head offset)", -15.0, None),
                        ("PCS0=85 + SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS", 85.0,
                         {"specified_initial_preconsolidation_stress": True}),
                        ("PCS0=85 typed without SPECIFIED option", 85.0, None)]:
    ws = os.path.join(HERE, "ev_" + str(abs(hash(tag)) % 10000))
    c, h = E.run(ws, pcs0=pcs0, opts=opts, h0=100.0)
    lines.append(f"{tag:55s}: compaction {c:.4f} m (final head {h:.1f} m)")
lines.append("Result: the absolute preconsolidation head is honoured only with a SPECIFIED_INITIAL_* option; typed "
             "without it, 85 is read as an offset and the interbed behaves as normally consolidated (0.80 m).")
txt = "\n".join(lines); print(txt)
open(os.path.join(HERE, "evidence_output.txt"), "w").write(txt + "\n")
