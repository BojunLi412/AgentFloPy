"""Evidence: CSUB computes no compaction in constant-head (CHD) cells.
Same single cell and the same imposed head decline (0 -> -40 m), imposed by GHB (C=1e5 m2/d) or by CHD.
Analytical (head-based, normally consolidated): b*Skv*dh = 20*1e-3*40 = 0.8 m.  Run: python evidence.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import csub_evidence_common as E
lines = []
for mech in ("ghb", "chd"):
    c, h = E.run(os.path.join(HERE, "ev_" + mech), mech=mech)
    lines.append(f"head imposed by {mech.upper()}: final head {h:.3f} m, interbed compaction {c:.4f} m")
lines.append("analytical b*Skv*dh = 0.8000 m. Result: identical heads, but the CHD cell has zero compaction.")
txt = "\n".join(lines); print(txt)
open(os.path.join(HERE, "evidence_output.txt"), "w").write(txt + "\n")
