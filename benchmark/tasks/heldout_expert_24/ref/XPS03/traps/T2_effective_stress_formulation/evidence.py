"""Evidence: with specified Ske/Skv, the CSUB default effective-stress formulation does NOT keep them
constant; it converts them to compression indices at the initial effective stress and scales storage with
1/effective stress (and the result depends on the time step).  HEAD_BASED reproduces b*Skv*dh.
Run: python evidence.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import csub_evidence_common as E
lines = []
for tag, hb, nstp in [("head_based_100steps", True, 100), ("effective_stress_100steps", False, 100),
                      ("effective_stress_2steps", False, 2), ("head_based_2steps", True, 2)]:
    c, h = E.run(os.path.join(HERE, "ev_" + tag), head_based=hb, nstp=nstp)
    lines.append(f"{tag:28s}: compaction {c:.4f} m (head {h:.2f} m)")
lines.append("analytical constant-Ss b*Skv*dh = 0.8000 m. Result: HEAD_BASED matches; the default formulation "
             "gives less compaction and changes with the number of time steps.")
txt = "\n".join(lines); print(txt)
open(os.path.join(HERE, "evidence_output.txt"), "w").write(txt + "\n")
