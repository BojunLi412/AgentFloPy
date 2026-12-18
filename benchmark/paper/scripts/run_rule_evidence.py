"""The pair of runs behind the rule shown in Fig. 2b (toolkit rule on the dispersivity option ATH2 of MODFLOW 6).

Reruns the toolkit's own evidence experiment (skills_v2/tools/audit_evidence/exp_dsp_ath2.py, unchanged) for the two
solute cases that the rule cites and keeps the concentration fields:
  atv_only   ATV = 0.1 m, ATH2 not given  ->  MODFLOW 6 uses ATH2 = ATH1 = 1 m
  ath2       ATH2 = 0.1 m
Model of the experiment: vertical section of 100 x 5 m columns and 20 x 1 m layers, horizontal flow q = 0.1 m/d,
porosity 0.3, constant concentration 1 in layers 10-11 of column 3, 1000 d.

    python paper/scripts/run_rule_evidence.py       (needs FloPy and the toolkit's MODFLOW 6 binary)

Writes paper/data/rule_ath2.npz (fields) and paper/data/rule_ath2.json (the reported values).
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TOOLKIT = ROOT.parent / "toolkit" / "skills_v2" / "tools" / "audit_evidence"
WORK = ROOT.parent / "bench3_runs" / "_paper_work" / "rule_ath2"
OUT = ROOT / "paper" / "data"
sys.path.insert(0, str(TOOLKIT))
import exp_dsp_ath2 as E  # noqa: E402
from _common import DEFAULT_EXE, fresh, last, run  # noqa: E402

if __name__ == "__main__":
    fields, values = {}, {}
    for name in ("atv_only", "ath2"):
        ws = fresh(WORK / name)
        run(E.build(ws, DEFAULT_EXE, E.CASES[name], "gwt"))
        fields[name] = last(ws, "gwt", "CONCENTRATION")[:, 0, :].astype("float32")
        values[name] = E.metrics(ws, "gwt")
        print(name, {k: round(v, 4) for k, v in values[name].items()})
    geom = {"nlay": E.NLAY, "ncol": E.NCOL, "dx": E.DX, "dz": E.DZ, "source_layers": [10, 11], "source_col": 3,
            "probe_layer": 5, "probe_col": 51, "probe_x_m": 252.5, "dispersion": {k: E.CASES[k] for k in ("atv_only", "ath2")}}
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT / "rule_ath2.npz", **fields)
    (OUT / "rule_ath2.json").write_text(json.dumps({"geometry": geom, "values": values}, indent=1))
    print("saved", OUT / "rule_ath2.npz")
