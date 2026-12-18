"""Example 1 (development task HTR01): run the reference model twice, with the vertical transverse dispersivity for
horizontal flow (MF6 DSP option ATH2) set as the request states (0.05 m) and left at its default (= ATH1 = 1.0 m).
Saves the steady concentration fields of the three compounds and the two answers.  Work folder: a hidden run root.

    python paper/scripts/run_example1.py
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "tasks" / "development_133" / "ref" / "HTR01"
WORK = ROOT.parent / "bench3_runs" / "_paper_work" / "example1"
OUT = ROOT / "paper" / "data"
sys.path.insert(0, str(REF))
import model as m  # noqa: E402


def chain(ws, ath2):
    """The reference's run(), keeping the fields."""
    ws = Path(ws)
    k = m.rates(True)
    vol = np.array([m.D * m.D * (m.TOP - m.MID), m.D * m.D * (m.MID - m.BOT)])[:, None, None]
    y1, y2 = m.MW["tce"] / m.MW["pce"], m.MW["dce"] / m.MW["tce"]
    c_p, (rw, cw), _ = m.species_run(ws / "pce", "pce", k["pce"], ath2=ath2)
    src_t = y1 * k["pce"] * (m.POR + m.RHOB * m.KD["pce"]) * np.maximum(c_p, 0.0) * vol
    c_t, _, _ = m.species_run(ws / "tce", "tce", k["tce"], src=src_t, ath2=ath2)
    src_d = y2 * k["tce"] * (m.POR + m.RHOB * m.KD["tce"]) * np.maximum(c_t, 0.0) * vol
    c_d, _, _ = m.species_run(ws / "dce", "dce", k["dce"], src=src_d, ath2=ath2)
    f1 = m.WELL[3]
    ans = {"cis_dce_supply_well_ug_per_L": 1000.0 * float(f1 * c_d[0, rw, cw] + (1 - f1) * c_d[1, rw, cw]),
           "tce_to_creek_kg_per_yr": float(m.creek_mass(ws / "tce") * m.YEAR / 1000.0)}
    return {"pce": c_p, "tce": c_t, "dce": c_d}, ans, (int(rw), int(cw))


if __name__ == "__main__":
    res, fields = {}, {}
    for name, ath2 in (("set", m.ATV), ("default", m.ATH)):
        f, ans, well = chain(WORK / name, ath2)
        res[name] = {"ath2_m": ath2, "answer": ans}
        for sp, c in f.items():
            fields[f"{name}_{sp}"] = np.asarray(c[-1] if c.ndim == 4 else c, dtype="f4")
        print(name, ans, flush=True)
    res["well_row_col"] = well
    res["grid"] = {"LX": m.LX, "LY": m.LY, "D": m.D, "top": m.TOP, "mid": m.MID, "bot": m.BOT,
                   "creek_x": m.CREEK_X, "leak_xy": m.LEAK[:2], "well_xy": m.WELL[:2]}
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT / "example1_fields.npz", **fields)
    (OUT / "example1.json").write_text(json.dumps(res, indent=1))
