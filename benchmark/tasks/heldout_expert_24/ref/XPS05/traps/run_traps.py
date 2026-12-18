"""Run every trap variant of this task in parallel and record key shifts in traps/<trap>/result.json.
Usage (compute node): python run_traps.py [trap ...]"""
import os
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M          # noqa: E402
import _trapkit as K        # noqa: E402

TRAPS = {
    "T1_ihc1_for_juxtaposed_cells": ("mf6_behavior",
        "Fault connections entered with IHC = 1: for horizontal connections MF6 then uses the mean of the two "
        "cells' full thicknesses as the flow thickness, not their vertical overlap (IHC = 2 does), so every "
        "partly juxtaposed connection is too conductive.",
        dict(ihc=1)),
    "T2_atv_for_vertical_transverse": ("mf6_behavior",
        "Vertical transverse dispersivity (0.05 m) entered as ATV: ATV is the transverse dispersivity for vertical "
        "flow; vertical spreading of the horizontal plume is ATH2, which then defaults to ATH1 = 1.0 m.",
        dict(disp="atv")),
    "T3_connect_by_unit": ("exchange_setup",
        "Fault-adjacent cells connected layer-by-layer by unit (A-A, B-B, C1-C1, ...) instead of by geometric "
        "overlap: ignores the 18-m throw, the west lower sand no longer meets the east upper sand.",
        dict(connect="by_unit")),
    "T4_hwva_as_area": ("exchange_setup",
        "HWVA given as the flow area (25 m x overlap) for horizontal connections: MF6 expects the width and "
        "multiplies by the connection thickness itself.",
        dict(hwva_mode="area")),
    "T5_source_units_not_corrected": ("data_issue",
        "Source concentration used as 5000 mg/L although it exceeds the TCE solubility (~1100 mg/L) stated in the "
        "request; the lab value is 5000 ug/L.",
        dict(src_units="mg_as_given")),
    "T6_mass_from_final_rate": ("output_extraction",
        "Mass crossed computed as the final GWT-GWT exchange mass rate times 20 years instead of the time integral "
        "(cumulative exchange term of the budget).",
        dict(mass_mode="final_rate")),
}


def one(name):
    ttype, desc, opts = TRAPS[name]
    folder = os.path.join(HERE, name)
    os.makedirs(folder, exist_ok=True)
    o = {k: v for k, v in opts.items() if not k.startswith("_")}
    ans = M.run_case(os.path.join(HERE, "..", "work", "trap_" + name), **o)
    diag = ans.pop("_diag", None)
    return K.write_result(folder, name, ttype, desc, opts, ans, extra={"diagnostics": diag})


if __name__ == "__main__":
    sel = sys.argv[1:] or list(TRAPS)
    with Pool(min(8, len(sel))) as p:
        p.map(one, sel)
