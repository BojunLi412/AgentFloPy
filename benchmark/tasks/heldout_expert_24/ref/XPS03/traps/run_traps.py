"""Run every XPS03 trap variant and record key shifts (traps/<trap>/result.json)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M          # noqa: E402
import _trapkit as K        # noqa: E402

TRAPS = {
    "T1_chd_in_interbed_cells": ("mf6_behavior",
        "Hydrograph imposed with CHD in the lower-aquifer cells. CSUB skips constant-head cells ('skip inactive "
        "and constant head cells' in gwf-csub.f90), so no interbed or coarse-grained compaction is computed there; "
        "only the confining clay compacts.", dict(bc="chd")),
    "T2_effective_stress_formulation": ("mf6_behavior",
        "CSUB default (effective-stress) formulation used with the given constant Ske/Skv: MF6 converts specified "
        "specific-storage values to compression indices at the initial effective stress and then scales them with "
        "1/effective stress, so storage falls as stress rises (HEAD_BASED keeps them constant). pcs0=+30 (the "
        "effective-stress sign convention).", dict(head_based=False, pcs_mode="es_offset")),
    "T3_absolute_pch_as_offset": ("mf6_behavior",
        "Preconsolidation head 70 ft amsl typed into PCS0 without SPECIFIED_INITIAL_INTERBED_STATE / "
        "SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS: PCS0 is read as an offset from the initial state, so the "
        "interbeds become normally consolidated from 1950.", dict(pcs_mode="abs_as_offset")),
    "T4_hydrograph_units_not_corrected": ("data_issue",
        "hydrograph.csv values used as feet although they are metres (1950 depth 6.10 contradicts the stated 1950 "
        "head of 100 ft amsl): drawdowns 3.3x too small.", dict(units_fix=False)),
    "T5_delay_beds_lumped": ("package_geometry",
        "Delay interbeds entered with the total thickness as one bed (thick = n x 25 ft, rnb = 1) instead of "
        "thick = 25 ft per bed and rnb = n: drainage path n times longer, time constant n^2 times longer.",
        dict(delay_geom="lumped")),
    "T6_landsurface_as_extensometer": ("output_extraction",
        "Extensometer compaction taken as the land-surface z-displacement, i.e. including compaction below the "
        "anchor (-400 ft).", dict(_report="landsurface")),
}


def main(sel):
    for name in sel:
        ttype, desc, opts = TRAPS[name]
        folder = os.path.join(HERE, name)
        os.makedirs(folder, exist_ok=True)
        o = {k: v for k, v in opts.items() if not k.startswith("_")}
        ans = M.run_case(os.path.join(HERE, "..", "work", "trap_" + name), **o)
        diag = ans.pop("_diag")
        if opts.get("_report") == "landsurface":
            # agent reports land-surface displacement for the extensometer keys
            ref_run = ans
            ans = dict(ref_run)
            ans["ext_compaction_1950_2020_ft"] = ref_run["subsidence_1950_2020_ft"]
        K.write_result(folder, name, ttype, desc, opts, ans, extra={"diagnostics": diag})


if __name__ == "__main__":
    main(sys.argv[1:] or list(TRAPS))
