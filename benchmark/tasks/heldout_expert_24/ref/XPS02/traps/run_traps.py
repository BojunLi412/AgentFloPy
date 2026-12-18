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
    "T1_seawat_freshwater_heads": ("mf6_behavior",
        "Sea boundaries given SEAWAT-style equivalent-freshwater heads (z + rho_s/rho_f (0 - z)). MF6 BUY uses "
        "hydraulic (point-water) heads: the sea is at 0 m in every boundary cell and on the sea floor, so the "
        "freshwater-equivalent values over-pressure the sea by up to 1.2 m.",
        dict(sea_head="freshwater")),
    "T2_ghb_aux_not_buy_species": ("mf6_behavior",
        "Sea-floor GHB carries the seawater chloride in an auxiliary named CHLORIDE (used by SSM) while the BUY "
        "species is named CONCENTRATION: BUY finds no matching aux and treats the boundary fluid as fresh water.",
        dict(ghb_aux="CHLORIDE")),
    "T3_ghb_elevation_default": ("mf6_behavior",
        "Sea-floor GHB without an ELEVATION auxiliary: BUY references the boundary fluid at the top-layer cell "
        "centre (-21.25 m) instead of the sea floor (-12 m).",
        dict(elev_aux=False)),
    "T4_atv_for_vertical_transverse": ("mf6_behavior",
        "Vertical transverse dispersivity (0.1 m) entered as ATV with ATH1 = 1.0 m: ATV applies to vertical flow; "
        "vertical spreading of the (horizontal) flow is ATH2, which then defaults to ATH1 = 1.0 m.",
        dict(disp="atv")),
    "T5_seafloor_conductance_area": ("package_geometry",
        "Sea-floor GHB conductance computed with a 25 m x 25 m plan area (as for a square map-view cell) instead "
        "of 25 m x 1 m for the 1-m wide section: the sea-floor leakance is 25 times too large.",
        dict(ghb_area="dx2")),
    "T6_density_slope_tds": ("density_units",
        "Density slope taken from the TDS rule of thumb (0.7 kg/m3 per g/L -> 0.0007 per mg/L) although the "
        "species is chloride: seawater (19,000 mg/L) density becomes 1013.3 instead of 1025 kg/m3.",
        dict(drhodc=0.0007)),
    "T7_top_screen_cell": ("output_extraction",
        "Pumped chloride read from the top screened cell instead of the flow-weighted average of the screened cells.",
        dict(wellconc="top_cell")),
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
