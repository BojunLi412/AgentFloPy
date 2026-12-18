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
    "T1_freshwater_equivalent_brine_head": ("mf6_behavior",
        "Brine boundary head computed SEAWAT-style as an equivalent freshwater head (z + p/(rho_f g) = +1.95 m) "
        "instead of the point-water head of the brine (z + p/(rho_b g) = -5.18 m) that BUY expects for a "
        "boundary whose fluid density is given: the sandstone is over-pressured by ~7 m.",
        dict(brine_head="freshwater")),
    "T2_no_elevation_aux": ("mf6_behavior",
        "GHB ELEVATION auxiliary omitted: BUY then takes the boundary-fluid reference elevation as the cell centre "
        "(-77.5 m) instead of the top of the brine sandstone (-90 m) where the point-water head is defined.",
        dict(elev_aux=False)),
    "T3_aux_name_not_buy_species": ("mf6_behavior",
        "Brine TDS put in a GHB auxiliary named TDS (used by SSM) while BUY/VSC look for their species name "
        "CONCENTRATION: BUY treats the boundary fluid as reference-density water and VSC applies no viscosity "
        "correction to the shale conductance.",
        dict(aux_name="TDS")),
    "T4_viscref_default": ("default_values",
        "VSC with DVISCDC in Pa s per g/L but VISCREF left at its default 1.0: the viscosity ratio changes by "
        "only ~2e-4, i.e. no viscosity effect (brine 23 % more viscous than fresh water).",
        dict(vsc="viscref_default")),
    "T5_no_ssm_for_brine": ("missing_ssm",
        "Brine GHB not listed in SSM: MF6 gives unlisted inflows zero concentration without warning, so the "
        "water entering through the shale is fresh.",
        dict(ghb_ssm=False)),
    "T6_top_screen_cell_concentration": ("output_extraction",
        "Pumped TDS read from the top screened cell instead of the flow-weighted average over the screened cells.",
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
