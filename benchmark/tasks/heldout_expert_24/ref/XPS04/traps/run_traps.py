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
    "T1_mwe_temperature_keyword": ("mf6_behavior",
        "Injection temperature written as MWE 'TEMPERATURE 60' instead of 'RATE 60'. For an active (non-constant) "
        "well MF6 ignores TEMPERATURE; the injected water then enters with the default RATE of 0 C.",
        dict(mwe_setting="TEMPERATURE")),
    "T2_maw_without_energy_source": ("missing_ssm",
        "MAW used for the injection but no MWE package and no SSM entry for it in the GWE model: MF6 gives the "
        "unlisted inflow zero temperature without any warning.",
        dict(mwe_setting="none")),
    "T3_vsc_species_name": ("mf6_behavior",
        "VSC THERMAL_FORMULATION NONLINEAR with the temperature species given another AUXSPECIESNAME ('TEMP') and "
        "no TEMPERATURE_SPECIES_NAME: the nonlinear law is only applied to the species named like "
        "TEMPERATURE_SPECIES_NAME (default TEMPERATURE); the species silently gets the linear law with DVISCDC=0, "
        "i.e. no viscosity change (the listing still reports the nonlinear formulation).",
        dict(vsc="species_name_TEMP")),
    "T4_maw_fluid_density_missing": ("mf6_behavior",
        "Injection temperature given to GWE (MWE RATE) but the MAW has no auxiliary carrying the well-bore fluid "
        "temperature (aux named like the BUY species, or DENSITY): BUY then treats the hot well-bore column as "
        "15 C reference water and the MAW head (point-water level of the well-bore fluid) is too low.",
        dict(maw_aux=False)),
    "T5_thermal_conductivity_W": ("unit_conversion",
        "Thermal conductivities entered in W/m/C (0.58, 2.6) in a model whose time unit is days (needs J/d/m/C, "
        "x 86,400): conduction into the cap shale is ~86,400 times too weak.",
        dict(ktw_units="W")),
    "T6_cell_head_for_well": ("cell_vs_wellbore",
        "Injection-well head reported as the head of the GWF cell containing the well instead of the MAW head "
        "(which includes the skin and well-bore losses).",
        dict(report_head="cell")),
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
