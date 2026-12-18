"""HTR03 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps

HERE = Path(__file__).resolve().parent
TOL = {"time_influent_below_5ug_yr": ["rel", 0.05], "influent_pce_2yr_ug_per_L": ["rel", 0.06],
       "pce_mass_removed_5yr_kg": ["rel", 0.04]}
TRAPS = {
    # porosities entered per aquifer volume (MST 0.15, IST 0.18) instead of per domain volume
    "t1_porosity_aquifer_basis": {"por_m": m.THETA_M, "por_im": m.THETA_T - m.THETA_M},
    # overall bulk density 1750 kg/m3 used for both domains instead of per-domain values (1950 / 1450)
    "t2_bulk_density_not_per_domain": {"rhob_m": m.RHOB_ALL, "rhob_im": m.RHOB_ALL},
    # immobile domain left at default CIM = 0 (and hence no immobile sorbed mass)
    "t3_cim_default_zero": {"cim_eq": False},
    # combined influent taken as the arithmetic mean of the two wells
    "t4_influent_unweighted_mean": {"blend": "arith"},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
