"""MTR03 trap runs (each differs from the reference in one setting only)."""
import json
from pathlib import Path
import model as m
from trcommon import run_traps, YEAR

HERE = Path(__file__).resolve().parent
TOL = {"time_to_mcl_5ug_yr": ["rel", 0.06], "tce_pumped_3yr_ug_per_L": ["rel", 0.10]}
TRAPS = {
    # porosities entered on the aquifer-volume basis (MST 0.12, IST 0.18) instead of per-domain basis
    "t1_porosity_aquifer_basis": {"por_m": m.THETA_M, "por_im": m.THETA_T - m.THETA_M},
    # alpha (per unit immobile water) entered directly as ZETAIM (per unit aquifer volume)
    "t2_zeta_equals_alpha": {"zeta": m.ALPHA_YR / YEAR},
    # immobile domain left at the default CIM = 0 instead of equilibrium with the plume
    "t3_cim_default_zero": {"cim_eq": False},
}
if __name__ == "__main__":
    print(json.dumps(run_traps(HERE, m.run, TRAPS, TOL), indent=2))
