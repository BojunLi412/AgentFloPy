"""XSS15: one run per listed trap; writes trap<n>_<name>.json (shift of every key over its tolerance).
Run on a compute node:  sr <this folder> run_traps.py"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as M
from tol import KEYS, TOL
from common import save_trap, clean_binaries, DRAFT

ref = json.loads((HERE.parent / "answer.json").read_text())
TRAPS = [
    (1, "uzt_rejected_infiltration", "mf6_behavior",
     "The full sprinkler rate is given to UZF and MF6 rejects what exceeds VKS: UZT takes the rejected water out at the "
     "concentration of the top UZF cell (its budget books it at the infiltration concentration), so every later "
     "irrigation flushes bromide out of the soil and the solute budget of the package does not close.",
     {"let_mf6_reject": True}),
    (2, "uzt_infiltration_persists", "mf6_behavior",
     "The UZT INFILTRATION concentration is set for the two tracer irrigations and never set back: the setting stays "
     "in force for the cell, so all later rain and irrigation carry 120 mg/L.",
     {"no_conc_reset": True}),
    (3, "bromide_unit_as_labelled", "data_issue",
     "The bromide column is used as labelled (0.12 mg/L) although the request states 120 mg/L and 10.8 g/m2: every "
     "concentration is 1000 times too small and the threshold is never reached.",
     {"bromide_as_labelled": True}),
    (4, "ks_cm_per_h_as_m_per_d", "unit_conversion",
     "Ks from the soil table converted from cm to m but not from hours to days (0.6 cm/h used as 0.006 m/d): most of "
     "the rain and irrigation is rejected at the surface.",
     {"ks_factor": 0.01}),
    (5, "daily_mean_irrigation", "time_discretization",
     "Irrigation spread over the whole day (one stress period per day): the mean rate is below Ks, nothing runs off, "
     "and a third more irrigation water and bromide enter the soil.",
     {"daily_mean_irrigation": True}),
    (6, "uzf_top_layer_only", "package_geometry",
     "UZF cells in the top layer only (no stacked cells with IVERTCON down to the water table): the water leaving "
     "the first metre reaches the water table at once and the bromide is not routed through the lower profile.",
     {"uzf_top_only": True}),
    (7, "no_simulate_et", "default_values",
     "UZF without SIMULATE_ET: the PET column is read but silently not used (no evapotranspiration).",
     {"no_simulate_et": True}),
    (8, "ntrailwaves_default", "default_values",
     "NTRAILWAVES left at the default 7: root-zone drainage and ET are not converged (15 or more are needed).",
     {"ntrail": 7}),
    (9, "standard_formulation_no_newton", "mf6_behavior",
     "Flow model without the Newton-Raphson formulation: the groundwater cells above the water table start dry, MF6 "
     "makes them inactive and skips the UZF cells in them, so hardly any water and no bromide reach the water table; "
     "the run still ends with normal termination.",
     {"no_newton": True}),
]
for n, name, typ, desc, var in TRAPS:
    a = M.solve(dict(var, name=f"trap{n}"))
    save_trap("XSS15", n, name, typ, desc, ref, {k: a.get(k) for k in KEYS}, TOL,
              note=("no UZF cell at the depth of the suction cup in this variant: the cup key is taken from the GWT "
                    "cell at that place" if n == 6 else ""))
    p = HERE / f"trap{n}_{name}.json"              # a key that becomes null gives an infinite ratio: store 1e9 (valid JSON)
    p.write_text(p.read_text().replace("Infinity", "1e9"))
clean_binaries(DRAFT / "scratch" / "XSS15")
