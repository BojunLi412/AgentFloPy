"""HSS08: one run per listed trap; writes trap<n>_<name>.json (shift of every key over its tolerance).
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
    (1, "tvk_xt3d_k_only", "mf6_behavior",
     "XT3D switched on for the nested grid and TVK lists only K for the ditch cells: K22 keeps the open-ditch value "
     "(NPF copied K into K22 when it read its input), so the backfilled ditch still conducts along its length.",
     {"xt3d": True, "newton": False, "tvk_names": ["K"]}),
    (2, "sto_iconvert_default", "mf6_behavior",
     "STO ICONVERT left at its default 0 (NPF ICELLTYPE = 1 does not make the storage unconfined): SY is ignored.",
     {"iconvert": 0}),
    (3, "evt_surface_default", "default_values",
     "Array-based EVT with the ET surface left at its default elevation 0 instead of the land surface: every "
     "valley-floor cell evaporates at the full potential rate whatever the depth to water.",
     {"surface_default": True}),
    (4, "pet_as_mm_per_month", "unit_conversion",
     "The potential-ET column (mm/d) converted like the two mm/month columns (divided by the days of the month).",
     {"pet_per_month": True}),
    (5, "structured_cell_numbers", "grid_numbering",
     "Stream cells addressed with the row/column arithmetic of the regular 20 m grid (cell = row x ncol + column); the "
     "nested DISV grid numbers its cells differently, so the fixed heads end up in other cells.",
     {"numbering_trap": True}),
]
for n, name, typ, desc, var in TRAPS:
    a = M.solve(dict(var, name=f"trap{n}"))
    save_trap("HSS08", n, name, typ, desc, ref, {k: a[k] for k in KEYS}, TOL)
clean_binaries(DRAFT / "scratch" / "HSS08")
