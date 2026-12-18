"""HSS06 trap runs: one variant per listed trap, shift of every key over its tolerance -> trap<n>_<name>.json.
Run:  python run_traps.py   (about 10 s)"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import model as M
import common as C

ws = C.scratch("HSS06", "traps")
ref = M.solve({}, ws); ref.pop("_info")
TRAPS = [
    (1, "parent_cells_left_active", "exchange_setup", {"parent_active": 1},
     "The 180 parent cells that the child replaces are not made inactive (IDOMAIN stays 1): both models carry water "
     "through the dam area, the parent copy without a cutoff wall."),
    (2, "ihc_1_on_split_layers", "exchange_setup", {"ihc1": 1},
     "All horizontal exchange connections entered with IHC = 1 although every parent layer of the alluvium meets four "
     "child layers: MF6 then combines the transmissivities of the two cells, each with its own full thickness, instead of using the overlap."),
    (3, "trench_from_chd_budget", "mf6_behavior", {"trench_chd_budget_only": 1},
     "Trench inflow read from the CHD budget (listing or budget file) of the parent model: MF6 counts there only the "
     "flow through connections inside the model, not what the trench cells receive through the GWF-GWF exchange."),
    (4, "blanket_conductance_not_scaled", "package_geometry", {"ghb_cond_parent": 1},
     "The reservoir-floor conductance of a parent cell (leakance x 3600 m2) used unchanged for the 144 m2 child cells."),
    (5, "wall_in_child_layers_1_2", "package_geometry", {"wall_layers": [0, 1]},
     "The wall placed in child layers 1-2 (the parent's layer numbers of the alluvium) instead of child layers 1-6 "
     "(surface to 79 m)."),
    (6, "k33_not_given", "default_values", {"no_k33": 1},
     "Vertical K not entered: MF6 then uses K33 = K (isotropic sand and gravel)."),
    (7, "flows_in_m3_per_d", "unit_conversion", {"m3_per_d": 1},
     "Flows reported in the model unit m3/d instead of L/min (factor 1.44)."),
]
EXTRA = [("wall_upper_alluvium_only", {"wall_layers": [0, 1, 2, 3]}), ("wall_full_alluvium", {"wall_layers": list(range(8))}),
         ("wall_mirrored_in_y", {"y_wall": (300.0, 660.0)}), ("no_wall", {"no_wall": 1}),
         ("seepage_parent_only", {"seepage_parent_only": 1})]
for n, name, typ, v, desc in TRAPS:
    a = M.solve(v, ws); a.pop("_info")
    C.save_trap("HSS06", n, name, typ, desc, ref, a, M.TOL)
print("--- other wrong setups (not listed as traps) ---")
for name, v in EXTRA:
    a = M.solve(v, ws); a.pop("_info")
    s = C.shifts(ref, a, M.TOL)
    print(f"{name:26s}", " ".join(f"{x['value']:.2f}({x['ratio']:.1f})" for x in s.values()))
C.clean_binaries(ws)
