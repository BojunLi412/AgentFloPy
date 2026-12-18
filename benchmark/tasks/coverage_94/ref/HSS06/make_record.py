"""HSS06: the one source of the task text, the record and the key entry.  Run:  python make_record.py"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M
import common as C

TEXT = """I am the dam-safety engineer for Larch Creek Dam, an earthfill embankment on a pervious alluvial foundation with a partial cutoff wall. For the five-yearly safety review I need a steady-state MODFLOW 6 seepage model at normal pool: a coarse model of the valley, and coupled to it a refined model of the dam foundation in which the cutoff wall is resolved. Please build it exactly as described here, so that the results can be set beside our earlier analyses, and report the numbers listed at the end.

Coordinates and units. Metres and days. x points downstream (east), y points north; the origin is the south-west corner of the model area, which is 1,020 m long in x and 840 m wide in y. Elevations are in metres.

Geology. The top of the model is the valley floor at elevation 100.0 m everywhere. Three units: upper alluvium (silty sand) from 100.0 to 88.0 m, lower alluvium (sandy gravel) from 88.0 to 70.0 m, weathered rock from 70.0 to 46.0 m; the base at 46.0 m is impervious. The alluvium fills the valley between y = 120 m and y = 720 m. South of y = 120 m and north of y = 720 m (the abutments) all three units are weathered rock. Hydraulic conductivity, horizontal / vertical: silty sand 2.0 / 0.5 m/d, sandy gravel 12 / 1.2 m/d, weathered rock 0.25 / 0.25 m/d. The foundation stays saturated: treat every layer as confined, with constant transmissivity.

Structures and boundaries.
- Reservoir. The reservoir floor is the top of the model for x < 780 m, across the full width of the model area. Pool level 118.0 m. The floor carries a silt blanket 0.5 m thick with a hydraulic conductivity of 0.0025 m/d; water enters the top model layer through this blanket, driven by the difference between the pool level and the head in that layer.
- Dam. The base of the embankment covers x = 780 to 960 m across the full width and is impervious: no water enters or leaves through the top of the model there.
- Cutoff wall. A plastic-concrete wall below the dam on the vertical plane x = 840 m, from y = 180 m to y = 540 m, from the foundation surface (100.0 m) down to elevation 79.0 m. It is 0.8 m thick and has a hydraulic conductivity of 2e-8 m/s. There is no wall north of y = 540 m, south of y = 180 m or below 79.0 m.
- Pressure-relief trench. A gravel-filled trench runs just beyond the downstream toe along the line x = 990 m, from y = 120 m to y = 720 m, through the full thickness of the alluvium. Its outfalls hold the water level in it at 97.0 m. Represent it as a fixed head of 97.0 m in the cells of the valley model that the trench line crosses, in the upper and the lower alluvium (not in the rock). The trench north of y = 420 m drains to the north outfall, the trench south of y = 420 m to the south outfall.
- Everything else (the outer edges of the model area, the base, the model top downstream of the dam) is a no-flow boundary. There is no recharge.

Grids (keep exactly these).
- Valley model (parent): 3 layers, one per unit; 14 rows and 17 columns of 60 m x 60 m cells. Row 1 is the northernmost row, column 1 the westernmost (upstream) column.
- Dam model (child): it replaces the block of parent cells in rows 2 to 13 and columns 12 to 16, in all three layers. Every parent cell of the block is divided into 5 x 5 cells in plan (12 m x 12 m); parent layers 1 and 2 are each divided into 4 child layers of equal thickness, parent layer 3 is not divided. The child therefore has 9 layers, 60 rows and 25 columns, and its south-west corner is at x = 660 m, y = 60 m.
- Coupling. The two models are solved together in one simulation and are joined along the four sides of the block by a MODFLOW 6 GWF-GWF exchange: every child cell on the outline of the block is connected to each parent cell with which it shares a face. Apply the ghost-node correction to the connections of the child cells whose centres are offset along the face from the centre of the parent cell (ghost node in the parent cell, head interpolated linearly between that parent cell and its neighbour along the face).

What I need (flows in litres per minute, 1 m3 = 1,000 L):
- the total seepage from the reservoir into the ground, over the whole reservoir floor;
- the groundwater inflow to the relief trench north of y = 420 m and south of y = 420 m (two numbers, for the two outfalls);
- the head at three piezometers, each as the simulated head of the model cell that contains the piezometer tip, without interpolation: PZ-A at x = 894 m, y = 414 m, tip elevation 85.75 m (gravel below the downstream shell); PZ-B at x = 714 m, y = 414 m, tip elevation 98.5 m (upper alluvium below the reservoir); PZ-C at x = 810 m, y = 30 m, tip elevation 79.0 m (right abutment).

"""
KEYDESC = [("reservoir_seepage_L_per_min", "total seepage from the reservoir, L/min"),
           ("trench_inflow_north_L_per_min", "groundwater inflow to the trench north of y = 420 m, L/min"),
           ("trench_inflow_south_L_per_min", "groundwater inflow to the trench south of y = 420 m, L/min"),
           ("head_pz_a_m", "head at PZ-A, m"), ("head_pz_b_m", "head at PZ-B, m"), ("head_pz_c_m", "head at PZ-C, m")]
TEXT = TEXT + C.answer_paragraph(KEYDESC)

TRAPS = [
    ("exchange_setup", "The 180 parent cells that the child replaces must be made inactive (IDOMAIN 0); MF6 neither does this nor checks for overlap, and with the block left active both models carry water through the dam area (reservoir seepage and trench inflow about 80 % too high)."),
    ("exchange_setup", "The horizontal exchange connections of parent layers 1 and 2 join one parent cell to four thinner child layers and need IHC = 2 (overlap thickness); with IHC = 1 MF6 combines the transmissivities of the two cells, each with its own full thickness (the whole parent cell for every one of the four connections), so the interface is too conductive and the flows rise by about 7 % (heads at PZ-A and PZ-C fall by 0.6 to 0.8 m)."),
    ("mf6_behavior", "The trench is a fixed head in parent cells that border the child: the CHD budget term of MF6 (listing and budget file) contains only the flow through connections inside its own model, so it shows about 170 L/min instead of about 4,880 L/min; the water that reaches the trench cells through the GWF-GWF exchange has to be taken from the exchange flows (FLOW-JA-FACE-CHD in the listing, or the exchange record of the budget file, cell by cell for the two outfalls)."),
    ("package_geometry", "The reservoir-blanket conductance is leakance times the plan area of the cell, 18 m2/d for a 60 m parent cell but 0.72 m2/d for a 12 m child cell; copying the parent value into the child's 600 reservoir cells raises the seepage by about 40 %."),
    ("package_geometry", "The wall reaches from 100.0 to 79.0 m, which is child layers 1 to 6 (four 3 m layers and two 4.5 m layers); placing it in child layers 1-2 (the parent's layer numbers of the alluvium) or in the upper alluvium only leaves most of the alluvium open (trench south +7 %, PZ-A +0.5 m)."),
    ("default_values", "Vertical conductivity must be entered as K33; if it is left out MF6 uses K33 = K, the silty sand and the gravel become isotropic, and the seepage rises by 4 to 5 % while PZ-B falls by 0.6 m."),
    ("unit_conversion", "The model works in m3/d and the flows are wanted in L/min (multiply by 1000/1440); unconverted values are 44 % too high."),
]

rec = {
    "id": "HSS06", "tier": "H", "split": "test",
    "application": ["dam_seepage", "refinement_multimodel"],
    "models": ["GWF"], "couplings": ["GWF-GWF"],
    "packages": ["NPF", "GNC", "HFB", "GHB", "CHD"],
    "grid": ["DIS", "multilayer"],
    "category": ["steady_flow", "multi_model"],
    "output": ["flux_or_budget", "head"],
    "features": ["coupled_models", "irregular_domain", "heterogeneous", "anisotropic", "mixed_units"],
    "trap_types": [t for t, _ in TRAPS], "traps": [d for _, d in TRAPS],
    "text": TEXT, "keys": list(M.KEYS), "tol": M.TOL,
    "why_unambiguous": ("Both grids, the replaced block, the refinement ratios, every boundary (type, extent by coordinates, level, "
                        "blanket and wall properties), the confined treatment, the split of the trench at y = 420 m and the way a "
                        "piezometer is read (cell value, no interpolation; the three tips are cell centres) are prescribed, so every "
                        "solver builds the same linear model. What stays open moves the keys by less than 0.1 tolerance: ghost nodes "
                        "from flopy's Lgr utility (which corrects parent layer 1 only), explicit or implicit ghost nodes, no ghost "
                        "nodes at all, solver closure. The same site on one uniform 12 m grid without any exchange agrees within 0.41 "
                        "tolerance, and a 3-fold refinement of both grids within 0.44 tolerance."),
}
assert rec["keys"] == [k for k, _ in KEYDESC]
C.write_record(rec)

ans = json.loads((HERE / "answer.json").read_text())
ver = json.loads((HERE / "verify.json").read_text())
traps = sorted((HERE / "traps").glob("trap*.json"))
tr = [json.loads(p.read_text()) for p in traps]
assert len(tr) == len(TRAPS) and all(t["comfortable"] for t in tr)
assert [t["trap_type"] for t in tr] == rec["trap_types"]
verification = (
    f"Steady, linear (all layers confined). Refinement: both grids refined 3 x in x, y, z (parent 20 m / 9 layers, child 4 m / 27 "
    f"layers) moves the keys by at most {ver['refinement_f3']['max_shift_over_tol']} tol. Independent check of every key: one uniform "
    f"12 m, 9-layer grid over the whole valley, no exchange and no ghost nodes (trench inflow then from a complete CHD record), "
    f"agrees within {ver['independent_single_grid']['max_shift_over_tol']} tol; the uniform 4 m grid within "
    f"{ver['independent_single_grid_f3']['max_shift_over_tol']} tol. Water balance: reservoir seepage minus trench north minus trench "
    f"south = {ver['water_balance']['reservoir_minus_trench_L_per_min']:.1e} L/min; the two flows recomputed from the listing files "
    f"(GHB of both models; CHD + FLOW-JA-FACE-CHD of the parent) match (selfcheck.py). Open choices: ghost nodes from flopy Lgr "
    f"{ver['open_choices']['ghost_nodes_from_flopy_Lgr']['max_shift_over_tol']} tol, explicit ghost nodes "
    f"{ver['open_choices']['ghost_nodes_explicit']['max_shift_over_tol']} tol, no ghost nodes "
    f"{ver['open_choices']['no_ghost_nodes']['max_shift_over_tol']} tol, looser IMS closure "
    f"{ver['open_choices']['default_ims_closure']['max_shift_over_tol']} tol. States: heads between 97.0 and 118.0 m, budget "
    f"discrepancy 0.00 % in both models, every trench cell gains water. Traps (max shift/tol): "
    + ", ".join(f"{t['name']} {t['max_shift_over_tol']:.1f}" for t in tr) + ". Index sets rebuilt from the text in selfcheck.py.")
C.write_key("HSS06", {"answer": ans, "verification": verification, "runtime_s": 2})
print(len(TEXT.split()), "words;", "min trap margin", min(t["max_shift_over_tol"] for t in tr))
