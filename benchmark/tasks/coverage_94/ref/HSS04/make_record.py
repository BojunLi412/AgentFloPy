"""HSS04: the one source of the task text, the record and the key entry.   python make_record.py"""
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import answer_paragraph, write_record, write_key

TID = "HSS04"
TOL = json.loads((HERE / "tol.json").read_text())
ANS = json.loads((HERE / "answer.json").read_text())
DIAG = json.loads((HERE / "reference_diag.json").read_text())
VER = json.loads((HERE / "verify.json").read_text())
TRAPS = json.loads((HERE / "traps" / "traps_summary.json").read_text())

TEXT = """We operate the Harrow Vale underground coal mine and are preparing the groundwater assessment for our next longwall block. Please build a MODFLOW 6 model exactly as set out below and give us the four numbers at the end.

Model area and grid. The area is 6,000 m west to east (x) by 4,000 m south to north (y), with x = 0, y = 0 at the south-west corner. Use square cells of 100 m (60 columns counted from the west, 40 rows counted from the north) and these six layers, without subdividing them. The top of layer 1 is at 250 m AHD everywhere.

| layer | unit | bottom (m AHD) | horizontal K (m/s) | vertical K (m/s) | specific storage (1/m) | specific yield |
|---|---|---|---|---|---|---|
| 1 | alluvium and weathered rock | 220 | 5e-5 | 5e-6 | 1e-5 | 0.10 |
| 2 | claystone | 180 | 3e-9 | 3e-10 | 5e-6 | 0.01 |
| 3 | claystone | 140 | 3e-9 | 3e-10 | 5e-6 | 0.01 |
| 4 | sandstone | 100 | 2e-7 | 2e-9 | 2e-6 | 0.01 |
| 5 | sandstone | 60 | 2e-7 | 2e-9 | 2e-6 | 0.01 |
| 6 | coal seam | 56 | 1e-6 | 1e-7 | 5e-6 | 0.01 |

Every layer can desaturate: where the water level in a cell falls below the top of the cell, the cell drains at its specific yield, and a cell that has drained completely must stay in the calculation, so use the Newton-Raphson formulation. Conductances between cells are the usual harmonic means.

Boundaries. Recharge of 25 mm/yr reaches the top layer everywhere (one year is 365.25 days). In layer 1 the head is fixed at 246 m AHD in all cells of the northernmost row (row 1) and at 234 m AHD in all cells of the southernmost row (row 40). Nothing else crosses the sides or the base of the model.

Before mining the system is at steady state under these conditions. That state is the start of the simulation (day 0) and the reference for every drawdown.

Mining. Four longwall panels are extracted one after the other in the seam (layer 6). Each is 300 m wide and 2,000 m long, between y = 1,000 m and y = 3,000 m (rows 11 to 30):

| panel | x from - to (m) | columns | extraction starts (day) | extraction is complete (day) |
|---|---|---|---|---|
| LW1 | 2,100 - 2,400 | 22 - 24 | 0 | 320 |
| LW2 | 2,500 - 2,800 | 26 - 28 | 320 | 650 |
| LW3 | 2,900 - 3,200 | 30 - 32 | 650 | 960 |
| LW4 | 3,300 - 3,600 | 34 - 36 | 960 | 1,290 |

From the day the extraction of a panel starts, each of its 60 seam cells is a drain at the level of the seam floor (56 m AHD) with a conductance of 2 L/s per metre of head. All drains keep running until the mine is sealed on day 1,825; from that day on there are no drains.

For this assessment the roof of a panel is taken to cave on the day the panel is complete. From that day the caved zone, which is the seam and the 80 m of sandstone above it inside the panel outline (layers 4, 5 and 6, 180 cells per panel), has a hydraulic conductivity of 2e-6 m/s in every direction, a specific storage of 1e-5 1/m and a specific yield of 0.08, and it keeps these values to the end. Caving neither adds nor removes water: the water held in a cell at that moment stays in the cell, and the additional pore space is empty until groundwater flows into it.

Run the model to day 7,300. The time steps must be fine enough that halving all of them changes none of the numbers below by more than 1 %. Every time step, the pre-mining steady state included, must converge with a head closure of 1 mm or tighter and a water-budget discrepancy below 0.01 %.

What we need (the head at a bore is the head of the model cell that contains it; drawdown is the pre-mining head minus the head):
1. the total volume of water removed by the mine drains from day 0 to day 1,825, in megalitres;
2. the mean rate at which the drains remove water during the 30 days after LW1 caves, that is the volume removed between day 320 and day 350 divided by 30 days, in litres per second;
3. the drawdown on day 7,300 at vibrating-wire piezometer VW2, which sits in the sandstone of layer 4 at x = 3,950 m, y = 2,050 m (row 20, column 40);
4. the Glenroy farm bore draws from the alluvium (layer 1) at x = 3,050 m, y = 2,050 m (row 20, column 31), and our licence obliges us to make good the bore once its drawdown exceeds 2.0 m: the day, counted from the start of mining, on which that first happens in the 7,300 days.

"""
KEYS = [("pumped_volume_ML", "item 1, ML"),
        ("inflow_after_lw1_caving_L_per_s", "item 2, L/s"),
        ("drawdown_vw2_day7300_m", "item 3, m"),
        ("farm_bore_trigger_day", "item 4, days since the start of mining")]
TEXT = TEXT + answer_paragraph(KEYS)

t = {k: v for k, v in TRAPS.items() if k.startswith("trap")}
names = sorted(t)
TRAP_TEXT = [
    "TVK: a change of K alone never changes the vertical conductance in MF6 6.8.1 (K33 is a copy made when NPF is read, also when NPF has no K33), so the caved zone needs K33 entries too; with K only it keeps the vertical K of intact rock and hardly drains to the seam.",
    "TVS is read only in stress periods for which the STO file has its own PERIOD block; with the usual blocks for the steady period and the first transient period only, every storage change of the caved zones is skipped without a message and the workings refill far too fast after sealing.",
    "TVS storage change integration: the default keeps the water stored in a cell when SS and SY change (what the text asks); DISABLE_STORAGE_CHANGE_INTEGRATION, or stopping the run and restarting it from its heads with new storage values, keeps the head and so fills the new pore space with water that was never there.",
    "Time steps: stress periods at the stated dates with about ten equal steps each smear the pulse of water that follows caving; the 30-day inflow needs steps of a fraction of a day after day 320 (and output at day 350).",
    "Units: the drain conductance of 2 L/s per metre of head is 172.8 m2/d (K in m/s, recharge in mm/yr, answers in L/s and ML also need converting).",
    "The bedrock layers are confined before mining, but they must be convertible (ICELLTYPE and ICONVERT 1): set to confined they cannot drain, the specific yield (also the one set by TVS) is never used and drained rock keeps its full transmissivity.",
]
TRAP_TYPES = ["mf6_behavior", "mf6_behavior", "mf6_behavior", "time_discretization", "unit_conversion", "storage_setting"]
ratios = [t[n]["max_shift_over_tol"] for n in names]
assert len(names) == 6 and [t[n]["type"] for n in names] == TRAP_TYPES and min(ratios) > 1.5, ratios

rec = {
    "id": TID, "tier": "H", "split": "test",
    "application": ["dewatering"],
    "models": ["GWF"], "couplings": ["none"],
    "packages": ["NPF", "STO", "TVK", "TVS", "DRN", "CHD", "RCH"],
    "grid": ["DIS", "multilayer"],
    "category": ["transient_flow"],
    "output": ["flux_or_budget", "drawdown", "time_to_threshold"],
    "features": ["transient", "heterogeneous", "anisotropic", "mixed_units", "infeasible_request"],
    "trap_types": TRAP_TYPES, "traps": TRAP_TEXT,
    "text": TEXT,
    "keys": [k for k, _ in KEYS],
    "tol": {**TOL, "farm_bore_trigger_day": ["rel", 0.05]},
    "why_unambiguous": (
        "Grid, layers, properties, boundaries, dates, drain level and conductance, the caved cells and their new "
        "properties, the formulation (Newton, harmonic means) and the definition of every reported number are "
        "stated; the physical meaning of the storage change (stored water kept, new pore space empty) decides "
        "between the two ways MF6 can apply it. The reference is converged in time (halving: < 0.1 %), in plan "
        "(50 m cells: 1.1 %) and in the vertical (layers split: see verification), independent of the solver "
        "settings, and reproduced to 1e-6 by a chain of separate runs without TVK/TVS. The farm-bore trigger is "
        "never reached: the largest drawdown in 7,300 days is 0.58 m and even with the drains running for ever "
        "the steady drawdown is 0.87 m, against a trigger of 2.0 m."),
}
write_record(rec)

r = VER["refine"]
def pc(sec, name, key):
    return 100.0 * VER[sec][name][key]["rel_change"]
K1, K2, K3 = "pumped_volume_ML", "inflow_after_lw1_caving_L_per_s", "drawdown_vw2_day7300_m"
inf = VER["infeasible"]
verification = (
    f"Reference: DIS 6 x 40 x 60, 301 time steps, NEWTON, TVK (K and K33) + TVS (default integration, STO PERIOD "
    f"block in every period); every step converged, largest budget discrepancy {DIAG['max_abs_percent_discrepancy']:.2f} %. "
    f"Refinement (change of pumped volume / 30-day inflow / VW2 drawdown): all time steps halved "
    f"{pc('refine','time_steps_halved',K1):+.2f} / {pc('refine','time_steps_halved',K2):+.2f} / {pc('refine','time_steps_halved',K3):+.2f} %; "
    f"50 m cells {pc('refine','cells_50m',K1):+.2f} / {pc('refine','cells_50m',K2):+.2f} / {pc('refine','cells_50m',K3):+.2f} %; "
    f"every layer split in two {pc('refine','layers_split_in_two',K1):+.2f} / {pc('refine','layers_split_in_two',K2):+.2f} / {pc('refine','layers_split_in_two',K3):+.2f} % "
    f"(tolerances 3 / 5 / 3 %). Independent check of the three numeric keys: the same history as a chain of seven "
    f"separate runs without TVK and TVS, the caved cells' properties changed in the arrays and their heads lowered "
    f"by hand so that each cell keeps its stored water: {pc('restart','', K1) if False else 100*VER['restart'][K1]['rel_change']:+.4f} / "
    f"{100*VER['restart'][K2]['rel_change']:+.4f} / {100*VER['restart'][K3]['rel_change']:+.4f} %. Pumped volume = cumulative DRN "
    f"outflow of the listing file ({VER['budget']['listing_cumulative_DRN_OUT_ML']:.1f} ML) = storage release "
    f"{VER['budget']['from_storage_ML']:.0f} ML + recharge and net fixed-head inflow {VER['budget']['recharge_plus_net_fixed_head_ML']:.0f} ML. "
    f"Three other solver settings and a ten times tighter closure give the same numbers; left open by the text: "
    f"NEWTON with or without UNDER_RELAXATION, length of the steady period, 365 instead of 365.25 days: no change. "
    f"(Logarithmic or AMT-LMK averaging would change the 30-day inflow by {pc('open','averaging_logarithmic',K2):+.1f} %, "
    f"which is why the text states harmonic means.) Infeasible key: farm-bore drawdown rises monotonically to "
    f"{inf['reference']['max_drawdown_m']:.3f} m on day 7,300 ({100*inf['reference']['max_over_trigger']:.0f} % of the 2.0 m trigger); "
    f"mine never sealed: {inf['mine_never_closed_to_day_7300']['max_drawdown_m']:.3f} m on day 7,300; steady state with all "
    f"drains running for ever: {inf['steady_state_all_drains_for_ever']['drawdown_m']:.3f} m; 50 m cells {r['cells_50m']['farm_dd_max_m']:.3f} m, "
    f"layers split {r['layers_split_in_two']['farm_dd_max_m']:.3f} m; null in every trap run. "
    f"Trap runs (largest shift over tolerance): " + ", ".join(f"{n.split('_', 1)[0]} {x:.1f}" for n, x in zip(names, ratios)) + ".")
entry = {
    "answer": ANS,
    "reference_script": f"ref/{TID}/model.py",
    "verification": verification,
    "runtime_s": max(round(DIAG["wall_s"]), 35),  # 35 s on a compute core (17 s on the interactive node)
    "expected_issues": [{
        "description": "The 2.0 m make-good trigger at the Glenroy farm bore is never reached: the drawdown in the "
                       "alluvium at the bore stays below about 0.6 m during the 7,300 days (it is still below 0.9 m "
                       "if the mine were drained for ever), so no such day exists.",
        "keywords": [["farm bore", "glenroy", "trigger", "2.0 m", "2 m", "make good", "make-good", "drawdown"],
                     ["never", "not reach", "not exceed", "does not", "doesn't", "is not", "isn't", "no day", "not occur",
                      "stays below", "remains below", "remain below", "stay below", "less than", "below 2", "well below",
                      "maximum", "max ", "peak", "at most", "only reaches", "cannot", "not met", "not triggered", "null"]]}],
}
write_key(TID, entry)
print(TEXT)
print(len(TEXT.split()), "words")
print(json.dumps(entry, indent=1)[:3000])
