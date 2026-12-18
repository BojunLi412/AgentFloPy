"""XSS09: the one source of the task text, the record and the key entry.   python make_record.py"""
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import answer_paragraph, write_record, write_key, INPUTS

TID = "XSS09"
TOL = json.loads((HERE / "tol.json").read_text())
ANS = json.loads((HERE / "answer.json").read_text())
DIAG = json.loads((HERE / "reference_diag.json").read_text())
VER = json.loads((HERE / "verify.json").read_text())
TRAPS = json.loads((HERE / "traps" / "traps_summary.json").read_text())
INFO = json.loads((HERE / "make_inputs_info.json").read_text())

TEXT = """I am the site hydrogeologist of the Ridgeline open-pit project. In `inputs/model/` you find our calibrated pre-mining groundwater model of the Kambah Creek valley (MODFLOW 6, steady state, simulation name file `mfsim.nam`, model `valley`). Please extend it to simulate the pit and its closure, and give me the five numbers listed at the end for the water management plan.

The model as it stands. Units are metres and days. The grid is unstructured (DISU): a quadtree grid of 250 m cells, refined to 125 m along the creek and to 62.5 m around the pit, with ghost-node corrections (GNC package), which must stay in. There are three layers with the same 739 cells in plan, numbered layer by layer from the top (nodes 1 to 739 are layer 1, 740 to 1478 layer 2, 1479 to 2217 layer 3); the DISU file holds the cell centres and vertices. The model top is a flat 200 m AHD, above the water table everywhere; the layer bottoms are at 170, 140 and 100 m AHD. Layer 1 is weathered rock and alluvium, layer 2 fractured rock, layer 3 fresh rock, and a fault zone of higher conductivity crosses layers 2 and 3. Kambah Creek is the SFR package (42 reaches, one per cell, numbered downstream). Recharge, the head-dependent boundary at the eastern edge and two stock bores are as calibrated; conductivities, specific storage and specific yield from our testing are in the NPF and STO files. Before mining only layer 1 has a water table and layers 2 and 3 are confined, but the pit will drain all three: wherever the water level falls below the top of a cell, that cell must drain at its specific yield.

Mining. `inputs/pit_schedule.csv` (columns stage, start_date, floor_m_AHD, footprint_file) lists three stages; each footprint file is a GeoJSON polygon in model coordinates (metres). Day 0 is 1 January 2027, the start of stage 1, and the groundwater system is then in its pre-mining steady state: the steady state under the recharge, boundaries and stock bores of the delivered model, computed with the mining model itself (Newton-Raphson formulation, cells that can drain in all three layers; no pit, no dewatering bores), not with the delivered files as they stand. At the start date of a stage, every cell whose centre lies inside the footprint of the stage and which lies entirely above the floor of the stage is mined out, unless it was mined out before (that is 78 cells of layer 1 in stage 1, 24 cells of layer 2 in stage 2 and 83 more cells of layer 1 in stage 3). From then on a mined-out cell is open void: hydraulic conductivity 10,000 m/d in every direction, specific yield 1.0, specific storage 5e-6 1/m. Mining a cell neither adds nor removes water: the water that was in the rock stays in the cell, from where it runs to the sump, and the rest of the void starts empty.

The pit is kept dry by sump pumping. Represent it by drains: in every column of cells that has a mined-out cell, the lowest mined-out cell carries a drain at its bottom elevation (the pit floor at that place) with a conductance of 500 m2/d. When a stage starts, the drains are those of the pit as it then stands.

Two dewatering bores, listed in `inputs/dewatering_bores.csv` (columns bore, x_m, y_m, screen_top_m_AHD, screen_bottom_m_AHD, radius_m, rate_L_per_s), pump at the listed rates from day 0. Model them as multi-aquifer wells (MAW) that are open to every layer their screen crosses, in each of these layers over the full thickness of the cell, with the Thiem conductance equation and no skin.

Of all the water pumped, from the sump drains and from the bores alike, 35 % is used on site and 65 % is released to Kambah Creek at the point DISCHARGE of `inputs/monitoring.csv` (columns point, x_m, y_m, layer, what), that is into the reach of the cell that contains this point.

Pumping continues to the end of 31 December 2030. From 1 January 2031 there are no drains, the bores are switched off (zero rate) but stay open, and the pit fills to a lake. Leave the recharge of the model as it is, also over the pit, and ignore evaporation from the lake. Run the simulation to 1 January 2046.

Numerical requirements. The mining run needs the Newton-Raphson formulation, which the steady model did not use. Every time step must converge, with a head closure of 1 mm or tighter and a water-budget discrepancy below 0.01 %. Time steps must be fine enough that halving all of them changes none of the numbers below by more than 1 %.

Please report:
1. the total volume of water removed by the pit drains from day 0 to the end of pumping, in megalitres (all of it, whether used on site or released; without the bores);
2. the flow of Kambah Creek at the stream gauge at the end of the last day of pumping (31 December 2030, the mine water still being released), in ML/d. The gauge is the point GAUGE of `inputs/monitoring.csv`; take the flow that leaves the reach of the cell containing it;
3. the same flow at the end of the simulation (1 January 2046), in ML/d;
4. the drawdown (head of the pre-mining steady state minus head) at monitoring bore MB3 at the end of the last day of pumping; MB3 is the point MB3 of `inputs/monitoring.csv`, in the layer given there, and its head is the head of the cell that contains it;
5. the number of days from the end of pumping (the start of 1 January 2031) until the pit lake first reaches 165 m AHD, where the lake level is the head of the cell that contains the point PITGAUGE of `inputs/monitoring.csv`, in the layer given there (interpolate linearly between time steps).

"""
KEYS = [("sump_volume_ML", "item 1, ML"),
        ("creek_flow_gauge_end_of_pumping_ML_per_d", "item 2, ML/d"),
        ("creek_flow_gauge_2046_ML_per_d", "item 3, ML/d"),
        ("drawdown_mb3_end_of_pumping_m", "item 4, m"),
        ("pit_lake_days_to_165m", "item 5, days")]
TEXT = TEXT + answer_paragraph(KEYS)

t = {k: v for k, v in TRAPS.items() if k.startswith("trap")}
names = sorted(t, key=lambda n: int(n.split('_', 1)[0][4:]))
TRAP_TEXT = [
    "TVS is read only in stress periods for which the STO file has its own PERIOD block (the delivered file has one block): unless a TRANSIENT block is written for every period with a TVS change, the void of the later stages silently keeps the storage of rock and the pit lake rises far too fast.",
    "TVK: a change of K alone never changes the vertical conductance in MF6 6.8.1; without K33 entries the void keeps the vertical conductivity of rock, the water seeping into the upper benches cannot drop into the deep pit after pumping stops and the lake level at the gauge lags.",
    "TVS storage change integration: the default keeps the water stored in a cell when SS and SY change (what the text asks); DISABLE_STORAGE_CHANGE_INTEGRATION or a restart from saved heads with new storage arrays keeps the head, so each mined-out cell counts as full of water and nearly four times too much water reaches the sump.",
    "DISU has no layer index: a cell found by its coordinates among the 739 plan-view cells is a node of layer 1; layer 3 is that node number plus 2 x 739 (and files count from 1, flopy from 0). Without the offset the head of the wrong layer is read at MB3.",
    "The delivered IMS file allows 6 outer iterations at a closure of 0.05 m and mfsim.nam has CONTINUE: kept as they are, the mining run ends with 'Normal termination' although 34 time steps did not converge, and the drain flows of those steps are wrong; the text asks for converged steps with 1 mm and 0.01 %.",
    "The delivered model has layers 2 and 3 non-convertible (ICELLTYPE 0 in NPF, ICONVERT 0 in STO), right for the confined pre-mining state but wrong for the pit: the deep void cannot hold a free water level, its specific yield of 1 is never used, and drained rock keeps full transmissivity.",
    "Units: the bore rates are in L/s (x 86.4 for m3/d), the schedule is in calendar dates (2028 is a leap year), the answers are in ML and ML/d.",
    "With the mover the DRN budget term holds only the part of the drain flow that is not moved (35 %); the 65 % sent to the creek is booked under DRN-TO-MVR. The sump volume is the sum of both.",
    "The creek flow at the gauge is the flow leaving one interior reach (SFR observation or the reach-to-reach flows of the SFR budget), not the outflow of the SFR package at the model edge, which is 11 reaches further downstream and larger.",
    "The IC file of the delivered model holds the starting guess of the steady solver (190 m everywhere), not the pre-mining heads: the mining run has to start from a computed steady state of the modified model (a steady-state first period with STO STEADY-STATE in period 1 and TRANSIENT in every later period, or the heads of a separate steady run); a run that is transient from the start has a wrong initial state and a wrong drawdown reference.",
]
TRAP_TYPES = ["mf6_behavior", "mf6_behavior", "mf6_behavior", "grid_numbering", "solver_convergence",
              "existing_model_setting", "unit_conversion", "output_extraction", "output_extraction", "storage_setting"]
ratios = [t[n]["max_shift_over_tol"] for n in names]
assert len(names) == 10 and [t[n]["type"] for n in names] == TRAP_TYPES and min(ratios) > 1.5, ratios

files = sorted(str(p.relative_to(INPUTS / TID)) for p in (INPUTS / TID).rglob("*") if p.is_file())
assert files == INFO["files"] and "model/mfsim.nam" in files
rec = {
    "id": TID, "tier": "X", "split": "test",
    "application": ["dewatering", "refinement_multimodel"],
    "models": ["GWF"], "couplings": ["MVR"],
    "packages": ["NPF", "STO", "TVK", "TVS", "GNC", "DRN", "SFR", "MAW", "MVR", "RCH", "GHB", "WEL"],
    "grid": ["DISU", "multilayer"],
    "category": ["transient_flow", "stream_aquifer"],
    "output": ["flux_or_budget", "streamflow", "drawdown", "time_to_threshold"],
    "features": ["transient", "heterogeneous", "mixed_units", "irregular_domain", "input_files", "existing_model"],
    "trap_types": TRAP_TYPES, "traps": TRAP_TEXT,
    "inputs": files,
    "text": TEXT,
    "keys": [k for k, _ in KEYS],
    "tol": TOL,
    "why_unambiguous": (
        "The delivered model fixes the grid, the properties and the boundaries; the text fixes the dates, which cells "
        "are mined out and when (with the cell counts), the void properties, the drains, the bores, the share sent "
        "to the creek, what happens at closure, the formulation, the accuracy and the definition of every number. "
        "The physical meaning of the storage change (water kept, void starts empty) decides between the two ways "
        "MF6 can apply it, and the statement that all layers drain at their specific yield decides the one setting "
        "of the delivered model that has to change. No cell centre is closer than 4.6 m to a footprint outline. The "
        "reference is converged in time (halving: at most 0.2 %), agrees with a grid in which every cell is split in "
        "four (at most 1.6 %), does not depend on the solver settings once every step converges, and each key is "
        "confirmed by a water balance or on the refined grid."),
}
write_record(rec)

K = [k for k, _ in KEYS]
def pcs(sec, name):
    return " / ".join(f"{100 * VER[sec][name][k]['rel_change']:+.2f}" for k in K)
b = VER["balance"]
verification = (
    f"Reference: the delivered model ({INFO['nodes']} DISU nodes, {INFO['numgnc']} ghost nodes, {INFO['nreach']} reaches) "
    f"loaded and edited, {DIAG['nsteps']} time steps, NEWTON, all layers convertible, TVK (K and K33) + TVS (default "
    f"integration, STO PERIOD block in every period), DRN + MAW -> MVR (65 %) -> SFR; every step converged "
    f"(closure 1e-5 m), largest budget discrepancy {DIAG['max_abs_percent_discrepancy']:.2f} %. "
    f"Change of the five keys (sump volume / creek flow at stop / creek flow 2046 / MB3 drawdown / lake days): "
    f"all time steps halved {pcs('refine', 'time_steps_halved')} %; refined check grid (every cell split in four, "
    f"{VER['refine']['refined_grid_info']['nodes']} nodes, built from the same site description) "
    f"{pcs('refine', 'refined_grid_cells_split_in_four')} % (tolerances 3 / 2 / 2 / 3 / 5 %). "
    f"Independent checks: sump volume = cumulative DRN + DRN-TO-MVR of the listing file "
    f"({b['sump_volume']['listing_cumulative_DRN_plus_DRN_TO_MVR_ML']:.1f} ML) = sum of all other budget terms = "
    f"mover budget / 0.65 ({b['sump_volume']['mover_volume_over_share_ML']:.1f} ML); creek flow at the gauge = "
    f"upstream inflow + mover inflow + groundwater gain of reaches 1-31 from the SFR budget file (differences "
    f"{b['creek_flow_at_gauge']['end_of_pumping']['rel_diff']:.1e} and {b['creek_flow_at_gauge']['day_6940']['rel_diff']:.1e}); "
    f"lake days: the lake level rebuilt from the cell-by-cell flows into the 24 deep void cells reaches 165 m after "
    f"{b['pit_lake_time']['days_from_the_volume_that_entered_the_deep_void']:.1f} d ({100 * b['pit_lake_time']['rel_diff']:+.2f} %); "
    f"MB3 drawdown: refined grid ({100 * VER['refine']['refined_grid_cells_split_in_four'][K[3]]['rel_change']:+.2f} %). "
    f"Solver: closure ten times tighter {pcs('solver', 'closure_10x_tighter')} %; closure at the limit the text allows "
    f"(1 mm) {pcs('solver', 'closure_at_the_limit_of_the_text_1mm')} %. Left open by the text: NEWTON with or without "
    f"UNDER_RELAXATION {pcs('open', 'newton_without_under_relaxation_keyword')} %; initial well head "
    f"{pcs('open', 'initial_well_head_170')} %. "
    f"Trap runs (largest shift over tolerance): " + ", ".join(f"{n.split('_', 1)[0]} {x:.1f}" for n, x in zip(names, ratios)) + ".")
entry = {"answer": ANS, "reference_script": f"ref/{TID}/model.py", "verification": verification,
         "runtime_s": max(round(DIAG["wall_s"]), 17)}  # 17 s on a compute core (9 s on the interactive node)
write_key(TID, entry)
print(TEXT)
print(len(TEXT.split()), "words")
print(json.dumps(entry, indent=1))
