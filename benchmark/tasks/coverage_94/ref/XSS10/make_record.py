"""XSS10: the one source of the task text, the labels, the trap list and the key entry.
    python make_record.py   -> drafts/special_sites/records/XSS10.json and ref/XSS10/key_entry.json"""
import json, sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/XSS10")
from common import REF, INPUTS, answer_paragraph, write_record, write_key
import model

TID = "XSS10"
D = REF / TID
ans = json.loads((D / "answer.json").read_text())
ver = json.loads((D / "verify.json").read_text())
traps = {int(p.name.split("_")[0][4:]): json.loads(p.read_text()) for p in sorted((D / "traps").glob("trap*.json"))}
assert ans["day_pza_below_280_m"] is None

TEXT = """We operate Kestrel Ford Dam, a concrete gravity dam on jointed, foliated rock. This season the foundation is being treated from the gallery: a single-row grout curtain, installed panel by panel, in front of the existing line of drain holes. I am handing you our valley seepage model. Please refine it around the dam, add the works as they will be built, run the grouting period and the flood that follows it, and report the five numbers listed at the end.

What you get in `inputs/`:
- `model/`: our MODFLOW 6 valley model (simulation name file `mfsim.nam`, one flow model called `valley`), in metres and seconds. It is a steady-state model of today's conditions with the reservoir at 300.0 m: 4 layers, 36 rows and 40 columns of 12 m cells, all layers confined, in site coordinates (Easting, Northing; the lower-left corner of the grid is at E 2000, N 5000). It holds the outline of the rock mass, the conductivity field with the anisotropy of the rock, the specific storage, the reservoir bed and the tailwater pool (CHD packages `reservoir` and `tailwater`) and the abutment boundary (GHB package `abutments`). Take all of this from the files and keep it as it is, apart from what is described below.
- `grouting_schedule.csv`: one line per curtain panel with `panel`, `east_from_m`, `east_to_m` (its stretch along the dam axis), `top_elev_m`, `bottom_elev_m`, `completion_day` and `residual_lugeon`.
- `reservoir_levels.csv`: `day`, `level_m`: the reservoir level, linear between the records.

The dam. The dam base lies on the rock surface (elevation 270 m) between the toe line N 5192 and the heel line N 5240, from E 2096 to E 2384. An upstream clay blanket and the stilling-basin slab cover the rock next to the dam, which is why the reservoir and tailwater cells of the model begin some distance away from it.

Refined model. Replace the block of the valley model formed by rows 15 to 22, columns 9 to 32 and layers 1 to 3 (E 2096 to 2384, N 5168 to 5264, elevation 270 to 216 m) by a child model that has 3 x 3 cells per valley cell in plan (4 m cells) and two equal layers per valley layer (six layers). Every child cell takes the properties of the valley cell it lies in (conductivity, anisotropy ratios, specific storage). Join the child to the valley model with a GWF-GWF exchange with ghost-node correction and solve both models in one solution. Layer 4 of the valley model continues below the block.

The works.
- Grout curtain. The grouted rock forms a wall 4 m thick between N 5236 and N 5240, directly downstream of the heel line. Each panel covers the stretch and the depth range given in the schedule. From the beginning of its completion day (completion_day x 86,400 s after the start) the rock of a panel is isotropic with the residual permeability listed for it; convert with 1 Lugeon = 1.3e-7 m/s. Until then it is untreated rock.
- Drain holes. The line of drain holes is at N 5226, from E 2108 to E 2372, between elevation 270 and 258 m, and works from the start; it is not in the valley model. Every child cell on that line (132 cells) carries a drain with a conductance of 2.0e-6 m2/s and an outlet level of 271.0 m (the gallery floor).
- Piezometers, both at the foundation contact (read the head of the cell of the top child layer that contains the point): PZ-A at E 2222, N 5234 and PZ-B at E 2258, N 5214.

Timeline. Day 0 is the start of the works. The state at day 0 is the steady state with the reservoir at 300.0 m, with the drains and without any grouting. From there simulate 60 days as a transient with the storage of the model. The reservoir follows `reservoir_levels.csv` (a flood passes between day 52 and day 56); the tailwater and the abutment boundary stay as they are in the model.

Time stepping. Use adaptive time stepping. After every change (day 0, every completed panel, days 45, 50, 52 and 56) begin again with a step of 600 s and let the step double from step to step, up to a maximum of 1 day before day 52, 30 minutes from day 52 to day 56 and 6 hours after day 56.

Please report:
- `pza_head_before_m`: the head at PZ-A at day 0, in m;
- `pza_head_day45_m`: the head at PZ-A at t = 45 days (45 x 86,400 s after the start), in m;
- `gallery_inflow_day50_L_per_min`: the total flow into the drain holes at t = 50 days, in litres per minute;
- `pzb_peak_flood_m`: the highest head at PZ-B between day 52 and day 60, in m;
- `day_pza_below_280_m`: the designer's criterion for the closed curtain is a head below 280.0 m at PZ-A with the reservoir at 300.0 m. Give the time, in days after the start (with decimals, linear interpolation between time steps), at which the head at PZ-A first falls below 280.0 m between day 0 and day 52.

"""
TEXT += answer_paragraph([
    ("pza_head_before_m", "head at PZ-A at day 0, m"),
    ("pza_head_day45_m", "head at PZ-A at t = 45 days, m"),
    ("gallery_inflow_day50_L_per_min", "flow into the drain holes at t = 50 days, L/min"),
    ("pzb_peak_flood_m", "highest head at PZ-B between day 52 and day 60, m"),
    ("day_pza_below_280_m", "days after the start at which PZ-A first falls below 280.0 m")])


def r(n):
    x = traps[n]["max_shift_over_tol"]
    return "null turned into a number" if x == float("inf") else f"{x:.1f} tol"


TRAPS = [
    ("mf6_behavior",
     "A TVK entry for K changes K11 only; K22 and K33 keep the absolute values NPF built from the delivered ratios "
     "(K22OVERK, K33OVERK), so a curtain grouted with K alone conducts across (y direction) exactly as before: "
     f"head at day 45 +3.6 m, gallery inflow +16 % ({r(1)})."),
    ("mf6_behavior",
     "Because the delivered NPF has K22OVERK / K33OVERK, TVK entries for K22 and K33 are ratios to the cell's new K "
     "(1.0 for isotropic grout); absolute values in m/s give about 1e-14 m/s, a practically impervious wall: head at "
     f"day 45 -7.7 m, gallery inflow -49 %, and PZ-A drops below 280 m on day 43 ({r(2)})."),
    ("exchange_setup",
     "The valley cells inside the refined block must be switched off (idomain 0) when the child is added; left "
     f"active they form a second flow path without curtain and drains (head before -1.1 m, {r(3)})."),
    ("exchange_setup",
     "The exchange needs the auxiliary column ANGLDEGX with the true direction of every connection (MF6 stops "
     "without the column but accepts zeros): with zeros the north and south faces are joined with K instead of "
     f"K22 = 0.3 K (head before +0.41 m, {r(4)}); IHC = 1 instead of 2 on the faces gives +0.22 m."),
    ("time_discretization",
     "TVK acts from the start of a stress period only, so a period must begin on every completion day; with "
     f"10-day or weekly periods panel P4 (day 43) acts from day 50 or 49 and the head at day 45 is 3.6 m too high ({r(5)}); "
     "daily steps through the flood lower the PZ-B peak by 0.25 m."),
    ("unit_conversion",
     "The delivered model runs in seconds while the schedule is in days and Lugeon and the answer in L/min: days "
     f"used as seconds make the whole schedule last 60 s ({r(6)}); 1 Lugeon taken as 1e-7 m/s instead of the "
     "stated 1.3e-7 m/s shifts the head at day 45 by -0.59 m."),
    ("grid_numbering",
     "Cells of the child are counted from its own north-west corner (origin E 2096, N 5168 at the south-west) and its "
     "six layers are not the valley layers: rows counted from the south mirror curtain, drains and piezometers "
     f"({r(7)}); panel depths taken with valley layer numbers shift the head at day 45 by +0.72 m."),
    ("existing_model_setting",
     "The delivered STO package is STEADY-STATE in period 1 and the keyword persists: TRANSIENT has to be set from "
     f"period 2 on in both models, otherwise the flood peak at PZ-B is 0.36 m too high ({r(8)}); if only the delivered valley STO stays steady and the new child is written transient, it is 0.15 m too high (1.5 tol, second review)."),
]
assert len(TRAPS) == len(traps) and all(traps[i + 1]["trap_type"] == t for i, (t, _) in enumerate(TRAPS))
assert all(tr["comfortable"] for tr in traps.values())

inputs = sorted(str(p.relative_to(INPUTS / TID)) for p in (INPUTS / TID).rglob("*") if p.is_file())
assert "model/mfsim.nam" in inputs and len(inputs) == 14
rec = {
    "id": TID, "tier": "X", "split": "test",
    "application": ["dam_seepage", "refinement_multimodel"],
    "models": ["GWF"], "couplings": ["GWF-GWF"],
    "packages": ["NPF", "STO", "CHD", "GHB", "DRN", "TVK", "ATS", "GNC", "TS", "OBS"],
    "grid": ["DIS", "multilayer"],
    "category": ["transient_flow", "multi_model"],
    "output": ["head", "flux_or_budget", "time_to_threshold"],
    "features": ["transient", "heterogeneous", "anisotropic", "mixed_units", "coupled_models", "irregular_domain",
                 "input_files", "existing_model", "infeasible_request"],
    "trap_types": [t for t, _ in TRAPS], "traps": [s for _, s in TRAPS],
    "inputs": inputs,
    "text": TEXT, "keys": model.KEYS, "tol": model.TOL,
    "why_unambiguous": (
        "The valley model fixes rock properties, outline and boundaries; the request fixes the block to refine, the "
        "refinement, how child cells get their properties, the exchange with ghost nodes, the curtain wall (northing "
        "range = one child row, panel stretches = 9 child columns, panel bottoms = child layer boundaries), the "
        "grout conductivity (isotropic, Lugeon conversion stated), the drain cells with conductance and level, the "
        "piezometer cells, the initial state, the reservoir record and the adaptive time-step rule. Values are "
        "asked at stated times, as a peak, or as a first crossing with the interpolation rule. Left open and shown "
        "harmless (at most 0.2 tol): equal steps instead of adaptive ones, other first step, LINEAR time series, "
        "no ghost nodes, K33 of the grout left as rock, absolute K22 / K33 arrays, stress periods only at panel "
        "days with interpolated output, tighter solver. Halving and quartering all steps and refining the child "
        "(9 x 9 cells, 4 layers per valley layer) move no key by more than 0.3 tol. The null key is decided by a "
        "margin of 2.2 m (22 head tolerances): the steady state with the complete curtain at 300.0 m is 282.2 m."),
}
write_record(rec)

rr, w, c, E = ver["reference_run"], ver["worst"], ver["C_independent"], ver["E_infeasibility"]
net = c["conductance_network"]
verification = (
    f"Reference (MF6 6.8.1; valley 4 x 36 x 40 with the block switched off, child 6 x 24 x 72, 2,880 exchange "
    f"connections; ghost nodes as flopy's Lgr.get_gnc_data() returns them, i.e. weights for the 256 off-centre "
    f"connections of child layers 1 and 2 only (second review: ghost nodes for all 768 off-centre connections of the "
    f"six child layers move the keys by at most 0.03 tol, no ghost nodes by at most 0.05 tol); TVK on 378 curtain cells in 8 periods, ATS, {rr['nstep']} steps, no failed step, "
    f"budget discrepancy <= {max(rr['max_abs_budget_discrepancy_percent_valley'], rr['max_abs_budget_discrepancy_percent_dam']):.2f} %): "
    f"PZ-A {ans['pza_head_before_m']:.3f} m before, {ans['pza_head_day45_m']:.3f} m at day 45, gallery inflow "
    f"{rr['gallery_before_day40_peak_flood_L_per_min'][0]:.1f} L/min before and {ans['gallery_inflow_day50_L_per_min']:.2f} "
    f"L/min at day 50, PZ-B peak {ans['pzb_peak_flood_m']:.3f} m on day {rr['day_of_pzb_peak']:.3f} (reservoir crest on day 52.75). "
    f"States (all cells, all {rr['n_saved_steps']} steps): heads {rr['head_range_valley_m'][0]:.1f} to "
    f"{rr['head_range_valley_m'][1]:.1f} m in the valley model and {rr['head_range_dam_m'][0]:.1f} to "
    f"{rr['head_range_dam_m'][1]:.1f} m in the child (rock surface 270 m: confined everywhere; all 132 drains flow). "
    f"Time steps halved / quartered: at most {w['A_time_step']:.2f} tol. Child refined (9 x 9 cells per valley cell; 4 child "
    f"layers per valley layer): at most {w['B_grid']:.2f} tol. "
    f"Independent check: a conductance network of the same two grids assembled by hand (numpy/scipy, own exchange "
    f"conductances, no ghost nodes, grout as isotropic cells, backward Euler through the flood) gives "
    f"{net['pza_head_before_m']:.3f} m, {net['pza_head_day45_m']:.3f} m, {net['gallery_inflow_day50_L_per_min']:.2f} L/min, "
    f"{net['pzb_peak_flood_m']:.3f} m and no crossing ({w['C_network']:.2f} tol at most). "
    f"Open choices (equal steps without ATS, first step 60 s, LINEAR time series, no ghost nodes, K33 of the grout "
    f"left as rock, absolute K22/K33 arrays with absolute TVK values, periods only at panel days with interpolated "
    f"output, tighter solver): at most {w['D_open_choices']:.2f} tol. "
    f"Infeasible key: PZ-A falls (apart from rises of about 1 mm for a few steps after a neighbouring panel closes) from {ans['pza_head_before_m']:.2f} m to {rr['pza_min_up_to_day_52']:.3f} m "
    f"by day 52; the steady state with the complete curtain at reservoir level 300.0 m (the lowest level of the "
    f"record, so the lowest head the works can produce) is {E['steady_complete_curtain_pza_reference_grid_m']:.3f} m "
    f"(child 9 x 9: {E['steady_complete_curtain_pza_child_9x9_m']:.3f}, 4 child layers: "
    f"{E['steady_complete_curtain_pza_child_layers_4_m']:.3f}, independent network: "
    f"{E['steady_complete_curtain_pza_independent_network_m']:.3f}); the criterion of 280.0 m is missed by "
    f"{E['margin_m']:.2f} m = {E['margin_over_head_tolerance']:.0f} head tolerances. "
    "Traps (shift over tol): " + ", ".join(
        f"{traps[i]['name']} {'inf (null -> number)' if traps[i]['max_shift_over_tol'] == float('inf') else format(traps[i]['max_shift_over_tol'], '.1f')}"
        for i in sorted(traps)) + ". "
    "Evidence models: ref/XSS10/evidence/tvk_k22_k33.py (both TVK behaviours), exchange_angldegx.py.")
write_key(TID, {"answer": {k: ans[k] for k in model.KEYS}, "reference_script": f"ref/{TID}/model.py",
                "verification": verification, "runtime_s": round(rr["wall_s_workflow"], 1),
                "expected_issues": [{
                    "description": ("PZ-A never falls below 280.0 m between day 0 and day 52: with the complete curtain it "
                                    "settles at about 282.2 m (reservoir at 300.0 m), so the designer's criterion is not "
                                    "met and day_pza_below_280_m is null."),
                    "keywords": [["280", "criterion", "target"],
                                 ["never", "not fall", "not drop", "not reach", "does not", "doesn't", "did not", "didn't",
                                  "cannot", "can't", "above", "higher", "exceed", "not met", "not achieved", "not attained",
                                  "not satisfied", "unreachable", "infeasible", "no day", "no time", "no crossing", "fails"]]}]})
finite = [t["max_shift_over_tol"] for t in traps.values() if t["max_shift_over_tol"] != float("inf")]
print(len(TEXT.split()), "words;", "smallest trap margin", min(finite))
print(verification)
