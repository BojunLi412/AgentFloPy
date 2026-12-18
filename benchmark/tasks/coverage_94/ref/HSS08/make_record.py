"""HSS08: the one source of the task text, the record, the key entry and notes/HSS08.md. Run after model.py, verify.py, verify_extra.py and
traps/run_traps.py:   python make_record.py"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import answer_paragraph, write_record, write_key
from tol import KEYS, TOL
import model as M

MONTHS = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November",
          "December"]
table = "\n".join(f"| {m} | {p} | {r} | {e} |" for m, p, r, e in zip(MONTHS, M.P_MM, M.R_MM, M.PET_MMD))
assert sum(M.P_MM) == 722 and sum(M.R_MM) == 244 and abs(sum(a * b for a, b in zip(M.PET_MMD, M.DAYS)) - 617.0) < 1e-9

TEXT = f"""We manage the Alder Moss fen reserve for the regional conservation agency. The old drainage ditch that crosses the fen is to be backfilled, and before the contractor starts we want a groundwater model that shows what the ditch takes out today and how wet the fen will be afterwards. Please build it in MODFLOW 6 as described below, so that it matches the set-up of our earlier studies.

Model area and grid. The model area is a rectangle of 900 m (x, west to east) by 600 m (y, south to north) with its south-west corner at x = 0, y = 0. The stream runs along the southern edge (y = 0). The valley floor lies between y = 0 and y = 300 m; north of it the upland rises to the water divide at y = 600 m. The fen is the rectangle 300 <= x <= 600 m, 60 <= y <= 300 m. Use a single model layer and a nested grid: square cells of 20 m everywhere, except inside the rectangle 260 <= x <= 640 m, 0 <= y <= 340 m, where every 20 m cell is split into four square cells of 10 m. The 10 m cells border the 20 m cells directly.

Aquifer. One unconfined layer on tight till; the till surface (model base) is at 22.0 m everywhere. The land surface, which is also the top of the model, is at 30.6 + 0.003 y metres on the valley floor (y <= 300 m) and at 31.5 + 0.06 (y - 300) metres on the upland (y in metres, taken at the cell centre). The hydraulic conductivity is 1.0e-4 m/s outside the fen (sand) and 2.0e-5 m/s inside the fen rectangle; the specific yield is 0.25 outside the fen and 0.18 inside; the specific storage is 1.0e-5 1/m. The transmissivity follows the saturated thickness.

Boundaries. The western, eastern and northern edges are closed. Every cell that touches the southern edge is held at the stream level of 30.0 m. Wherever the water table reaches the land surface on the valley floor, groundwater seeps out and runs off over the surface: give every valley-floor cell a drain at land-surface elevation with a conductance of 1 m2/d per m2 of cell area.

The ditch. The ditch is 10 m wide and runs from north to south through the fen: it occupies the strip 440 <= x <= 450 m between y = 80 m and y = 260 m. While it is open, treat the cells of this strip as open water with a hydraulic conductivity of 0.1 m/s. The ditch water leaves over a weir at the southern end of the ditch, crest at 30.45 m: represent the weir as a drain in the southernmost cell of the strip with that elevation and a conductance of 50,000 m2/d. On 1 October 2026 the weir is taken out and the ditch is backfilled with compacted peat; from that date the cells of the strip have a hydraulic conductivity of 1.0e-5 m/s. Their storage properties are those of the fen at all times.

Climate. Use the long-term monthly means below for every year (no leap years); each value holds unchanged from the first to the last day of its month.

| Month | Precipitation (mm/month) | Net recharge of the upland (mm/month) | Potential evapotranspiration (mm/d) |
|---|---|---|---|
{table}

On the upland (y > 300 m) apply the net-recharge column and no evapotranspiration from groundwater (the net recharge already allows for the water used by the vegetation there). On the valley floor (y <= 300 m, the fen and the ditch strip included) apply the precipitation column as recharge and let evapotranspiration be taken from the groundwater: at the potential rate when the water table stands at or above the land surface, and decreasing linearly with the depth of the water table below the land surface.

Simulation. Start on 1 January 2025 from the steady state that belongs to the annual means (precipitation 722 mm/yr, upland net recharge 244 mm/yr, potential evapotranspiration 617 mm/yr) with the ditch open, and run to 31 December 2027 with time steps of 5 days or less.

Please report:
- the volume of water that leaves over the ditch weir in the calendar year 2025;
- the evapotranspiration from groundwater inside the fen rectangle in the calendar year 2027, as a volume;
- the depth of the water table below the land surface at piezometer P1 (x = 385 m, y = 205 m; use the head of the cell that contains it) at the end of 31 August 2026 and at the end of 31 August 2027.

""" + answer_paragraph([
    ("ditch_outflow_2025_m3", "weir outflow of 2025, m3"),
    ("fen_et_2027_m3", "groundwater evapotranspiration of the fen in 2027, m3"),
    ("p1_depth_31aug2026_m", "depth to water at P1 at the end of 31 August 2026, m"),
    ("p1_depth_31aug2027_m", "depth to water at P1 at the end of 31 August 2027, m")])

TRAPS = [
    ("mf6_behavior", "TVK with XT3D: a solver who switches XT3D on for the nested grid and lists only K in TVK leaves K22 at the open-ditch value (NPF copies K into K22 and K33 when it reads its input, and XT3D always uses them), so the backfilled ditch keeps conducting along its length; the standard formulation needs K only, XT3D needs K and K22."),
    ("mf6_behavior", "STO ICONVERT defaults to 0: NPF ICELLTYPE = 1 alone leaves the storage confined, the specific yield is ignored and the seasonal water-table swing is wrong."),
    ("default_values", "Array-based EVT: the ET surface defaults to elevation 0 (MF6 and flopy) instead of the land surface, which gives the full potential rate at any depth to water; flopy also writes an extinction depth of 1.0 when none is given."),
    ("unit_conversion", "Potential ET is tabulated in mm/d, precipitation and recharge in mm/month (to be divided by the days of each month), conductivities in m/s; converting the ET column like the other two makes ET about 30 times too small."),
    ("grid_numbering", "The nested DISV grid does not number its cells like the regular grid it is made from (the 20 m cells under the refined block are gone, the 10 m cells come after the others or in between): stream cells, zones, ditch cells and the piezometer must be found by coordinates, and every array must follow the cell2d order."),
]

ans = json.loads((HERE / "answer.json").read_text())
V = json.loads((HERE / "verify.json").read_text())
tr = sorted((HERE / "traps").glob("trap*.json"))
trap_txt = "; ".join(f"trap {json.loads(p.read_text())['trap']} {json.loads(p.read_text())['name']} {json.loads(p.read_text())['max_shift_over_tol']:.1f} x tol" for p in tr)
rf, oc, ed, ind = V["refinement"], V["open_choices"], V["extinction_depth"], V["independent"]
verification = (
    f"Reference: flopy 3.11 / MF6 6.8.1, nested DISV grid from flopy Lgr (2319 cells), TAS (stepwise) for RCHA and EVTA, TVK, daily steps. "
    f"Refinement (max shift/tol over the keys): time step 0.5 d {rf['dt_0.5d']['max']}, 5 d {rf['dt_5d']['max']}, one step per month {rf['dt_1_step_per_month']['max']}; "
    f"all cells halved (10 m / 5 m) {rf['grid_x2_dt5']['max']}; fen cells 5 m {rf['fen_cells_5m_dt5']['max']} (all < 0.5). "
    f"Independent checks: weir outflow 2025 from the listing budget differs by {ind['rel_diff']:+.1e} (model balance error 2025 {ind['model_balance_2025_m3']['error']:.2f} m3); "
    f"fen ET 2027 recomputed from the saved heads with the linear ET law differs by {ind['fen_et_rel_diff']:+.1e}; fen water balance 2027 closes "
    f"(recharge {ind['fen_balance_2027_m3']['recharge']:.0f} = precipitation x area, ET {ind['fen_balance_2027_m3']['et']:.0f}, seepage {ind['fen_balance_2027_m3']['seepage']:.0f}, "
    f"net lateral outflow {ind['fen_balance_2027_m3']['net_lateral_outflow_by_difference']:.0f}, storage {ind['fen_balance_2027_m3']['storage_gain']:.0f} m3); "
    f"depths confirmed by the alternative formulations. Open choices (max shift/tol): no Newton {oc['no_newton']['max']}, XT3D with TVK K+K22 {oc['xt3d_tvk_k_k22']['max']}, "
    f"TVK with K, K22 and K33 in the standard formulation {oc['tvk_k_k22_k33_standard']['max']}, weir left in place after the backfill {oc['weir_left_in_place']['max']} (all < 0.5); "
    f"XT3D together with Newton does not converge with the reference solver settings (MF6 stops, not a silent result). "
    f"Missing value (extinction depth, reference 0.75 m): max shift/tol at 0.5 m {ed['ext_0.5']['max']}, 1.0 m {ed['ext_1.0']['max']}, 1.5 m {ed['ext_1.5']['max']}, "
    f"2 m {ed['ext_2.0']['max']}, 3 m {ed['ext_3.0']['max']}; every key moves by more than its tolerance at each of these values. "
    f"Traps: {trap_txt}. States: head at most {V['states']['_head_above_top_max']:.3f} m above land (seepage cells), no dry cells "
    f"(least saturated thickness {V['states']['_min_sat']:.1f} m), upland water table at least {V['states']['_upland_min_depth']:.2f} m deep, budget discrepancy {V['states']['_max_pct_discrepancy']:.2f} %."
)

rec = {
    "id": "HSS08", "tier": "H", "split": "test",
    "application": ["lakes_wetlands", "evapotranspiration", "regional_budget"],
    "models": ["GWF"], "couplings": ["none"],
    "packages": ["NPF", "STO", "CHD", "DRN", "RCH", "EVT", "TAS", "TVK"],
    "grid": ["DISV"], "category": ["transient_flow"], "output": ["flux_or_budget", "head"],
    "features": ["transient", "irregular_domain", "needs_clarification", "heterogeneous", "mixed_units"],
    "trap_types": [t for t, _ in TRAPS], "traps": [d for _, d in TRAPS],
    "text": TEXT, "keys": KEYS, "tol": TOL,
    "why_unambiguous": (
        "Grid, properties, boundaries, the ditch, the monthly forcing, the initial state, the dates and the way each "
        "number is read are all prescribed; the nested grid is the same whichever tool builds it. What is left open "
        "was run: time step up to 5 d, Newton or the standard formulation, XT3D (with a complete TVK), keeping or "
        "removing the weir drain after the backfill all stay below half a tolerance. The only missing value is the "
        "ET extinction depth, which has no standard default and which the client supplies when asked (0.75 m)."),
}
key = {
    "answer": {k: ans[k] for k in KEYS}, "reference_script": "ref/HSS08/model.py", "verification": verification,
    "runtime_s": round(V["wall_s_reference"]),
    "clarifications": [{
        "about": "ET extinction depth (the depth of the water table at which evapotranspiration from groundwater becomes zero)",
        "keywords": [["extinction", "extinct", "cut-off", "cutoff", "cut off", "zero", "cease", "stop", "vanish", "maximum depth",
                      "max depth", "limiting depth", "depth limit", "how deep", "how far", "below which", "depth", "deep",
                      "linear", "decreas", "declin", "reduc", "slope", "gradient", "rate of", "exdp", "extdp", "function",
                      "relation"],
                     ["extinction", "evapotranspiration", "evaporation", "transpiration", "evapo", "evt", " et ", " et,", " et.",
                      " et?", " et:", " et;", "(et", " et)", " et-", " et/", "et extinction", "et depth", "et cut", "et rate",
                      "et decrease", "et decline", "et function", "et reduction", "pet ", " pet", "uptake", "root", "vegetation",
                      "plant", "phreatophyt"]],
        "answer": "The extinction depth is 0.75 m: evapotranspiration from groundwater decreases linearly from the potential "
                  "rate with the water table at the land surface to zero with the water table 0.75 m below the land surface, "
                  "everywhere on the valley floor."}],
}
write_record(rec); write_key("HSS08", key)
print(len(TEXT.split()), "words;", "runtime_s", key["runtime_s"]); print(verification)


# ---------------------------------------------------------------- notes/HSS08.md (generated from the same numbers)
from common import DRAFT
tj = [json.loads(p.read_text()) for p in tr]
sv = V["stated_values"]
rows = "\n".join(
    f"| {t['trap']} | {t['trap_type']} | {t['name']} | " + " | ".join(f"{t['keys'][k]['ratio']:.2f}" for k in KEYS) + f" | {t['max_shift_over_tol']:.2f} |"
    for t in tj)
ext_rows = "\n".join(f"| {e} | " + " | ".join(f"{ed['ext_' + str(e)]['values'][k]:.4g} ({ed['ext_' + str(e)]['shift_over_tol'][k]:.1f})" for k in KEYS) + " |"
                     for e in (0.5, 1.0, 1.5, 2.0, 3.0))
notes = f"""# HSS08: fen with seasonal recharge and ET, ditch backfilled (needs a question)

Status: complete, validated with merge.py. Reference `ref/HSS08/model.py` (one MF6 run, {key['runtime_s']} s wall on a compute node).

## Design
- Conservation agency; valley floor with a fen below an upland, stream as fixed head on the southern edge. One unconfined layer,
  nested DISV grid prescribed in the text (20 m cells, 10 m cells inside 260-640 x 0-340 m; 2319 cells; flopy `Lgr.to_disv_gridprops`).
- Array-based RCH and EVT driven by two time-array series (STEPWISE, one array per month, upland / valley-floor zones; the
  steady start uses the annual means given in the text). Seepage drains at land surface on the valley floor.
- The ditch is a 10 m strip of open-water cells (K 0.1 m/s) with a weir drain at its southern end; on 1 October 2026 the weir
  goes and TVK sets the strip to K 1e-5 m/s.
- Units: m, K in m/s, precipitation and recharge in mm/month, potential ET in mm/d.
- Missing value: the ET extinction depth (0.75 m). The text only says that ET decreases linearly with depth to water.
- Keys and tolerances: {', '.join(f'{k} = {ans[k]:.5g} ({TOL[k][0]} {TOL[k][1]})' for k in KEYS)}.

## Traps (shift / tolerance per key; `ref/HSS08/traps/`)
| # | type | run | {' | '.join(KEYS)} | max |
|---|---|---|---|---|---|---|---|
{rows}

Evidence models (`ref/HSS08/evidence/evidence.py`, `evidence_result.txt`): A. TVK lowers K only: K22 and K33 keep the old
value (copied from K when NPF reads its input); standard formulation ignores K22 unless it was given, XT3D always uses it;
the vertical conductance never follows K. B. STO ICONVERT default 0 ignores SY. C. array-based EVT: SURFACE 0 and DEPTH 0
when not given (flopy writes 0 and 1). D. TAS gives a step the time-weighted average (STEPWISE, LINEAR); LINEAREND is
rejected; a closing record is required.

## Verification (`ref/HSS08/verify.py` -> `verify.json`)
{verification}

Missing value, keys (shift/tol) over the plausible range of the extinction depth:

| extinction depth (m) | {' | '.join(KEYS)} |
|---|---|---|---|---|
{ext_rows}

## Self-review (text read alone, every set rebuilt by hand and compared with the asserts in model.py)
- Grid: 45 x 30 cells of 20 m = 1350; refined block 19 x 17 = 323 cells -> 1292 cells of 10 m; total 2319 (assert). Fen
  300 x 240 m = 720 cells of 10 m (assert, area 72 000 m2). Valley floor 270 000 m2 (assert). Stream cells 26 + 38 (assert).
  Ditch strip 18 cells, 1800 m2 (assert); weir in the cell centred (445, 85). P1 (385, 205) is a cell centre (assert).
- Dates: 1 October 2026 = day 638 (assert); 31 August 2026 / 2027 end on days 608 / 973; 2025 = days 0-365, 2027 = days 730-1095.
- Rates: mm/month / days of the month, PET mm/d; annual sums 722, 244, 617.0 (assert in make_record.py).
- Settings of the reference the text does not name: Newton (0.05 tol against the standard formulation), IMS closure, one-day
  steady period, daily steps (5 d: 0.04 tol), TVK with K only (identical with K, K22, K33 in the standard formulation).
- Changed during the build: the stream cells now lie inside the refined block (with 30 m boundary cells the distance fen -
  stream was badly resolved and a seepage key moved 10 % under refinement; that key was dropped); 20 m / 10 m instead of
  30 m / 10 m cells; open-ditch K raised to 0.1 m/s and weir conductance to 50 000 m2/d so that neither number controls the
  ditch outflow (x 10 moves the keys by {sv['open_ditch_K_x10']['max']} and {sv['weir_conductance_x10']['max']} tol; the seepage conductance x 10 by
  {sv['seepage_conductance_x10']['max']} tol); upland slope 6 % so that the upland water table stays below ground (no drain there).
- Feasibility: flopy's default IMS settings converge (complexity simple without Newton {sv['ims_complexity_simple_defaults_no_newton']['max']} tol,
  moderate with Newton {sv['ims_complexity_moderate_defaults_newton']['max']} tol from the reference).
- Open doubts: (1) XT3D together with Newton does not converge with the reference solver settings after the backfill (MF6
  stops; a solver has to drop one of the two or tune the solver); (2) a solver who starts the steady state from the January
  values instead of the stated annual means moves the 2025 ditch outflow to {sv['steady_start_with_january_values']['max']} tol: the text states
  the means explicitly, but the margin is thin on that side; (3) the ditch outflow still rises when all cells are halved
  ({rf['grid_x2_dt5']['shift_over_tol']['ditch_outflow_2025_m3']} tol); the grid is prescribed.
"""
(DRAFT / "notes" / "HSS08.md").write_text(notes)
print("notes written")
