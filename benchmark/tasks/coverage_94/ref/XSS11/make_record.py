"""XSS11 - the one source of the task text, the record and the key entry.
    python make_record.py      (after model.py, verify.py, traps/run_traps.py and selfcheck.py)
"""
import json, sys
from pathlib import Path
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REF, INPUTS, answer_paragraph, write_record, write_key  # noqa: E402
import model as M  # noqa: E402

TID = "XSS11"
RUNTIME_S = 14          # measured: python model.py on a compute node, one MF6 run through the API (13.2 - 13.8 s)

KEY_DESCR = [
    ("stage_15may_ft", "reservoir stage at the end of 15 May 2027, ft"),
    ("stage_30sep_ft", "reservoir stage at the end of 30 September 2027, ft"),
    ("seepage_jul_sep_acft", "net seepage from the reservoir into the ground from 1 July to 30 September 2027, acre-ft"),
    ("toe_drain_peak_gpm", "largest daily discharge of the whole toe drain in the season, US gallons per minute"),
    ("head_pzn2_31aug_ft", "head at piezometer PZ-N2 at the end of 31 August 2027, ft"),
]
assert [k for k, _ in KEY_DESCR] == M.KEYS

TEXT = f"""Larkspur Regulating Reservoir: the 2027 season with a lined north bench

I am the engineer of the Three Forks Irrigation District. Larkspur is our off-stream regulating reservoir: a ring \
embankment around a floor of about 32 acres (1,400 ft by 1,000 ft) that was excavated into the surface silt of the valley. \
The floor steps down in three benches from 5,206 ft in the north to 5,202 ft at the outlet works in the south-east. Only \
2 ft of silt is left between the floor and the sand below, and in the north-west that silt is sandy and crossed by an old \
channel, so the reservoir loses a lot of water by seepage under the embankment. A toe drain along the north, east and \
south toes of the embankment relieves the pressure in the sand; the water of the north and east reaches runs to a sump and \
is pumped back into the reservoir, the south reach discharges by gravity to the wasteway. In 2027 we want to line the leaky \
part of the floor in mid-season and to operate the reservoir on a new schedule. Please simulate that season with our \
groundwater model and give us the numbers listed at the end.

The model. `inputs/model/` holds our MODFLOW 6 model (feet and days). It is a transient model of the 2026 season, 1 March \
to 31 October (245 days), with three layers (1: the surface silt, which below the reservoir is the 2 ft left under the \
floor; 2: sand; 3: gravelly sand) on a quadtree-refined DISV grid with ghost-node correction, refined around the embankment \
and the toe drain. The reservoir is the lake of the LAK package. It is connected to the layer-1 cells below its floor and \
has no separate bed layer; its stage follows from the diversions, the releases, rainfall, evaporation, the seepage, the \
pumped-back drain water (MVR) and the overflow weir to the wasteway (a rectangular sharp-crested weir, crest at 5,230.0 ft, \
12 ft long, the weir outlet of the LAK package). The toe drain is the DRN package, in the sand. Recharge on the land around \
the reservoir is an array-based RCH package with a time-array series in inches per year; rainfall on the reservoir and \
evaporation from it are time series of the LAK package. Coordinates below are model coordinates in feet (x to the east, y \
to the north).

What to simulate.
1. The period from 00:00 on 1 March 2027 to 24:00 on 31 October 2027, in time steps of one day. Start from the starting \
groundwater heads of the delivered model and use its recharge, rainfall and evaporation series unchanged (the same values \
on the same day of the season as in 2026).
2. At 00:00 on 1 March 2027 the reservoir holds 60 acre-ft of water (the shape of the reservoir is that of the model).
3. Operation as in `inputs/operation_schedule_2027.csv` with the columns `from_date`, `diversion_acft_per_day` (canal water \
into the reservoir) and `release_acft_per_day` (from the reservoir to the canal), both in acre-feet per day. A row applies \
from 00:00 on its date until 00:00 on the date of the next row; the last row applies until the end of 31 October.
4. The lining. From 00:00 on 1 July 2027 the floor inside the rectangle x = 2,400 to 3,500 ft, y = 2,500 to 3,000 ft is \
lined (the rectangle follows cell edges and covers 550,000 ft2). There the 2 ft of silt below the floor (layer 1) is \
replaced by compacted soil-bentonite with a hydraulic conductivity of 0.003 ft/d in every direction, so that from that date \
all seepage through the lined floor has to pass through the full 2 ft of liner. Before that date the floor is as in the \
model. Nothing else at the site changes in 2027: the toe drain, the pump-back, the overflow weir and the boundaries are the same structures as in 2026.
5. Every time step has to be solved to a maximum head change of 0.001 ft or less and a maximum flow residual of \
1 ft3/d or less.

What we need.
- `stage_15may_ft` and `stage_30sep_ft`: the stage of the reservoir at the end (24:00) of 15 May 2027 and of \
30 September 2027.
- `seepage_jul_sep_acft`: the net volume of water that seeps from the reservoir through its floor into the ground between \
00:00 on 1 July and 24:00 on 30 September 2027, in acre-feet (seepage out of the reservoir minus any groundwater that flows \
into it; the pumped-back drain water is not subtracted).
- `toe_drain_peak_gpm`: the largest daily discharge of the whole toe drain between 1 March and 31 October 2027, in US \
gallons per minute (the three reaches together, whether the water is pumped back or not; the mean rate of that day).
- `head_pzn2_31aug_ft`: the head at the end of 31 August 2027 at piezometer PZ-N2 on the crest of the north embankment \
(x = 2,925 ft, y = 3,075 ft, screened in the sand between 5,180 and 5,190 ft): the head of the layer-2 cell that contains \
this point.
Use 1 acre-ft = 43,560 ft3 and 1 ft3 = 7.4805 US gallons.

{answer_paragraph(KEY_DESCR)}"""

TRAP_TYPES = ["mf6_behavior", "mf6_behavior", "package_geometry", "solver_convergence", "grid_numbering",
              "existing_model_setting", "output_extraction"]
TRAPS = [
    "TVK with K33OVERK: the NPF package of the delivered model gives K33 as a ratio, which MF6 turns into an absolute K33 "
    "when it reads NPF; a TVK change of K alone leaves that K33 untouched, so a liner entered as K = 0.003 only does not act "
    "vertically at all, and a K33 entry in TVK is read as a ratio (K33 = 1.0 for an isotropic liner; 0.003 would give 9e-6 ft/d).",
    "LAK computes the lake-to-cell conductance (cell area * K33 / half the cell thickness, no bed layer) once at the start "
    "and never sees the TVK change: after 1 July only the lower half of the 2-ft layer carries the liner K. The full liner "
    "needs a restart at the liner date, the conductance set through the API, or a K33 in TVK that makes up for the frozen "
    "upper half; plain TVK gives 18 % too much seepage and a piezometer head 0.28 ft too high.",
    "The starting stage has to be derived from the stated 60 acre-ft with the stage-volume relation that the lake's own "
    "vertical connections define (cell areas and cell tops on three benches: 5206.57 ft); a flat floor at the lowest bench "
    "gives 5203.87 ft, keeping the delivered starting stage 5205.00 ft.",
    "The delivered IMS file (OUTER_DVCLOSE 0.2 ft, INNER_DVCLOSE 0.1 ft, INNER_RCLOSE 10000 ft3/d) ends with normal "
    "termination but with budget errors of several percent; kept unchanged it lowers the stage of 15 May by 0.24 ft. "
    "The request states the closure that is required.",
    "Cells of the quadtree DISV grid are (layer, cell2d) pairs in the order gridgen made them, numbered from 1 in the files "
    "and from 0 in flopy; the lined cells and the piezometer cell must be found from coordinates. File numbers used as flopy "
    "indices put the liner into layer 2, one cell further, and read the head in the wrong cell.",
    "The LAK package of the delivered model has no LENGTH_CONVERSION and TIME_CONVERSION, so its weir equation uses "
    "g = 9.81 in a model in feet and days. The weir never ran in 2026; in 2027 it has to pass 84 acre-ft in August, and "
    "without the conversions the reservoir rises 2.5 ft above the level it should have on 30 September.",
    "With the mover active the DRN record of the budget file (and the DRN line of the listing budget) holds only the drain "
    "water that is not moved (the south reach); the pumped-back water of the north and east reaches is in DRN-TO-MVR. The "
    "toe-drain discharge is the sum of both.",
]

WHY = ("The grid, the K field, the lake connections, the drain cells and all series are those of the delivered model; the "
       "request fixes the period, the one-day steps, the starting heads, the starting storage, the schedule and how its rows "
       "apply, the lined rectangle (on cell edges, with its area), the liner K in every direction, its date and that the full "
       "2 ft act, the closure criteria, and how each number is read (time, sign, which reaches, which cell). Three ways of "
       "making the full liner act (API, restart, equivalent K33) agree within 0.004 of the tolerance; closure exactly at the "
       "stated limits, daily or schedule-long stress periods and the precision of the weir constants move the keys by less "
       "than 0.05 of the tolerance; halving the time step and refining the grid once move them by at most 0.24 and 0.34 of "
       "the tolerance. An independent rebuild from the text and the text files alone (selfcheck.py) gives the same answers.")


def main():
    files = sorted(str(p.relative_to(INPUTS / TID)) for p in (INPUTS / TID).rglob("*") if p.is_file())
    assert "model/mfsim.nam" in files and "operation_schedule_2027.csv" in files
    rec = dict(
        id=TID, tier="X", split="test",
        application=["dam_seepage", "lakes_wetlands"], models=["GWF"], couplings=["MVR"],
        packages=["NPF", "STO", "LAK", "DRN", "MVR", "TVK", "TAS", "TS", "RCH", "GNC", "CHD"],
        grid=["DISV", "multilayer"], category=["transient_flow", "lake_aquifer"],
        output=["lake_stage", "flux_or_budget", "head"],
        features=["transient", "irregular_domain", "input_files", "existing_model", "heterogeneous", "mixed_units"],
        trap_types=TRAP_TYPES, traps=TRAPS, inputs=files, text=TEXT, keys=M.KEYS, tol=M.TOL, why_unambiguous=WHY)
    write_record(rec)
    ans = json.loads((REF / TID / "answer.json").read_text())
    v = json.loads((REF / TID / "verify.json").read_text())
    sc = json.loads((REF / TID / "selfcheck.json").read_text())
    assert all(abs(v["reference"][k] - ans[k]) < 1e-6 * max(1, abs(ans[k])) for k in M.KEYS)
    assert all(abs(sc["comparison"][k]["reference"] - ans[k]) < 1e-6 * max(1, abs(ans[k])) for k in M.KEYS)
    traps = [json.loads(p.read_text()) for p in sorted((REF / TID / "traps").glob("trap*.json"))]
    assert len(traps) == len(TRAPS) and all(t["comfortable"] for t in traps)
    assert all(abs(t["keys"][k]["ref"] - ans[k]) < 1e-6 * max(1, abs(ans[k])) for t in traps for k in M.KEYS)
    assert [t["trap_type"] for t in traps] == TRAP_TYPES
    c, st, mx = v["independent_checks"], v["state"], v["max_shift_over_tol"]
    r = v["runs"]
    ver = (
        f"Reference = delivered model edited as requested, run through the MF6 API so that the lake conductance of the lined "
        f"cells follows the liner (LAK does not update it after a TVK change; evidence/evidence.py). Shifts are given as a "
        f"fraction of the tolerance, largest key. Time step 0.5 d / 0.25 d against the prescribed 1 d: "
        f"{max(r['B_dt_0.5']['shift_over_tol'].values()):.2f} / {max(r['B_dt_0.25']['shift_over_tol'].values()):.2f}. "
        f"Grid refined once (every cell split in four, same K zones, {r['C_grid_refined_once']['ncpl']} cells per layer): "
        f"{mx['C']:.2f}. Alternative formulations of the liner: restart at 1 July "
        f"{max(r['D_restart_at_liner_date']['shift_over_tol'].values()):.4f}, equivalent K33 in TVK without the API "
        f"{max(r['D_compensated_k33_in_tvk']['shift_over_tol'].values()):.4f}. Open choices (closure exactly at the stated "
        f"limits, daily stress periods, weir constant): at most {mx['E']:.3f}. Independent checks: stage of 15 May and "
        f"30 September from the reservoir water balance integrated outside MF6 with the geometry of the model files "
        f"{c['stage_15may_from_balance_ft']:.3f} and {c['stage_30sep_from_balance_ft']:.3f} ft (reference "
        f"{ans['stage_15may_ft']:.3f} and {ans['stage_30sep_ft']:.3f}); weir discharge by hand over MF6 on the "
        f"{st['overflow_days']} days with overflow {c['weir_hand_over_mf6_min_max'][0]:.5f}; seepage 1 July to 30 September "
        f"by Darcy through the 2-ft floor layer from the layer-2 heads {c['seepage_jul_sep_darcy_acft']:.2f} acre-ft "
        f"(reference {ans['seepage_jul_sep_acft']:.2f}; lined part {c['seepage_jul_sep_darcy_lined_part_acft']:.2f} against "
        f"{c['seepage_jul_sep_mf6_lined_part_acft']:.2f}); toe-drain peak from heads and drain conductances "
        f"{c['toe_drain_peak_from_heads_gpm']:.2f} gpm on day {c['toe_drain_peak_day_from_heads']:.0f} (reference "
        f"{ans['toe_drain_peak_gpm']:.2f}); piezometer head in the restarted run {c['head_pzn2_31aug_restart_ft']:.4f} ft and "
        f"on the refined grid {c['head_pzn2_31aug_refined_grid_ft']:.4f} ft (reference {ans['head_pzn2_31aug_ft']:.4f}). "
        f"Rebuild from the text and the text files alone (selfcheck.py, text editing, plain mf6): largest difference "
        f"{max(x['diff_over_tol'] for x in sc['comparison'].values()):.4f} of the tolerance. State of the reference: stage "
        f"{st['stage_min_ft']:.2f} to {st['stage_max_ft']:.2f} ft, releases fully delivered, no dry cell (smallest saturated "
        f"thickness of layer 1 outside the floor {st['layer1_min_saturated_thickness_outside_floor_ft']:.1f} ft), water table "
        f"on the land at most {st['layer1_land_max_head_ft']:.1f} ft (ground 5214 ft), budget discrepancy "
        f"{st['gwf_max_percent_discrepancy']:.2f} %. Traps (max shift / tol): "
        + ", ".join(f"{t['name']} {t['max_shift_over_tol']:.1f}" for t in traps) + ".")
    write_key(TID, dict(answer={k: ans[k] for k in M.KEYS}, verification=ver, runtime_s=RUNTIME_S))
    print(TEXT); print(); print(ver); print("\nwords in text:", len(TEXT.split()))


if __name__ == "__main__":
    main()
