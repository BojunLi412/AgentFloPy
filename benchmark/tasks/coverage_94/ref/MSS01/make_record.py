"""MSS01: the one source of the task text, the record and the key entry.  python make_record.py"""
import sys, json
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, answer_paragraph, write_record, write_key

TID = "MSS01"
KEYS = ["water_table_upper_sand_at_house_m", "water_level_pit_centre_m", "leakage_through_silt_L_per_s"]
TOL = {"water_table_upper_sand_at_house_m": ["abs", 0.05], "water_level_pit_centre_m": ["abs", 0.35],
       "leakage_through_silt_L_per_s": ["rel", 0.02]}

TEXT = """We are the dewatering subcontractor for a pumping-station shaft and need a steady-state groundwater model of the site before the pumps are ordered. Please build it in MODFLOW 6.

Ground (elevations in metres relative to ground level, which is flat at 0 m):
- 0 to -6 m: upper sand, horizontal hydraulic conductivity 3 x 10^-4 m/s, vertical 6 x 10^-5 m/s. It carries the shallow water table.
- -6 to -7.5 m: silt, hydraulic conductivity 2 x 10^-8 m/s in every direction. It stays saturated.
- -7.5 to -36 m: lower sand, horizontal hydraulic conductivity 1 x 10^-4 m/s, vertical 2 x 10^-5 m/s, resting on tight clay that passes no water.
Today the lower sand is confined by the silt, with a piezometric level of -6.5 m. During dewatering its level will be far below the base of the silt around the pit, so there it will be unconfined.

The pit for the shaft is a rectangle of interlocked steel sheet piles, 45 m by 35 m in plan, with its south-west corner at (x, y) = (280, 270) m and its north-east corner at (325, 305) m in the site grid (x to the east, y to the north). The piles reach from ground level down to -24 m and can be taken as watertight. The excavation floor will be at -18 m. Eight wells inside the piles, 0.3 m in diameter and screened from -24 to -36 m, each pump 6.5 L/s without interruption. They stand at (287.5, 277.5), (297.5, 277.5), (307.5, 277.5), (317.5, 277.5), (287.5, 297.5), (297.5, 297.5), (307.5, 297.5) and (317.5, 297.5).

Model the square 0 <= x <= 600 m, 0 <= y <= 600 m with cells of 5 m by 5 m and four layers: the upper sand, the silt, the lower sand from -7.5 to -24 m, and the lower sand from -24 to -36 m. In the outermost ring of cells hold the head at -1.5 m in the upper sand and at -6.5 m in both layers of the lower sand; the edge of the silt is closed. Recharge is negligible. The ground inside the piles need not be taken out of the model. We want the long-term steady state with all eight wells running.

Please report:
- `water_table_upper_sand_at_house_m`: the elevation of the water table in the upper sand under the neighbouring house at (237.5, 287.5), which stands on shallow footings. Counting rows from the north edge and columns from the west edge this is row 63, column 48.
- `water_level_pit_centre_m`: the groundwater level in the lower sand at the centre of the pit, (302.5, 287.5), row 63, column 61: the head in the model layer between -7.5 and -24 m. It has to end up below the excavation floor.
- `leakage_through_silt_L_per_s`: the total flow that passes downward from the upper sand through the silt into the lower sand over the whole model area; our permit limits how much we may draw from the upper aquifer.

""" + answer_paragraph([
    ("water_table_upper_sand_at_house_m", "elevation in m"),
    ("water_level_pit_centre_m", "elevation in m"),
    ("leakage_through_silt_L_per_s", "L/s")])

TRAPS = [
    ("unit_conversion",
     "Conductivities are given in m/s and well rates in L/s; they must be brought to one unit system (and the flow "
     "reported back in L/s). A model in metres and days with the rate left as 0.0065 (m3/s) or 6.5 (L/s) gives almost "
     "no drawdown and still looks plausible."),
    ("package_geometry",
     "The sheet piles are an HFB ring on the 32 cell faces around the 9 x 7 block of cells, in every model layer above "
     "the pile toe at -24 m (layers 1 to 3) and not in layer 4. A ring that stops at the silt (layers 1-2) leaves the "
     "lower sand open and the pit 5 m too wet; a ring in all four layers isolates the wells."),
    ("mf6_behavior",
     "Where the lower sand is drawn down below the base of the silt, MF6 still computes the seepage through the silt "
     "from the head of the lower sand (standard formulation by default, and always with NEWTON, which cannot be "
     "combined with PERCHED). The physically correct seepage (atmospheric pressure at the base of the silt) needs the "
     "standard formulation with the NPF option PERCHED; otherwise the leakage is 6 % too large and the drawdown under "
     "the house twice as large."),
]


def main():
    ans = json.loads((REF / TID / "answer.json").read_text())
    ver = json.loads((REF / TID / "verify.json").read_text())
    rec = {
        "id": TID, "tier": "M", "split": "dev",
        "application": ["dewatering"],
        "models": ["GWF"], "couplings": ["none"],
        "packages": ["NPF", "HFB", "MAW", "CHD"],
        "grid": ["DIS", "multilayer"],
        "category": ["steady_flow", "well_hydraulics"],
        "output": ["head", "flux_or_budget"],
        "features": ["heterogeneous", "anisotropic", "mixed_units"],
        "trap_types": [t for t, _ in TRAPS], "traps": [s for _, s in TRAPS],
        "text": TEXT, "keys": KEYS, "tol": TOL,
        "why_unambiguous": (
            "Grid, layers, conductivities, boundary cells and heads, the position and toe level of the piles and the "
            "well positions and rates are all prescribed; steady state; both reading points are cell centres of the "
            "prescribed grid and are also given as row and column; the leakage is defined over the whole model area "
            "(in steady state it equals the net inflow across the edges of the upper sand). The physics has one "
            "answer: the text says the silt stays saturated and the lower sand becomes unconfined below it, so the "
            "seepage through the silt is fixed by atmospheric pressure at its base. Everything the text leaves open "
            "was run (silt cell type, WEL instead of MAW, seconds or days, default solver closure, three sets of "
            "starting heads, VARIABLECV with and without DEWATERED, watertight as HYDCHR 0 or 1e-15, the block inside "
            "the piles switched off): no key moves by more than 0.42 of its tolerance."),
    }
    write_record(rec)
    r, ind = ver["refinement"], ver["independent"]["explicit_drain_barrier_injection"]
    oc = ver["open_choices"]
    verification = (
        "Reference: DIS 120x120x4 (5 m cells), standard formulation with NPF PERCHED, HFB ring (96 faces, layers 1-3), "
        "8 MAW wells, tight closure (1e-6 m, 1e-9 m3/s); MF6 budget discrepancy 0.00 %. "
        f"Answers: house {ans[KEYS[0]]:.3f} m, pit centre {ans[KEYS[1]]:.3f} m, leakage {ans[KEYS[2]]:.3f} L/s. "
        "State: no dry cell outside the pile ring (the 63 upper-sand cells inside the ring drain dry, as the soil "
        "there is cut off and excavated); silt head at least 0.79 m above the silt top outside the ring; upper sand "
        "at least 3.05 m saturated; lower sand inside the ring 5.26 m saturated above the pile toe; pumping levels "
        "in the wells -21.1 to -22.3 m (screen -24 to -36 m). "
        "Independent check of all three keys: the same model without PERCHED, with the silt-to-lower-sand connection "
        "cut by a vertical barrier wherever the lower sand is below the silt base, a drain at the silt base with the "
        "MF6 vertical conductance, and the drained water injected into the cell below (iterated until the zone and "
        f"the injection are stable): house {ind[KEYS[0]]['value']:.4f} m, pit {ind[KEYS[1]]['value']:.4f} m, "
        f"leakage {ind[KEYS[2]]['value']:.4f} L/s (differences below 0.001 tol). "
        f"Balance: leakage from FLOW-JA-FACE {ver['balance']['leakage_from_FLOW_JA_FACE_Lps']:.4f} L/s = net inflow "
        f"across the upper-sand edges {ver['balance']['net_inflow_across_upper_sand_edges_Lps']:.4f} L/s; sum of all "
        f"fixed-head inflow {ver['balance']['sum_of_all_fixed_head_inflow_Lps']:.3f} L/s = 52 L/s pumped. "
        "Analytical limit: evidence/perched_column.py (one column; PERCHED reproduces the hand value of the seepage "
        "with atmospheric pressure at the silt base to 0.5 %, the default and NEWTON reproduce the value driven by "
        "the lower head exactly). "
        "Grid refinement (the 5 m grid is prescribed): 2.5 m cells "
        f"{r['cells_2.5m'][KEYS[0]]['value']:.3f} / {r['cells_2.5m'][KEYS[1]]['value']:.3f} / "
        f"{r['cells_2.5m'][KEYS[2]]['value']:.3f}, 1.67 m cells {r['cells_1.67m'][KEYS[0]]['value']:.3f} / "
        f"{r['cells_1.67m'][KEYS[1]]['value']:.3f} / {r['cells_1.67m'][KEYS[2]]['value']:.3f}: at most "
        f"{max(r['cells_2.5m']['max_diff_over_tol'], r['cells_1.67m']['max_diff_over_tol']):.2f} tol. "
        f"Open choices ({len(oc)} runs, see verify.json): at most {ver['open_choices_max_diff_over_tol']:.2f} tol "
        "(VARIABLECV changes the pit level by 0.08 m; everything else below 0.05 tol). "
        "IMS presets as a solver might leave them (flopy default arguments, SIMPLE, MODERATE, COMPLEX): at most "
        f"{ver['solver_presets_max_diff_over_tol']:.2f} tol (COMPLEX, which leaves a balance error of "
        f"{abs(ver['solver_presets']['COMPLEX_preset']['budget_pct']):.1f} %; the others below 0.12 tol). "
        "Traps (traps/): rates not converted 36 tol; ring stops at the silt 14 tol; NEWTON 6.9 tol on the house "
        "water table and 3.0 tol on the leakage (standard formulation without PERCHED: 7.0 and 3.0 tol).")
    write_key(TID, {"answer": {k: ans[k] for k in KEYS}, "verification": verification, "runtime_s": 6})
    print("record and key entry written;", len(TEXT.split()), "words")


if __name__ == "__main__":
    main()
