"""XSS14: the one source of the task text; writes the record (drafts/special_sites/records/XSS14.json) and the key
entry (ref/XSS14/key_entry.json).  Run after model.py, traps/run_traps.py and verify.py."""
import json, sys
from pathlib import Path
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, INPUTS, answer_paragraph, write_record, write_key

TID = "XSS14"
HERE = REF / TID
TOL = {"age_mw3_yr": ["rel", 0.03], "age_mw9_yr": ["rel", 0.03], "age_mw10_yr": ["rel", 0.03],
       "mean_age_warm_springs_yr": ["rel", 0.03], "playa_et_m3_per_yr": ["rel", 0.02]}
RUNTIME_S = 5          # measured: python model.py takes 3.8 to 5.7 s on one core (flopy load and write + one MF6 run of 1 s)

TEXT = """I work for the State Geological Survey. We are compiling isotope ages (carbon-14, chlorine-36) of groundwater in the Alkali Flat basin and need model ages to set against them. Please simulate the groundwater age with our flow model of the basin and report a few numbers.

The model. `inputs/model/` holds the complete MODFLOW 6 simulation (`mfsim.nam`; one groundwater flow model, `alkali`; metres and years). It is the steady-state model that we calibrated to present-day heads; do not change its grid or its hydraulic properties. The grid is unstructured (DISU, 2,796 cells): in plan the cells are 1 km squares, and at every place there are only cells for the hydrogeologic units that exist there (upper basin fill, playa clay, lower basin fill in one or two cells, carbonate aquifer in two cells). Where a unit is missing, the cell above is connected directly to the next cell below, so the grid has no regular layers and the number of cells differs from place to place. The grid file gives the corner coordinates and the top and bottom elevation of every cell in metres (x to the east, y to the north). `inputs/hydrogeologic_units.csv` (columns `node`, `unit`) names the unit of every cell (`upper_fill`, `playa_clay`, `lower_fill`, `carbonate`); `node` is the MODFLOW cell number, counted from 1.

In the natural system, water enters the basin as recharge on the carbonate ranges and on the eastern hills (RCH package) and as underflow in the carbonate aquifer from the valley to the north (the general-head cells with the boundname `underflow_in`). It leaves by evapotranspiration from the playa and from the phreatophyte meadows next to it (EVT package, boundnames `playa` and `phreatophytes`), at Warm Springs and Willow Seeps (DRN package, boundnames `warm_springs` and `willow_seeps`) and as underflow to the south (general-head cells `underflow_out`).

What we need. The water we sampled is thousands of years old, so the ages must be those of the natural flow system, as it was before the irrigation wells in the valley started pumping in the 1960s; nothing else in the basin has changed since then. Simulate the age directly with a solute-transport model on the steady natural flow field: age is the transported quantity, and it increases by one year per year everywhere in the groundwater (a zero-order source of 1 per unit time). Use
- effective porosity 0.25 in the upper basin fill, 0.40 in the playa clay, 0.18 in the lower basin fill and 0.02 in the carbonate aquifer;
- longitudinal dispersivity 200 m for flow in any direction, horizontal transverse dispersivity 20 m, vertical transverse dispersivity 2 m (take 2 m also for the transverse spreading of water that moves vertically), no molecular diffusion;
- the standard numerical formulation of the program: upstream weighting for advection and the XT3D form of the dispersion term;
- age zero for recharge, and an age of 9,000 years for the water that enters across the northern boundary (`underflow_in`) at the moment it enters; water that leaves the basin (evapotranspiration, springs and seeps, underflow to the south) leaves with the age it has there.

We want steady-state ages: carry the age simulation far enough that the reported ages do not change by more than 0.1 % when it is carried ten times further. The flow solution behind them must be well converged: the volume budget in the flow listing has to close with a discrepancy of 0.00 %, and tighter closure criteria should not change the results.

Report
- the age at three of the sampled wells, MW-3, MW-9 and MW-10, each taken as the simulated age of the model cell that contains the midpoint of the well screen. `inputs/sample_wells.csv` lists the sampled wells: `well`, `x_km` and `y_km` (the coordinates of the grid file, but in kilometres) and `screen_mid_elev_m` (elevation of the midpoint of the screen, metres);
- the flow-weighted mean age of Warm Springs: the sum of discharge times cell age over the `warm_springs` drain cells, divided by their total discharge;
- the evapotranspiration from the playa in the natural state (the `playa` cells only, without the meadows), in cubic metres per year.

"""
KEYDESC = [("age_mw3_yr", "age at well MW-3, years"), ("age_mw9_yr", "age at well MW-9, years"),
           ("age_mw10_yr", "age at well MW-10, years"),
           ("mean_age_warm_springs_yr", "flow-weighted mean age of Warm Springs, years"),
           ("playa_et_m3_per_yr", "natural evapotranspiration from the playa, m3 per year")]

TRAPS = [
    ("mf6_behavior",
     "MF6 transport has no steady-state option: a steady-state flow period does not make the age steady and the age can never "
     "exceed the elapsed simulation time. With the delivered time discretisation (1 step of 1 yr) all ages are below 1 yr; a "
     "100,000-yr run (11 times the inflow age) still leaves the old water at MW-9 11 % short. The run must end far beyond "
     "the oldest residence time (or use very long implicit steps)."),
    ("mf6_behavior",
     "The 'vertical transverse dispersivity' of horizontally flowing water is ATH2 in the MF6 DSP package; ATV only acts where "
     "the flow is vertical, and an ATH2 that is not given is silently set to ATH1. Entering alpha_L, alpha_TH, alpha_TV as ALH, "
     "ATH1, ATV mixes the water vertically with 20 m instead of 2 m."),
    ("inlet_type",
     "The 9,000-yr age belongs to the inflowing water (flux-type inlet: an auxiliary variable of the GHB package named in the "
     "SSM sources). Fixing the age of the 18 boundary cells at 9,000 yr (CNC) ignores the recharge and leakage that also "
     "enter those cells and makes the carbonate water downstream too old."),
    ("grid_numbering",
     "The wells must be assigned to DISU nodes from x, y and the screen elevation with the cell polygons and the top and "
     "bottom of every node; there are no layers (2,796 nodes on 742 plan positions). Taking the first node at (x, y), or "
     "regular-layer arithmetic, reads another unit."),
    ("solver_convergence",
     "The delivered closure criteria (OUTER_DVCLOSE 0.5 m, INNER_DVCLOSE 0.25 m, INNER_RCLOSE 2e5 m3/yr) are harmless for the "
     "delivered run, which starts from its own solution, but the run without wells then stops after 3 outer iterations with a "
     "budget discrepancy of 7.5 % and still ends normally; the ages are 4 to 9 % too old and the playa ET 3.5 % too low. The "
     "text asks for a 0.00 % budget."),
    ("existing_model_setting",
     "The delivered model is the present-day model: it contains the irrigation wells (WEL package, 3.4e6 m3/yr), which the "
     "text does not list among the natural budget terms. The natural flow system asked for needs the model without them."),
    ("missing_ssm",
     "The age of the northern inflow reaches the transport model only if the GHB package is named in the SSM sources (or "
     "given an SPC file); an auxiliary variable alone, or no entry, lets the inflow enter with age 0 without a message, and "
     "the carbonate water and the springs come out thousands of years too young."),
    ("output_extraction",
     "The EVT package holds the playa (60 cells) and the phreatophyte meadows (46 cells); the EVT total of the budget is "
     "84 % larger than the playa ET asked for. The playa cells must be picked by boundname from the cell-by-cell record."),
]


def main():
    ans = json.loads((HERE / "answer.json").read_text())
    ver = json.loads((HERE / "verify.json").read_text())
    info = json.loads((HERE / "reference_info.json").read_text())
    traps = sorted((HERE / "traps").glob("trap*.json"))
    assert len(traps) == len(TRAPS)
    margins = []
    for p in traps:
        t = json.loads(p.read_text())
        assert t["proven"], p.name
        margins.append((t["trap"], t["name"], round(t["max_shift_over_tol"], 2)))
    inputs = sorted(str(p.relative_to(INPUTS / TID)) for p in (INPUTS / TID).rglob("*") if p.is_file())
    assert "model/mfsim.nam" in inputs
    text = TEXT + answer_paragraph(KEYDESC)
    rec = {
        "id": TID, "tier": "X", "split": "test",
        "application": ["groundwater_age", "regional_budget", "evapotranspiration"],
        "models": ["GWF", "GWT"], "couplings": ["GWF-GWT"],
        "packages": ["DISU", "NPF", "RCH", "EVT", "DRN", "GHB", "MST", "ADV", "DSP", "SSM"],
        "grid": ["DISU", "multilayer"], "category": ["solute_transport", "steady_flow"],
        "output": ["concentration", "flow_weighted_concentration", "flux_or_budget"],
        "features": ["coupled_models", "irregular_domain", "input_files", "existing_model", "heterogeneous"],
        "trap_types": [t for t, _ in TRAPS], "traps": [d for _, d in TRAPS],
        "inputs": inputs, "text": text, "keys": [k for k, _ in KEYDESC], "tol": TOL,
        "why_unambiguous": (
            "The grid, the K field and all boundaries are those of the delivered model, so nothing about the flow is left to "
            "the solver except the two things the text asks for (natural state without the irrigation wells; a budget closed to "
            "0.00 %). For the age model the text fixes the method (zero-order source of 1 per year in the water), the porosity "
            "of every unit, the three dispersivities, no diffusion, the numerical formulation (upstream, XT3D), the age of "
            "every inflow (recharge 0, northern underflow 9,000 yr; in the reference no water enters anywhere else) and how "
            "outflow is treated. Steady state is unique and does not depend on the time stepping. Every reported quantity is "
            "defined (cell that contains the screen midpoint; discharge-weighted mean over the named drain cells; ET of the "
            "named cells). Choices left open (ATV for vertical flow, the auxiliary value on outflow cells, closure of the "
            "transport solver, coupling in one simulation or through saved flows) move the keys by less than "
            f"{ver['E_open_choices']['worst_over_tol']:.2f} x tol."),
    }
    write_record(rec)
    A, C, D1, D2, D3, D4, F = (ver["A_time"], ver["C_flow_closure"], ver["D1_own_upstream_solver_no_dispersion"],
                               ver["D2_age_balance"], ver["D3_springs_from_transport_budget"],
                               ver["D4_playa_et_from_heads"], ver["F_refined_grids_information"])
    fg = "; ".join(f"{k} ({v['nodes']} nodes): " + ", ".join(f"{kk.replace('_yr', '').replace('_m3_per', '')} {vv * 100:+.1f} %"
                                                            for kk, vv in v["rel"].items())
                   for k, v in F.items() if "rel" in v)
    fo = F["plan x2, vertical x1"]["objects"]["playa_area_km2"], F["delivered grid (plan x1, vertical x1)"]["objects"]["playa_area_km2"]
    verification = (
        f"Reference: delivered model without the WEL package, tight closure (flow budget discrepancy "
        f"{info['flow_budget_discrepancy_percent']:.2f} %), GWF-GWT exchange, 40 steps growing by 1.6 to 1e9 yr (last-step change "
        f"of the keys {info['last_step_rel_change']:.1e}). State: no dry cell (smallest saturated thickness "
        f"{info['min_sat_thickness']:.0f} m), water table at least {-info['max_head_above_land']:.1f} m below land, ages "
        f"{info['age_min']:.0f} to {info['age_max']:.0f} yr, inflow only at the 18 northern cells. "
        f"Time: one single step of 1e12 yr, 400 equal steps to 2e6 yr and two other series change the keys by at most "
        f"{A['worst_over_tol']:.1e} x tol. Route: transport from the saved budget (FMI) instead of the exchange: "
        f"{ver['B_route_fmi']['worst_over_tol']:.1e} x tol. Flow closure 1e-3 m / 100 m3/yr, 1e-2 m / 1000 m3/yr and MF6 "
        f"'moderate': at most {C['worst_over_tol']:.3f} x tol. Independent checks: (1) all age keys without dispersion from an "
        f"own sparse upstream solver fed with the MF6 cell-by-cell flows agree with MF6 to "
        f"{max(abs(v) for v in D1['rel_diff'].values()):.1e} (all cells {D1['max_rel_diff_all_cells']:.1e}); (2) age balance of "
        f"the basin, sum over outlets of Q x age = pore volume + inflow x 9000 yr, closes to {D2['rel_error']:.1e} (mean age of "
        f"all outflow {D2['mean_age_all_outlets_yr']:.0f} yr; pore volume over throughflow {D2['pore_volume_over_throughflow_yr']:.0f} yr); "
        f"(3) Warm Springs mean age from the SSM mass budget of the transport model: {D3['rel_diff']:.1e}; (4) playa ET "
        f"recomputed from the heads with the linear ET function: {D4['rel_diff']:.1e}, flow budget in - out {D4['in_minus_out']:.2g} m3/yr. "
        f"Open choices (ATV 20 m, auxiliary age on outflow cells, transport solver closure, flow-imbalance correction): at most "
        f"{ver['E_open_choices']['worst_over_tol']:.2f} x tol. The grid is part of the delivered model; for information, the same "
        f"basin generated on refined grids gives: {fg} (the delivered 1 km grid is not grid-converged; e.g. the playa covers "
        f"{fo[1]:.0f} km2 on it and {fo[0]:.1f} km2 on the 500 m grid; the request therefore fixes the grid). Traps (max shift/tol): " +
        ", ".join(f"{n} {nm} {m}" for n, nm, m in margins) + ".")
    write_key(TID, {"answer": ans, "verification": verification, "runtime_s": RUNTIME_S})
    print(len(text.split()), "words")
    print(verification)
    print("smallest trap margin:", min(m for _, _, m in margins))


if __name__ == "__main__":
    main()
