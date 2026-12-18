"""XSS13: the one source of the task text, the record and the key entry.  Run:  python make_record.py"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M
import common as C

TEXT = """I am the hydrogeologist of the Cedar Flats water utility. Our consultant has handed over the calibrated MODFLOW 6 groundwater flow model of the Cedar Flats valley; it is in `inputs/model/`, complete and runnable. We now want to know how old the water is that our wellfield pumps and that we sample in two monitoring wells, and we would like you to get this by direct simulation of groundwater age with MODFLOW 6 on that model.

The model. Feet and days. It is one simulation with two flow models. `regional` covers the outwash valley with 500 ft cells; `wellfield` is a finer grid that replaces a block of the regional grid around our three production wells. The two are coupled by a GWF-GWF exchange with ghost-node correction (`nested.gwfgwf`, `nested.gnc`). Both grids are in State Plane coordinates in feet (origins in the DIS files). From the top down the aquifer consists of an upper sand, a silty fine sand and a lower sand and gravel. Water enters as recharge and leaves to the river, to the wells and across the eastern end of the valley. The simulation has two steady-state stress periods: period 1 is the pre-development state without the wellfield, which was used for calibration; period 2 has the three production wells at their present rates.

What we want. Steady-state groundwater age for the present pumping condition, that is for the flow field of period 2 as if it went on indefinitely, simulated with transport models on both grids. Age is zero where water enters the aquifer (recharge, and also any water that might enter from the river or the eastern boundary) and it grows by one day per day that the water spends in the aquifer, i.e. a zero-order source of 1 per unit time in the water, everywhere in both grids. Use upstream weighting for advection (the MODFLOW 6 default), a longitudinal dispersivity of 100 ft for flow in any direction, a horizontal transverse dispersivity of 10 ft and a vertical transverse dispersivity of 1 ft, and no molecular diffusion. Do not change the flow system itself (grids, hydraulic properties, boundary conditions, pumping rates).

Accuracy. The ages must be numerically reliable to about 1 %. They must be at steady state: they must not change by more than 0.2 % when the simulated time is doubled. The water budgets of the two flow models and the mass budgets of the transport models must close to within 0.05 % (rate discrepancy in the listing files).

Files. `inputs/model/`: the simulation. `inputs/wells.csv`: the production wells (well, x_ft, y_ft, rate_gpm), for orientation; the pumping rate of every well cell is in the WEL file of the wellfield model, with the well name as boundname. `inputs/monitoring_wells.csv`: the two monitoring wells (well, x_ft, y_ft, screen_centre_elev_ft), in the same coordinates as the grids.

Please report, in years (1 year = 365.25 days):
- the flow-weighted mean age of the water pumped by the three production wells together: the sum over all cells of the WEL package of (pumping rate of the cell x simulated age in that cell), divided by the sum of the pumping rates;
- the same for well PW-3 alone;
- the simulated age at monitoring wells MW-R7 and MW-W2, each as the value of the model cell that contains the screen centre, without interpolation.

"""
KEYDESC = [("age_wellfield_yr", "flow-weighted mean age of the water pumped by the three wells, years"),
           ("age_pw3_yr", "flow-weighted mean age of the water pumped by PW-3, years"),
           ("age_mw_r7_yr", "age at MW-R7, years"), ("age_mw_w2_yr", "age at MW-W2, years")]
TEXT = TEXT + C.answer_paragraph(KEYDESC)

TRAPS = [
    ("mf6_behavior", "In MF6 the dispersivity that spreads solute across the layers when water moves along them is ATH2; ATV acts only on vertically moving water. If the 1 ft vertical transverse dispersivity is entered as ATV alone, ATH2 silently defaults to ATH1 = 10 ft, vertical mixing is ten times too strong and the ages shift by 9 to 16 % (pumped water younger, MW-W2 older)."),
    ("mf6_behavior", "The wells exist only in 'BEGIN period 2' of the WEL file. MF6 reads period blocks as the periods arrive and gives no message for a block beyond NPER: if TDIS is rewritten with a single long period and the WEL file is left as it is, the age run has no pumping (wellfield age 168 instead of 100 years). The same result follows if period 1 is made the long one."),
    ("exchange_setup", "The two transport models need their own GWT-GWT exchange with the connection list of the GWF-GWF exchange (same cells, same order, GWFMODELNAME1/2). Without it MF6 still runs to normal termination: water that crosses the nested boundary arrives in the wellfield model with age 0 (wellfield age 15 instead of 100 years) and the age it should carry out of the regional model piles up there."),
    ("grid_numbering", "The monitoring wells are given in State Plane coordinates and an elevation: the cell has to be found with the grid origin of the right model (MW-W2 lies in the wellfield grid, where the regional grid is inactive), rows counted from the north, and the layer from that cell's own bottoms, which vary from cell to cell. Counting rows from the south gives 101 instead of 145 years at MW-R7 and 73 instead of 78 years at MW-W2."),
    ("existing_model_setting", "The delivered flow.ims closes at 0.05 ft and 1,000 ft3/d, enough for the head match it was built for, but the flow models then end with water-budget errors of -2.7 % and -3.8 %. The transport models inherit these as sources of age-free water (MW-W2 13 % too young, the pumped water 4 % off). The flow solver has to be tightened until the budgets close. The effect is largest when the long period is run in one or a few time steps (2.7 tolerances with one step, 2.0 with five); with ten or more time steps the flow solution is solved again in every step and creeps to convergence, and the shift falls below the tolerance."),
    ("time_discretization", "GWT has no steady-state option and the age cannot exceed the simulated time: the oldest water in the model is about 230 years old, and a run of 200 years gives ages 8 to 12 % too low. One single time step also has to be far longer than the ages (one step of 1,000 years is still 8 % low); the stated doubling test shows both."),
    ("grid_numbering", "The wellfield grid has 13 layers where the regional grid has 7: a monitoring well of the wellfield grid has to be placed by its screen elevation in the layers of that grid. MW-W2 read with the layer number its elevation has in the regional grid (layer 4) lies two refined layers too high and gives an age 12 % too low (2.4 tolerances)."),
]

rec = {
    "id": "XSS13", "tier": "X", "split": "test",
    "application": ["groundwater_age", "refinement_multimodel"],
    "models": ["GWF", "GWT"], "couplings": ["GWF-GWF", "GWT-GWT", "GWF-GWT"],
    "packages": ["NPF", "GNC", "MST", "ADV", "DSP", "SSM", "WEL", "RCH", "RIV", "GHB"],
    "grid": ["DIS", "multilayer"],
    "category": ["solute_transport", "multi_model", "steady_flow"],
    "output": ["concentration", "flow_weighted_concentration"],
    "features": ["coupled_models", "irregular_domain", "input_files", "existing_model", "needs_clarification", "heterogeneous"],
    "trap_types": [t for t, _ in TRAPS], "traps": [d for _, d in TRAPS],
    "inputs": ["model/mfsim.nam", "wells.csv", "monitoring_wells.csv"],
    "text": TEXT, "keys": list(M.KEYS), "tol": M.TOL,
    "why_unambiguous": ("The flow system is the delivered model and must not be changed; the request fixes the age definition (zero at every "
                        "inflow, one day per day in the water), the advection scheme, the three dispersivities, the stress period, the "
                        "accuracy (steady state by a doubling test, budgets within 0.05 %), the length of a year, the weighting of the "
                        "pumped-water age and how a monitoring well is read (cell value; both screens are cell centres). The one value "
                        "that is deliberately missing is the effective porosity (the ages are proportional to it); it is given on "
                        "request. Everything else that is open moves the keys by less than 0.3 tolerance: XT3D on or off, ATV, the "
                        "options of the GWT-GWT exchange, transport closure, one long period with the wells moved to it, many time "
                        "steps instead of one."),
}
assert rec["keys"] == [k for k, _ in KEYDESC]
for w in ("porosity", "porous", "pore"):
    assert w not in TEXT.lower(), w            # the text must not hint at the missing value
C.write_record(rec)

ans = json.loads((HERE / "answer.json").read_text())
ver = json.loads((HERE / "verify.json").read_text())
tr = [json.loads(p.read_text()) for p in sorted((HERE / "traps").glob("trap*.json"))]
assert len(tr) == len(TRAPS) and all(t["comfortable"] for t in tr) and [t["trap_type"] for t in tr] == rec["trap_types"]
ref_ = ver["refinement"]; ind = ver["independent"]; oc = ver["open_choices"]; por = ver["missing_value_porosity"]
verification = (
    f"Reference: delivered flow simulation with the flow solver tightened (budget error 0.00 %), two GWT models, GWT-GWT exchange, one "
    f"time step of 1e7 years in period 2, porosity 0.22. Run length: 1e6 years in one step, 1e8 years in one step and 2,000 years in "
    f"100 steps all agree within {max(ver['run_length'][k]['max_shift_over_tol'] for k in ('one_step_1e6_yr', 'one_step_1e8_yr', '2000_yr_100_steps'))} tol. "
    f"Grid refinement of the flow simulation and the age models: plan x 3 {ref_['plan_x3']['max_shift_over_tol']} tol, layers x 3 "
    f"{ref_['layers_x3']['max_shift_over_tol']} tol, both {ref_['plan_x3_layers_x3']['max_shift_over_tol']} tol. Independent checks: "
    f"(a) flow-weighted mean age of all discharge {ind['global_age_balance']['mean_age_all_discharge_yr']:.3f} yr against water volume "
    f"in storage / total discharge {ind['global_age_balance']['water_volume_over_discharge_yr']:.3f} yr (volume from grids, heads and "
    f"porosity); (b) the same site on one 166.7 ft, 13-layer grid without GWF-GWF, GNC or GWT-GWT: {ind['single_grid']['max_shift_over_tol']} "
    f"tol (shifts {ind['single_grid']['shift_percent']} %). Open choices (max shift/tol): "
    + ", ".join(f"{k} {x['max_shift_over_tol']}" for k, x in oc.items())
    + f". Missing value: porosity 0.15 to 0.35 moves every key by -32 % to +59 % (0.20: {por['0.2']['max_shift_over_tol']} tol, 0.25: "
    f"{por['0.25']['max_shift_over_tol']} tol, 0.30: {por['0.3']['max_shift_over_tol']} tol). States: ages {ver['states']['age_reg_age_min_yr']:.1f} to "
    f"{ver['states']['age_reg_age_max_yr']:.0f} yr, no negative values, all four budgets 0.00 %, no inflow from river or GHB, water "
    f"table at least 6 ft below land surface and 12 ft above the bottom of layer 1. Traps (max shift/tol): "
    + ", ".join(f"{t['name']} {t['max_shift_over_tol']:.1f}" for t in tr) + ".")
C.write_key("XSS13", {
    "answer": ans, "verification": verification, "runtime_s": 5,
    "clarifications": [{
        "about": "effective porosity of the aquifer (the simulated ages are proportional to it; no flow file contains it)",
        "keywords": [["poros", "pore", "void", "specific yield", "mobile water", "water content", "storage coefficient", "n_e"]],
        "answer": "Use an effective porosity of 0.22 for all three units (upper sand, silty fine sand, lower sand and gravel), in both grids."}],
})
print(len(TEXT.split()), "words; min trap margin", min(t["max_shift_over_tol"] for t in tr))
