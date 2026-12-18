"""XSS15: the one source of the task text, the record and the key entry. Run after make_inputs.py, model.py,
verify.py and traps/run_traps.py:   python make_record.py"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import answer_paragraph, write_record, write_key
from tol import KEYS, TOL
import model as M

assert M.DEPTHS_CM == [100, 150, 200, 250, 300, 350, 600, 900] and (M.H_LEFT, M.H_RIGHT) == (4.9, 4.7)
assert (M.KH, M.KV, M.SY, M.SS, M.POR) == (5.0, 0.5, 0.33, 1.0e-5, 0.38) and M.THRESH == 2.0

TEXT = """Leaching trial F-3 at our research station: we irrigated a plot by sprinkler in 2022 and 2023 and put a bromide tracer out with two of the irrigations. We want a MODFLOW 6 model of the unsaturated zone and the shallow groundwater below the plot (unsaturated-zone flow and transport packages on top of a groundwater flow and transport model) to compare with our samplers. The model is a vertical cross-section along the direction of groundwater flow.

Section. The section is 210 m long (x from 0 to 210 m) and 1 m wide: one row of 21 columns of 10 m. The land surface is level at 9.00 m and the base of the sand is 9 m below ground. Use eight layers with their bottoms at 100, 150, 200, 250, 300, 350, 600 and 900 cm below the land surface. The irrigated plot lies between x = 80 m and x = 130 m; the rest of the section is not irrigated.

Soil. `inputs/soil_profile.csv` gives the two soil horizons, one row each: depth range (cm below ground), saturated hydraulic conductivity Ks (cm/h), saturated and residual water content, the Brooks-Corey exponent, and the water content on 1 January 2022 (which holds for the soil above the water table). A model layer has the properties of the horizon in which it lies. Water moves vertically through the unsaturated zone (kinematic-wave approach with the Brooks-Corey conductivity function, Ks being the vertical conductivity). Simulate the unsaturated zone in every column and in every layer from the land surface down to and including layer 7, in which the water table lies. The plot was levelled, take 1 cm for the depth of the surface depressions. The soil cannot take in water faster than the Ks of the surface horizon: water that is applied faster runs off into the field drains and is lost, together with the bromide dissolved in it, so that only the water that infiltrates brings its bromide into the soil.

Groundwater. For flow below the water table the sand has a horizontal hydraulic conductivity of 5 m/d and a vertical one of 0.5 m/d, a specific yield of 0.33, a specific storage of 1.0e-5 1/m and a porosity of 0.38 (all layers). The groundwater level is held at 4.90 m in the first column and at 4.70 m in the last column, in layers 7 and 8; the section has no other inflow or outflow below ground. Start with a water table that falls in a straight line between these two columns.

Record. `inputs/field_record.csv` has one row per day from 1 January 2022 to 31 December 2023 with the columns `date`, `rain_mm` (rain of the day; it falls at a constant rate over the 24 hours on the whole section), `pet_mm` (potential evapotranspiration of the day, constant rate over the 24 hours, whole section), `irrigation_mm` (water put on the plot that day by the sprinklers, at a constant rate), `irrigation_start_hour` and `irrigation_hours` (start of the irrigation in hours after midnight and its duration), and `bromide_mg_per_L` (bromide in the irrigation water). The same crop grows on the whole section and takes its water from the top 80 cm of the soil: evapotranspiration runs at the potential rate as long as the water content there is above 0.12 and stops at that water content; there is no evapotranspiration from the groundwater.

Tracer. With the first two irrigations of 2022 (25 and 31 May) potassium bromide was dosed into the irrigation water at 120 mg/L of bromide, 10.8 g of bromide per square metre of plot in total. Rain and all other irrigation water carry no bromide, the soil water and the groundwater hold none at the start, and the groundwater that enters at the upstream end has none. Bromide does not sorb or decay and is not taken up by the crop (it stays in the soil water when water is lost to evapotranspiration). Neglect dispersion and diffusion; the standard upstream-weighted advection scheme is what we use.

Numerics. Simulate 1 January 2022 00:00 to 31 December 2023 24:00 with time steps of one day at most; adaptive time stepping is fine. Make sure that the time steps and the numerical settings of the unsaturated-zone solution (its wave numbers) are fine enough that the reported numbers no longer change. One-day steps, with shorter steps during the irrigations, are fine enough in time; check the wave numbers by doubling them.

Please report:
- the cumulative recharge that reaches the water table below the plot over the two years, as a depth of water over the plot area;
- the groundwater head in observation well OW1 (x = 105 m, screened 4.5 to 5.0 m below ground; use the model cell that contains the screen) at the end of 15 September 2023;
- the bromide concentration of the soil water at suction cup SC1 (x = 105 m, 2.25 m below ground; the unsaturated-zone cell that contains it) at the end of 30 November 2022;
- the bromide concentration in OW1 at the end of 31 December 2023;
- the time at which the bromide concentration in OW1 first exceeds 2.0 mg/L, in days after 1 January 2022 00:00 (interpolate linearly between the values at the end of each day).

""" + answer_paragraph([
    ("recharge_plot_mm", "cumulative recharge below the plot, mm"),
    ("head_ow1_m", "head in OW1 at the end of 15 September 2023, m"),
    ("bromide_cup_mg_per_L", "bromide at SC1 at the end of 30 November 2022, mg/L"),
    ("bromide_ow1_mg_per_L", "bromide in OW1 at the end of 31 December 2023, mg/L"),
    ("t_exceed_d", "time at which bromide in OW1 first exceeds 2.0 mg/L, days after 1 January 2022 00:00")])

TRAPS = [
    ("mf6_behavior", "UZT and rejected infiltration: if the full sprinkler rate is given to UZF, MF6 rejects what exceeds VKS, and UZT takes that water out at the concentration of the top UZF cell (while its budget books it at the infiltration concentration). Every later irrigation then flushes bromide out of the soil and the package's solute budget does not close. The applied rate has to be capped at Ks by the modeller (or the rejected mass corrected)."),
    ("mf6_behavior", "A UZT INFILTRATION concentration stays in force for a cell until another value is given (an empty period block does not clear it): without setting it back to 0 after each tracer irrigation all later rain and irrigation carry 120 mg/L."),
    ("data_issue", "The bromide column of field_record.csv is labelled mg/L but holds g/L (0.12): the request states 120 mg/L and 10.8 g/m2 (= 2 x 45 mm x 120 mg/L). Used as labelled, every concentration is 1000 times too small and the 2 mg/L threshold is never reached."),
    ("unit_conversion", "Ks is tabulated in cm/h, depths in cm, the record in mm and hours: 0.6 cm/h is 0.144 m/d (and 6 mm/h against a sprinkler rate of 9 mm/h); converting only the length (0.006 m/d) makes the soil reject most of the rain."),
    ("time_discretization", "The irrigations must be resolved as 5 to 6 hour applications: averaged over the day the rate (45 mm/d) is far below Ks (144 mm/d), nothing runs off, and a third more irrigation water and bromide enter the soil."),
    ("package_geometry", "The unsaturated zone needs stacked UZF cells in layers 1 to 7 of every column (LANDFLAG 1 only at the top, IVERTCON to the cell below); with UZF cells in the top layer only, the water leaving the first metre reaches the water table at once and the bromide is not routed through the profile."),
    ("default_values", "UZF evapotranspiration is off unless SIMULATE_ET is given: the PET, extinction depth and extinction water content are read and silently ignored."),
    ("default_values", "NTRAILWAVES at the default 7 (the value flopy writes and the manual recommends) is not converged here: root-zone ET and drainage change until about 15 trailing waves; NWAVESETS at the default 40 stops the run. The response to the wave number is not smooth: the trap is proven at exactly the default (1.8 tol); from 11 trailing waves up every setting passes."),
    ("mf6_behavior", "Without the Newton-Raphson formulation MF6 makes the groundwater cells above the water table inactive (they are dry at the start) and skips the UZF cells that sit in them: the run ends normally, but only a few per cent of the recharge and no bromide reach the water table (second review; the request does not name the formulation)."),
]

ans = json.loads((HERE / "answer.json").read_text())
V = json.loads((HERE / "verify.json").read_text())
tr = sorted((HERE / "traps").glob("trap*.json"), key=lambda p: int(p.name[4:].split("_")[0]))
tj = [json.loads(p.read_text()) for p in tr]
trap_txt = "; ".join(f"trap {t['trap']} {t['name']} {min(t['max_shift_over_tol'], 999):.1f} x tol" for t in tj)
rf, oc, ind, st = V["refinement"], V["open_choices"], V["independent"], V["states"]
bb = ind["bromide_balance_end_g"]
verification = (
    f"Reference: flopy 3.11 / MF6 6.8.1, 8 x 21 cells, 147 stacked UZF cells (layers 1-7), UZT, ATS in all {802} stress periods "
    f"({V['time_steps_reference']} time steps), NTRAILWAVES 15, NWAVESETS 300; applied rates capped at Ks by the script (UZF rejects nothing). "
    f"Refinement (max shift/tol over the keys): steps at most 0.5 d {rf['dtmax_0.5d']['max']}, 0.25 d {rf['dtmax_0.25d']['max']}; "
    f"NTRAILWAVES 20 {rf['ntrail_20']['max']}, 30 {rf['ntrail_30']['max']}; NWAVESETS 600 {rf['nwave_600']['max']} (all < 0.5; NTRAILWAVES 10 gives {rf['ntrail_10']['max']}). "
    f"Independent checks: infiltration on the plot by hand from the CSV {ind['infiltration_plot_by_hand_mm']:.1f} mm = model {ind['infiltration_plot_model_mm']:.1f} mm; "
    f"recharge from infiltration - ET - change of stored water (UZF volumes) differs by {ind['recharge_rel_diff']:+.1e}; "
    f"bromide into the soil by hand {ind['bromide_into_soil_by_hand_g_per_m2']:.2f} g/m2 = model; an independent implicit mixing-cell calculation of the plot-centre column "
    f"(MF6 water fluxes and volumes) gives the SC1 concentration within {ind['cup_rel_diff']:+.1e} and the mass passed to groundwater within "
    f"{ind['mass_to_groundwater_centre_column_g']['rel_diff']:+.1e}; bromide balance at the end: applied {bb['applied_by_hand']:.1f} g = soil {bb['in_soil_water']:.1f} + groundwater "
    f"(from concentrations, heads and porosity) {bb['in_groundwater_from_concentrations']:.1f} + boundary {bb['left_at_boundary']:.4f} (error {bb['rel_error']:+.1e}); "
    f"groundwater storage gain from the heads x SY {ind['groundwater_balance_m3']['storage_gain_from_heads_SY']:.2f} m3 against recharge - boundary flow "
    f"{ind['groundwater_balance_m3']['storage_gain_by_balance']:.2f} m3. "
    f"Open choices (max shift/tol): fixed steps without ATS {oc['fixed_steps_no_ats']['max']}, UZF cells also in layer 8 {oc['uzf_also_in_layer_8']['max']}, "
    f"SIMULATE_ET without UNSAT_ETWC {oc['simulate_et_keyword_only']['max']}, LINEAR_GWET added {oc['linear_gwet_added']['max']}, closure x 0.1 {oc['closure_x0.1']['max']}, "
    f"shorter first step of an irrigation {oc['first_step_of_set_0.005d']['max']} (all < 0.5). "
    f"Data problem: with the bromide column as labelled the concentrations are 1000 times too small and the threshold is never reached "
    f"(shift/tol {min(V['data_problem']['bromide_as_labelled']['max'], 999):.0f}); the only repair consistent with both statements of the request (120 mg/L, 10.8 g/m2) is to read the column as g/L. "
    f"Traps: {trap_txt}. States: no rejected infiltration in the reference, water table between {st['head_min_max_layer7'][0]:.2f} and {st['head_min_max_layer7'][1]:.2f} m "
    f"(inside layer 7, top 5.50 m), cell-mean water contents {st['water_content_min_max'][0]:.3f} to {st['water_content_min_max'][1]:.3f}, smallest concentration {st['concentration_min']:.1e} mg/L, "
    f"{st['ats_failed_steps']} failed time steps, SC1 peak {st['cup_peak_mg_per_L_and_day'][0]:.1f} mg/L on day {st['cup_peak_mg_per_L_and_day'][1]:.0f}, "
    f"OW1 peak {st['ow1_peak_mg_per_L_and_day'][0]:.2f} mg/L on day {st['ow1_peak_mg_per_L_and_day'][1]:.0f}."
)

rec = {
    "id": "XSS15", "tier": "X", "split": "test",
    "application": ["vadose", "evapotranspiration"],
    "models": ["GWF", "GWT"], "couplings": ["GWF-GWT"],
    "packages": ["NPF", "STO", "CHD", "UZF", "UZT", "ATS", "ADV", "MST", "SSM"],
    "grid": ["DIS", "multilayer"], "category": ["vadose_zone", "solute_transport", "transient_flow"],
    "output": ["concentration", "flux_or_budget", "head", "time_to_threshold"],
    "features": ["transient", "input_files", "hidden_issue", "coupled_models", "mixed_units", "heterogeneous"],
    "trap_types": [t for t, _ in TRAPS], "traps": [d for _, d in TRAPS],
    "inputs": ["field_record.csv", "soil_profile.csv"],
    "text": TEXT, "keys": KEYS, "tol": TOL,
    "why_unambiguous": (
        "Grid, layers, soil and aquifer properties, boundaries, initial state, forcing conventions (rates constant over the "
        "day or the irrigation), the fate of water and bromide that cannot infiltrate, the ET rule, the transport "
        "assumptions, the places and times of every reported number are stated; the numerical resolution is fixed by a "
        "convergence requirement and the reference is converged (time step and wave numbers) well inside half a tolerance. "
        "Fixed steps or ATS, UZF cells below the water table, the ET keywords and the solver closure do not change the keys. "
        "The one inconsistency in the data (bromide column in g/L under a mg/L label) has a single repair that agrees "
        "with both the concentration and the total dose given in the request."),
}
key = {
    "answer": {k: ans[k] for k in KEYS}, "reference_script": "ref/XSS15/model.py", "verification": verification,
    "runtime_s": round(V["wall_s_reference"]),
    "expected_issues": [{
        "description": "The column bromide_mg_per_L of field_record.csv holds 0.12 on the two tracer days, which is g/L, not mg/L "
                       "(the request states 120 mg/L and 10.8 g/m2 in total); the solver used 120 mg/L (values x 1000).",
        "keywords": [["bromide", "tracer", "br-", "kbr", "concentration"],
                     ["unit", "g/l", "g per l", "mg/l", "mg per l", "label", "header", "1000", "0.12", "120", "factor", "inconsisten", "mismatch", "thousand"]]}],
}
write_record(rec); write_key("XSS15", key)
print(len(TEXT.split()), "words;", "runtime_s", key["runtime_s"]); print(verification)


# ---------------------------------------------------------------- notes/XSS15.md (generated from the same numbers)
from common import DRAFT


def rr(t, k):
    x = t["keys"][k]["ratio"]
    return "inf" if x is None or x > 1e6 else f"{x:.2f}"


rows = "\n".join(f"| {t['trap']} | {t['trap_type']} | {t['name']} | " + " | ".join(rr(t, k) for k in KEYS) +
                 f" | {min(t['max_shift_over_tol'], 999):.2f} |" for t in tj)
ref_rows = "\n".join(f"| {n} | " + " | ".join(f"{d['values'][k]:.5g}" for k in KEYS) + f" | {d['max']} | {d['steps']} | {d['mf6_s']} |"
                     for grp in ("refinement", "open_choices") for n, d in V[grp].items())
notes = f"""# XSS15: irrigated plot, thick unsaturated zone, bromide with the irrigation water (hidden data problem)

Status: complete, validated with merge.py. Reference `ref/XSS15/model.py` (one MF6 run of {V['time_steps_reference']} time steps;
{V['mf6_s_reference']} s for MF6, {key['runtime_s']} s for the whole script on a compute node). Inputs from `ref/XSS15/make_inputs.py`
(seed fixed): `inputs/XSS15/field_record.csv` (730 daily rows) and `soil_profile.csv`.

## Design
- Research station; vertical cross-section 210 m x 1 m, 21 columns, 8 layers (1 m, 5 x 0.5 m, 2.5 m, 3 m), water table about
  4 m below ground inside layer 7, fixed heads at both ends, plot on columns 9-13.
- UZF: 147 stacked cells (layers 1-7, IVERTCON), Brooks-Corey from the soil table (cm, cm/h), root-zone ET by water content.
  UZT: bromide with two irrigations (120 mg/L); GWT below the water table; GWF-GWT exchange. ATS in every stress period (one
  period per day, irrigation days split at the start and the end of the application; short first step after an irrigation
  starts and ends, doubling up to the period length; failed steps repeated with a quarter of the length).
- The sprinkler rate (9 mm/h) is above the Ks of the surface soil (6 mm/h): a third of every irrigation runs off, with its
  bromide (stated in the text). The reference caps the applied rate at Ks itself, so UZF never rejects water.
- Hidden data problem: the bromide column is labelled mg/L but holds g/L (0.12); the text states 120 mg/L and 10.8 g/m2
  (= 2 x 45 mm x 120 mg/L). One repair (read as g/L = replace by 120): both statements of the text agree with it.
- Keys and tolerances: {', '.join(f'{k} = {ans[k]:.5g} ({TOL[k][0]} {TOL[k][1]})' for k in KEYS)}.

## Traps (shift / tolerance per key; `ref/XSS15/traps/`)
| # | type | run | {' | '.join(KEYS)} | max |
|---|---|---|---|---|---|---|---|---|
{rows}

Evidence models (`ref/XSS15/evidence/evidence.py`, `evidence_result.txt`): A. UZT removes rejected infiltration at the cell
concentration although the budget books it at the infiltration concentration (budget does not close; clean rejected water
flushes solute). B. a UZT INFILTRATION concentration persists; an empty period block does not clear it. C. PET ignored
without SIMULATE_ET; SIMULATE_ET alone = water-content formulation. D. UZET takes no solute by default. E. NTRAILWAVES 7
not converged. F. extinction depth below the top UZF cell loses ET (avoided: root zone 0.8 m inside the 1 m top layer).
G. ATS ignores NSTP; DT0, DTADJ, DTMAX set the steps.

## Verification (`ref/XSS15/verify.py` -> `verify.json`)
{verification}

| run | {' | '.join(KEYS)} | max shift/tol | steps | MF6 s |
|---|---|---|---|---|---|---|---|---|
{ref_rows}

Single-change repairs of the data problem:
{chr(10).join('- ' + x for x in V['data_problem']['repairs'])}

## Self-review (text and the two files read alone; every set rebuilt by hand and compared with the asserts in model.py)
- Columns 9-13 are the plot (x 80-130 m, 50 m2; assert). Layer bottoms 8.0, 7.5, 7.0, 6.5, 6.0, 5.5, 3.0, 0.0 m. Layer 1 is
  horizon A, layers 2-8 horizon B (by layer centre; assert one horizon per layer). Ks 0.6 cm/h = 0.144 m/d (assert), 3.0 cm/h
  = 0.72 m/d. UZF cells in layers 1-7 (assert 7), fixed heads in layers 7 and 8 of columns 1 and 21.
- Record: 730 consecutive days from 2022-01-01 (assert); 18 irrigations per year (15 x 45 mm in 5 h from 06:00, 3 x 54 mm in
  6 h from 05:00), all at 9 mm/h, none on a rainy day (assert in verify.py); infiltration on the plot by hand 2415.1 mm =
  model; bromide 2 x 45 mm x 120 mg/L = 10.8 g/m2 put out (assert), 7.2 g/m2 into the soil (by hand = model).
- Days: SC1 value at the end of day 334 (30 Nov 2022), head at the end of day 623 (15 Sep 2023), OW1 at day 730. SC1 is in
  layer 4 (2.0-2.5 m), the OW1 screen (4.5-5.0 m) in layer 7 (assert).
- Settings of the reference the text does not name: Newton with under-relaxation (needed for the dry upper cells), IMS closure
  (x 0.1: no change), NWAVESETS 300 (600: no change), NTRAILWAVES 15 (20, 30: below 0.25 tol), ha / hroot / rootact (unused
  by the water-content ET), extinction depth 0.8 m inside the top cell, UZF cells also in layer 8 (no change), SURFDEP 0.01 m
  (stated; 0.1 m moves the threshold time by 4 d).
- Changed during the build: K 5 m/d and boundary heads 4.9 / 4.7 m keep the water table inside layer 7 (max
  {st['head_min_max_layer7'][1]:.2f} m, layer top 5.50 m); threshold 2 mg/L instead of 5 (the OW1 curve flattens near 6.7 mg/L);
  head key moved to 15 September 2023 where the irrigation mound makes it sensitive; NTRAILWAVES 7 -> 15 after the wave-set test.
- Open doubts: (1) the right answer needs the modeller to cap the sprinkler rate at Ks instead of letting UZF reject the
  excess (MF6's UZT then loses bromide with every later irrigation); the text says what happens to the runoff and its
  bromide, and the UZT budget discrepancy shows the problem, but it is a hard trap; (2) the TVD scheme does not converge in
  this model, which is why the text names upstream weighting; (3) the UZF water balance (infiltration - ET - storage change)
  differs from the UZF-to-GWF recharge by 0.6 % (kinematic-wave balance error), well inside the 3 % tolerance;
  (4) the wave-number trap is a continuum: NTRAILWAVES 7 fails the SC1 key by 1.8 tol, 10 still by {rf['ntrail_10']['max']} tol, 15 and
  more agree within 0.25 tol; the text asks for the convergence check; (5) a run with steps of 0.25 d takes about 6 minutes of
  MF6 time (the reference with one-day steps 37 s), still inside a solver's budget.
"""
(DRAFT / "notes" / "XSS15.md").write_text(notes)
print("notes written")
