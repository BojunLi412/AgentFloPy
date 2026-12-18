"""XSS13 trap runs: one variant per listed trap -> trap<n>_<name>.json.  Run:  sr <dir> traps/run_traps.py  (2 min)"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import model as M
import common as C

ws = C.scratch("XSS13", "traps")
ref = M.solve({}, ws); ref.pop("_info")
TRAPS = [
    (1, "ath2_left_at_default", "mf6_behavior", {"ath2_default": 1},
     "Vertical transverse dispersivity entered as ATV only (ALH 100, ATH1 10, ATV 1): ATV acts on vertical flow; for "
     "water moving along the layers MF6 uses ATH2, which defaults to ATH1 = 10 ft, ten times the stated value."),
    (2, "one_period_wells_never_read", "mf6_behavior", {"single_period": 1},
     "TDIS rewritten with a single long period while the WEL file keeps its data in 'BEGIN period 2': MF6 never reads "
     "a period block beyond NPER and gives no message, so the age run has no pumping."),
    (3, "no_transport_exchange", "exchange_setup", {"no_gwtgwt": 1},
     "Two transport models without a GWT-GWT exchange: MF6 runs normally, and the water that crosses the GWF-GWF "
     "exchange carries no age, so the wellfield model receives its inflow with age 0."),
    (4, "rows_counted_from_south", "grid_numbering", {"rows_from_south": 1},
     "Monitoring cells located with the row index counted from the grid origin (south) instead of from the north."),
    (5, "delivered_flow_solver_settings", "existing_model_setting", {"keep_flow_ims": 1},
     "The delivered flow.ims (closure 0.05 ft, 1000 ft3/d) kept and the long period run in one time step: the flow "
     "models end with water-budget errors of -2.7 and -3.8 per cent, which act as spurious sources of age-free water "
     "(with ten or more time steps the flow solution creeps to convergence and the shift falls below the tolerance)."),
    (6, "age_run_200_years", "time_discretization", {"years": 200, "nstp": 200},
     "Age run of 200 years in yearly steps: ages cannot exceed the simulated time and the old water has not arrived."),
    (7, "mw_w2_parent_layer_number", "grid_numbering", {"mw_cell": {"MW-W2": ("age_wf", (3, 8, 10))}},
     "MW-W2 read in the wellfield grid with the layer number that its screen elevation has in the regional grid "
     "(layer 4 of 7) instead of the layer of the refined grid (layer 6 of 13)."),
]
EXTRA = [("one step of 1000 yr", {"years": 1000}), ("long period is period 1", {"long_period": 1}),
         ("no dispersion", {"no_dsp": 1}), ("porosity 0.25 assumed", {"porosity": 0.25}), ("porosity 0.30 assumed", {"porosity": 0.30}),
         ("porosity 0.20 assumed", {"porosity": 0.20}), ("500 yr, 100 steps", {"years": 500, "nstp": 100})]
for n, name, typ, v, desc in TRAPS:
    a = M.solve(v, ws); a.pop("_info")
    C.save_trap("XSS13", n, name, typ, desc, ref, a, M.TOL)
print("--- other wrong setups (not listed as traps) ---")
for name, v in EXTRA:
    a = M.solve(v, ws); a.pop("_info")
    s = C.shifts(ref, a, M.TOL)
    print(f"{name:30s}", " ".join(f"{x['value']:.2f}({x['ratio']:.1f})" for x in s.values()), flush=True)
C.clean_binaries(ws)
