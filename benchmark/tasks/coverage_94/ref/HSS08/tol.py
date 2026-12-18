"""HSS08: keys and tolerances (one place; used by verify.py, traps/run_traps.py and make_record.py)."""
KEYS = ["ditch_outflow_2025_m3", "fen_et_2027_m3", "p1_depth_31aug2026_m", "p1_depth_31aug2027_m"]
TOL = {"ditch_outflow_2025_m3": ["rel", 0.05], "fen_et_2027_m3": ["rel", 0.04],
       "p1_depth_31aug2026_m": ["abs", 0.015], "p1_depth_31aug2027_m": ["abs", 0.015]}
