"""XSS15: keys and tolerances (one place; used by model.py, verify.py, traps/run_traps.py and make_record.py)."""
KEYS = ["recharge_plot_mm", "head_ow1_m", "bromide_cup_mg_per_L", "bromide_ow1_mg_per_L", "t_exceed_d"]
TOL = {"recharge_plot_mm": ["rel", 0.03], "head_ow1_m": ["abs", 0.02], "bromide_cup_mg_per_L": ["rel", 0.04],
       "bromide_ow1_mg_per_L": ["rel", 0.05], "t_exceed_d": ["abs", 10.0]}
