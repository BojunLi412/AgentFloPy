"""Minimum number of tasks per row of every view: (whole benchmark, held-out test split)."""
from views import APPLICATION, PHYSICS, SKILLS, RARE, OUTPUTS, TRAPS

IMPORTANCE_MIN = {"H": (12, 8), "M": (10, 6), "S": (6, 4)}
TARGETS = {
    "application": {k: IMPORTANCE_MIN[v[0]] for k, v in APPLICATION.items()},
    "physics": {**{k: (20, 10) for k in ("GWF", "GWT", "GWE", "PRT")}, "CHF": (6, 2), "OLF": (6, 2),
                "density": (10, 6), "multi_model_exchange": (10, 6)},
    "skills": {**{k: (10, 6) for k in SKILLS}, "chf": (6, 2), "olf": (6, 2), "recipes": (6, 3)},
    "rare_packages": {k: (3, 2) for k in RARE},
    "difficulty": {"S": (30, 24), "E": (50, 20), "M": (70, 20), "H": (80, 35), "X": (50, 45)},
    "style": {"build_from_text": (0, 0), "data_files": (60, 50), "existing_model": (25, 20), "irregular_domain": (40, 20),
              "hidden_data_problem": (20, 16), "infeasible_request": (8, 6), "needs_clarification": (8, 6)},
    "answer": {**{k: (10, 4) for k in OUTPUTS}, "objective_value": (8, 6), "sensitivity_value": (5, 4),
               "statistic": (5, 4), "scenario_difference": (8, 6), "mass_removed": (4, 3)},
    "traps": {**{k: (10, 5) for k in TRAPS}, "objective_definition": (8, 6), "existing_model_setting": (8, 6)},
    "ability": {"unit_conversion": (60, 30), "output_extraction": (30, 15), "iterative_search": (25, 12),
                "coupled_models": (30, 15), "run_time_control": (10, 6), "use_data_files": (60, 50),
                "modify_existing_model": (25, 20), "report_data_problem": (20, 16), "recognise_infeasible": (8, 6),
                "ask_when_missing": (8, 6)},
}
