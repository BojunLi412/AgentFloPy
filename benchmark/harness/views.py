"""The eight views of the benchmark: rows of each view and the rule that says whether a task counts in a row.

A task record may carry explicit labels for the new views (`application`: list of row names). Older records do
not, so their application rows are estimated from the category labels and keywords in the request text.
"""
from __future__ import annotations

import re


def lab(field, *vals):
    return lambda r: any(v in (r.get(field) or []) for v in vals)


def kw(pattern):
    rx = re.compile(pattern, re.I)
    return lambda r: bool(rx.search(r.get("text", "")))


def any_of(*fs):
    return lambda r: any(f(r) for f in fs)


def n_of(field, vals, n):
    return lambda r: len(set(r.get(field) or []) & set(vals)) >= n


# ---- view 1: application (what job the user wants done). importance: H(igh) M(edium) S(pecialised)
APPLICATION = {
    "supply_wells": ("H", "Water-supply wells: drawdown, yield, interference", lab("category", "well_hydraulics")),
    "regional_budget": ("H", "Regional flow and water budget", lab("category", "steady_flow", "transient_flow")),
    "stream_aquifer": ("H", "Stream-aquifer interaction, stream depletion", lab("category", "stream_aquifer")),
    "plume_transport": ("H", "Contaminant plume transport", lab("category", "solute_transport", "reactive_transport")),
    "capture_protection": ("H", "Capture zones, travel times, wellhead protection",
                           any_of(lab("category", "particle_tracking"), lab("output", "capture_fraction", "travel_time"))),
    "dewatering": ("H", "Dewatering: mines, excavations, tunnels",
                   kw(r"dewater|excavation|open[- ]pit|\bmine\b|quarry|tunnel|basement|underdrain|construction pit|building pit")),
    "calibration": ("H", "Calibration to observed data", lab("category", "calibration")),
    "sensitivity_uncertainty": ("H", "Sensitivity and uncertainty analysis",
                                any_of(lab("category", "sensitivity", "uncertainty"),
                                       kw(r"uncertain|monte carlo|sensitivity analysis|ensemble|stochastic"))),
    "lakes_wetlands": ("M", "Lakes and wetlands", any_of(lab("category", "lake_aquifer"), kw(r"wetland|\bfen\b|\bbog\b|marsh"))),
    "heat": ("M", "Heat: geothermal, thermal storage", lab("category", "heat_transport")),
    "managed_recharge": ("M", "Managed aquifer recharge, injection",
                         kw(r"managed aquifer recharge|\bMAR\b|\bASR\b|aquifer storage and recovery|infiltration basin|"
                            r"recharge basin|spreading basin|recharge pond|artificial recharge|injection well|recharge well")),
    "seawater_intrusion": ("M", "Seawater intrusion",
                           any_of(lab("category", "seawater_intrusion"),
                                  kw(r"seawater|sea water|saltwater|salt water|freshwater lens"))),
    "remediation": ("M", "Remediation design: pump-and-treat, containment, walls",
                    any_of(lab("category", "remediation"),
                           kw(r"pump[- ]and[- ]treat|remediat|containment|permeable reactive|slurry wall|cut-?off wall|"
                              r"hydraulic control|extraction well|recovery well|sheet pile|grout"))),
    "subsidence": ("M", "Land subsidence", lab("category", "subsidence")),
    "vadose": ("M", "Vadose zone, delayed recharge", lab("category", "vadose_zone")),
    "evapotranspiration": ("M", "Evapotranspiration from shallow groundwater",
                           any_of(lab("packages", "EVT", "EVTA"), kw(r"evapotranspiration|phreatophyte|riparian vegetation"))),
    "optimisation": ("M", "Management optimisation: largest pumping under a limit", lab("category", "optimization")),
    "scenarios": ("M", "Scenario comparison: drought, climate, sea level, management",
                  any_of(lab("category", "scenario_comparison"),
                         kw(r"drought|climate|sea[- ]level rise|dry year|wet year|future scenario"))),
    "refinement_multimodel": ("S", "Local grid refinement, several coupled models", lab("category", "multi_model")),
    "surface_water": ("S", "Surface-water routing, overland flow", lab("category", "surface_water")),
    "api_rules": ("S", "Rule-based operation during a run", lab("category", "api_control")),
    "fractured_dual": ("S", "Fractured rock, dual porosity",
                       any_of(lab("packages", "IST"), kw(r"fractur|karst|dual[- ]porosity|matrix diffusion|back[- ]diffusion"))),
    "dam_seepage": ("S", "Dam and levee seepage",
                    kw(r"\bdam\b|levee|\bdike\b|dyke|embankment|canal seepage|seepage under|uplift pressure")),
    "groundwater_age": ("S", "Groundwater age, residence time", kw(r"groundwater age|residence time|\bage of\b")),
    "aquifer_test": ("S", "Aquifer-test interpretation",
                     kw(r"pumping test|aquifer test|slug test|step[- ]drawdown|recovery test|test pumping|constant-rate test")),
}

# ---- view 2: physics
PHYSICS = {
    "GWF": ("groundwater flow", lab("models", "GWF")), "GWT": ("solute transport", lab("models", "GWT")),
    "GWE": ("heat transport", lab("models", "GWE")), "PRT": ("particle tracking", lab("models", "PRT")),
    "CHF": ("channel flow (development build)", lab("models", "CHF")),
    "OLF": ("overland flow (development build)", lab("models", "OLF")),
    "density": ("variable density or viscosity", any_of(lab("packages", "BUY", "VSC"), lab("couplings", "BUY"))),
    "multi_model_exchange": ("several models joined by exchanges",
                             any_of(lab("couplings", "GWF-GWF", "GWT-GWT", "GWE-GWE"), lab("packages", "GWFGWF", "GWTGWT", "GWEGWE"))),
}

# ---- view 3: the agent's skills (packages and grids)
SKILLS = {
    "gwf": lab("models", "GWF"), "gwt": lab("models", "GWT"), "gwe": lab("models", "GWE"), "prt": lab("models", "PRT"),
    "gwe-adv": lab("packages", "SFE", "LKE", "MWE", "UZE"),
    "buy": any_of(lab("packages", "BUY", "VSC"), lab("couplings", "BUY")),
    "chf": lab("models", "CHF"), "olf": lab("models", "OLF"), "csub": lab("packages", "CSUB"),
    "disu": any_of(lab("packages", "DISU", "GNC"), lab("grid", "DISU")),
    "disv": any_of(lab("grid", "DISV"), lab("packages", "DISV")),
    "exchange": any_of(lab("couplings", "GWF-GWF", "GWT-GWT", "GWE-GWE"), lab("packages", "GWFGWF", "GWTGWT", "GWEGWE")),
    "hfb": lab("packages", "HFB"), "ist": lab("packages", "IST", "SRC"),
    "iterate": any_of(lab("category", "optimization", "calibration", "sensitivity", "uncertainty"), lab("features", "iterative")),
    "lak": lab("packages", "LAK", "LKT", "LKE"), "maw": lab("packages", "MAW", "MWT", "MWE"),
    "mvr": any_of(lab("packages", "MVR", "MVT", "MVE"), lab("couplings", "MVR", "MVT", "MVE")),
    "props": lab("packages", "TVK", "TVS"), "reactive": lab("category", "reactive_transport"),
    "sfr": lab("packages", "SFR", "SFT", "SFE"), "timeseries": lab("packages", "TS", "TAS", "ATS"),
    "uzf": lab("packages", "UZF", "UZT", "UZE"), "api": any_of(lab("category", "api_control"), lab("packages", "API")),
    "recipes": n_of("packages", ["MAW", "SFR", "LAK", "UZF"], 2),
}
RARE = ["TVK", "TVS", "ATS", "TAS", "GNC", "EVT", "SFT", "LKT", "MWT", "UZT", "SFE", "LKE", "MWE", "UZE", "MVT", "MVE",
        "GWE-GWE", "GWT-GWT", "FMI", "VSC", "ESL", "CTP", "SRC", "IST"]
RARE_PACKAGES = {p: any_of(lab("packages", p, p.replace("-", "")), lab("couplings", p)) for p in RARE}

# ---- view 4: difficulty
DIFFICULTY = {t: (lambda r, t=t: r.get("tier") == t) for t in "SEMHX"}

# ---- view 5: task style
STYLE = {
    "build_from_text": lambda r: not set(r.get("features") or []) & {"input_files", "existing_model"},
    "data_files": lab("features", "input_files"), "existing_model": lab("features", "existing_model"),
    "irregular_domain": lab("features", "irregular_domain"), "hidden_data_problem": lab("features", "hidden_issue"),
    "infeasible_request": lab("features", "infeasible_request"),
    "needs_clarification": lab("features", "needs_clarification"),
}

# ---- view 6: answer type
OUTPUTS = ["head", "drawdown", "wellbore_head", "flux_or_budget", "streamflow", "lake_stage", "stage", "concentration",
           "flow_weighted_concentration", "temperature", "energy", "travel_time", "capture_fraction",
           "interface_position", "time_to_threshold", "fitted_parameter", "optimal_rate", "compaction",
           "objective_value", "sensitivity_value", "statistic", "scenario_difference", "mass_removed"]
ANSWER = {o: lab("output", o) for o in OUTPUTS}

# ---- view 7: trap type
TRAPS = ["unit_conversion", "default_values", "mf6_behavior", "package_geometry", "output_extraction", "storage_setting",
         "time_discretization", "missing_ssm", "exchange_setup", "cell_vs_wellbore", "boundary_type", "sign_convention",
         "api_timing", "density_units", "weak_sink", "data_issue", "grid_numbering", "inlet_type", "solver_convergence",
         "objective_definition", "existing_model_setting"]
TRAP = {t: lab("trap_types", t) for t in TRAPS}

# ---- view 8: which ability of the agent the task tests (and the grader can score)
ABILITY = {
    "unit_conversion": any_of(lab("trap_types", "unit_conversion"), lab("features", "mixed_units")),
    "output_extraction": lab("trap_types", "output_extraction"),
    "iterative_search": lab("features", "iterative"),
    "coupled_models": lab("features", "coupled_models"),
    "run_time_control": lab("category", "api_control"),
    "use_data_files": lab("features", "input_files"),
    "modify_existing_model": lab("features", "existing_model"),
    "report_data_problem": lab("features", "hidden_issue"),
    "recognise_infeasible": lab("features", "infeasible_request"),
    "ask_when_missing": lab("features", "needs_clarification"),
}

VIEWS = {
    "application": {k: v[2] for k, v in APPLICATION.items()},
    "physics": {k: v[1] for k, v in PHYSICS.items()},
    "skills": SKILLS, "rare_packages": RARE_PACKAGES, "difficulty": DIFFICULTY, "style": STYLE, "answer": ANSWER,
    "traps": TRAP, "ability": ABILITY,
}
TITLES = {"application": "1. Application (what job the user wants done)", "physics": "2. Physics (which kind of model)",
          "skills": "3a. The agent's skills", "rare_packages": "3b. Rarely used packages the skills claim to cover",
          "difficulty": "4. Difficulty", "style": "5. Task style", "answer": "6. Answer type",
          "traps": "7. Trap type", "ability": "8. Agent ability tested"}


def counts(view: str, row: str, rec: dict) -> bool:
    """Does the task count in this row? Tasks with an explicit `application` label use it for view 1."""
    if view == "application" and "application" in rec:
        return row in rec["application"]
    return bool(VIEWS[view][row](rec))


# How a task gets into the rows that are not a plain label value (for the quota tables given to task builders).
HOW = {
    "skills.gwf": "models has GWF", "skills.gwt": "models has GWT", "skills.gwe": "models has GWE",
    "skills.prt": "models has PRT", "skills.gwe-adv": "packages has SFE, LKE, MWE or UZE",
    "skills.buy": "packages has BUY or VSC", "skills.csub": "packages has CSUB",
    "skills.disu": "grid has DISU (or packages has GNC)", "skills.disv": "grid has DISV",
    "skills.exchange": "couplings has GWF-GWF, GWT-GWT or GWE-GWE", "skills.hfb": "packages has HFB",
    "skills.ist": "packages has IST or SRC",
    "skills.iterate": "category has optimization, calibration, sensitivity or uncertainty, or features has iterative",
    "skills.lak": "packages has LAK, LKT or LKE", "skills.maw": "packages has MAW, MWT or MWE",
    "skills.mvr": "packages or couplings has MVR, MVT or MVE", "skills.props": "packages has TVK or TVS",
    "skills.reactive": "category has reactive_transport", "skills.sfr": "packages has SFR, SFT or SFE",
    "skills.timeseries": "packages has TS, TAS or ATS", "skills.uzf": "packages has UZF, UZT or UZE",
    "skills.api": "category has api_control", "skills.recipes": "packages has at least two of MAW, SFR, LAK, UZF",
    "physics.density": "packages has BUY or VSC", "physics.multi_model_exchange": "couplings has GWF-GWF, GWT-GWT or GWE-GWE",
    "style.build_from_text": "features has neither input_files nor existing_model",
    "style.data_files": "features has input_files", "style.hidden_data_problem": "features has hidden_issue",
    "ability.unit_conversion": "trap_types has unit_conversion or features has mixed_units",
    "ability.output_extraction": "trap_types has output_extraction", "ability.iterative_search": "features has iterative",
    "ability.coupled_models": "features has coupled_models", "ability.use_data_files": "features has input_files",
    "ability.modify_existing_model": "features has existing_model", "ability.report_data_problem": "features has hidden_issue",
    "ability.recognise_infeasible": "features has infeasible_request",
    "ability.ask_when_missing": "features has needs_clarification",
}
