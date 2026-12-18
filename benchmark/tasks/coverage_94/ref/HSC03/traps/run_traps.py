"""HSC03 trap runs. Usage: run_traps.py [name ...]  (no name: all). Each run writes traps/<name>.json with the shift
of every key in units of its tolerance. The reference values are read from ../answer.json."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"toe_2025_m": ("abs", 12.0), "toe_shift_2100_m": ("abs", 5.0), "canal_flow_change_m3d": ("rel", 0.05),
       "salt_mass_increase_t": ("rel", 0.06)}
ref = json.loads((HERE.parent / "answer.json").read_text())
TRAPS = {
    "trap1_solver_flopy_default_closure": (dict(ims="default"), "flow solution with the flopy default IMS closure (OUTER_DVCLOSE 1e-3 m, INNER_RCLOSE 0.1 m3/d) in a 1 m wide section"),
    "trap2_buy_does_not_know_the_sea_density": (dict(buy_aux=False), "sea GHB without an auxiliary concentration that BUY can use (AUXSPECIESNAME): the boundary water is treated as fresh although SSM gives the inflow 35 g/L"),
    "trap3_ath2_default": (dict(ath2_ok=False), "vertical transverse dispersivity entered as ATV only: ATH2 defaults to ATH1 = 1 m"),
    "trap4_missing_ssm_sea": (dict(ssm_aux=False), "no SSM concentration for the sea GHB: seawater enters with 0 g/L"),
    "trap5_unit_sea_level_mm_as_cm": (dict(sl_factor=1.0e-2), "sea-level table (mm) converted with 0.01 instead of 0.001"),
    "trap7_sea_level_stepwise": (dict(ts_method="stepwise"), "sea level held constant for 5 years after each table value instead of linear interpolation"),
    "test_tvd": (dict(scheme="TVD", gwt_ims=dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-6, "strict"], outer_maximum=200,
                 inner_maximum=300, linear_acceleration="bicgstab", under_relaxation="dbd", under_relaxation_theta=0.7,
                 under_relaxation_kappa=0.1, under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)), "TVD instead of the prescribed upstream weighting"),
    "test_with_storage": (dict(sto=True), "STO package with Ss 1e-5 1/m, transient (the text says no storage)"),
    "test_xt3d_off": (dict(xt3d_off=True), "DSP option XT3D_OFF (the request prescribes the default XT3D formulation; second review)"),
    "test_atv_1m": (dict(atv=1.0), "ATV (transverse dispersivity for vertical flow) 1.0 m instead of 0.2 m; ATH2 = 0.2 m as in the reference"),
}
names = sys.argv[1:] or list(TRAPS)
for name in names:
    kw, what = TRAPS[name]
    try:
        ans, ex = model.run(**kw)
    except Exception as e:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(e)[:300]}, indent=1))
        print(name, "FAILED", str(e)[:200])
        continue
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    out["max_flow_budget_discrepancy_pct"] = max(ex["base"]["disc_flow"], ex["slr"]["disc_flow"])
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()}, [v["trap"] for v in out["keys"].values()], flush=True)
if not sys.argv[1:]:
    # trap 6: extraction error on the reference run - salt mass without the porosity
    k = "salt_mass_increase_t"
    out = {"what": "salt mass computed as concentration x cell volume, without the porosity 0.30",
           "keys": {k: {"reference": ref[k], "trap": round(ref[k] / 0.30, 4), "shift_in_tol": round((1 / 0.30 - 1) / TOL[k][1], 2)}}}
    out["max_abs_shift_in_tol"] = out["keys"][k]["shift_in_tol"]
    (HERE / "trap6_salt_mass_without_porosity.json").write_text(json.dumps(out, indent=1))
