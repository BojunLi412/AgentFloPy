"""XSI07 verification (compute node: python verify.py).  Writes verify.json."""
import json
import shutil
from multiprocessing import Pool

from model import BOT, C_OCEAN, C_SEA, HERE, H_CANAL, KH, RHO_OCEAN, TOP, X_ON, run

TOL = {"toe_2025_m": ("rel", 0.10), "toe_advance_2100_m": ("rel", 0.10), "year_w12_exceeds": ("abs", 6.0),
       "head_range_p1_2024_m": ("rel", 0.05), "fw_head_w12_2100_m": ("abs", 0.03)}
CASES = {
    "reference": {},
    "dt_half (2 steps per month)": dict(steps_per_month=2),
    "columns_halved (5 m / 25 m), 30 layers": dict(dx=5.0, dx_coarse=25.0),
    "layers_doubled (60), columns as prescribed": dict(nlay=60),
    "grid_fine (5 m / 25 m columns, 60 layers, 2 steps per month)": dict(dx=5.0, dx_coarse=25.0, nlay=60, steps_per_month=2),
    "uniform_10_m_columns_to_the_canal (180 columns, the grid of the first version)": dict(dx_coarse=10.0),
    "xt3d_off (listed as trap 10)": dict(xt3d_off=True),
    "spin_up_120_years_instead_of_60": dict(t_spin=120.0),
    "spin_up_30_years_instead_of_60": dict(t_spin=30.0),
    "alt_sea_density_from_concentration_aux": dict(sea="ghb_conc_elev"),
    "open_choice_no_ELEVATION_aux_on_seabed_GHB": dict(sea="ghb_density"),
    "no_seasonal_cycle (toe keys only)": dict(seasonal=False),
    "not_listed_offshore_cells_held_at_the_TDS_of_the_sound (CNC)": dict(sea_cnc=True),
    # the value the solver has to ask for: spread of the keys over the plausible range
    "sea_level_rise_0.30_m": dict(slr=0.30),
    "sea_level_rise_0.45_m": dict(slr=0.45),
    "sea_level_rise_0.80_m": dict(slr=0.80),
}


def job(name):
    tag = HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40])
    a, d = run(tag, **CASES[name])
    shutil.rmtree(tag, ignore_errors=True)
    return name, a, d


if __name__ == "__main__":
    import math
    with Pool(8) as p:
        res = {n: (a, d) for n, a, d in p.map(job, list(CASES), chunksize=1)}
    ref = res["reference"][0]
    out = {"tolerances": TOL, "reference": {"answer": ref, "diag": res["reference"][1]}}
    for n, (a, d) in res.items():
        if n == "reference":
            continue
        sh = {k: (None if math.isnan(a[k]) else round((a[k] - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 3)) for k in TOL}
        out[n] = {"answer": {k: (None if math.isnan(v) else v) for k, v in a.items()}, "shift_in_tol": sh, "diag": d}
        print(n, out[n]["answer"], sh, flush=True)
    # analytical checks
    delta = (RHO_OCEAN - 1000.0) / C_OCEAN * C_SEA / 1000.0
    B = TOP - BOT
    phi_toe = delta * (0.0 - BOT)
    q = (KH * B * (H_CANAL - phi_toe) + KH * delta * B ** 2 / 2.0) / X_ON
    out["analytical_context"] = {
        "dupuit_canal_inflow_sea_level_0_m3d_per_m": q, "model_canal_inflow_2024_m3d_per_m": res["reference"][1]["canal_inflow_2024_m3d"],
        "sharp_interface_toe_m": KH * delta * B ** 2 / (2 * q),
        "sharp_toe_with_dispersive_correction_m (Pool and Carrera 2011, aT 0.5 m)": KH * delta * B ** 2 / (2 * q) * (1 - (0.5 / B) ** (1 / 6)),
        "sea_level_range_of_the_seasonal_cycle_m": 0.205,
        "head_range_at_P1_if_the_head_falls_linearly_from_shore_to_canal_m": 0.205 * (1 - 105.0 / X_ON)}
    print(out["analytical_context"])
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
