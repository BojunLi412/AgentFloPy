"""HSI04 verification (compute node: python verify.py).  Writes verify.json."""
import json
import shutil
from multiprocessing import Pool

from model import C_BR, HERE, H_INLAND, K_MS, RHO_BR_GCM3, TOP, BOT, L, run

TOL = {"toe_1996_m": ("rel", 0.05), "toe_2020_m": ("rel", 0.08), "years_to_half_brine_mw": ("abs", 1.0)}
CASES = {
    "reference": {},
    "dt_half (24 steps/yr)": dict(nstp_per_year=24),
    # refinement of the same physical problem: the two boundary columns (lake column, wetland column) stay 10 m wide,
    # so the fixed node stays at x = 5 m; only the interior columns and the layers are refined
    "layers_40 (100 columns)": dict(nlay=40),
    "layers_80 (100 columns)": dict(nlay=80),
    "columns_198 (boundary columns kept 10 m), 20 layers": dict(ncol=198, edge_col_width=10.0),
    "grid_198x40 (boundary columns kept 10 m)": dict(ncol=198, nlay=40, edge_col_width=10.0),
    "grid_394x80 (boundary columns kept 10 m), 24 steps/yr": dict(ncol=394, nlay=80, edge_col_width=10.0, nstp_per_year=24),
    # for the record: uniform refinement, where the lake column narrows to 5 m and the fixed node moves to x = 2.5 m
    "uniform_200x40 (lake column 5 m wide: a different boundary position), 24 steps/yr": dict(ncol=200, nlay=40, nstp_per_year=24),
    "not_listed_default_ims_closure": dict(ims="default_closure"),
    "spin_up_60_years_instead_of_30": dict(t_spin=60.0),
    "open_choice_ts_linearend": dict(ts_method="linearend"),
    "alt_viscosity_in_mPa_s_with_default_VISCREF_1.0 (fresh water = 1.0 mPa s)": dict(vsc="mPas_default_ref"),
    "open_choice_no_molecular_diffusion": dict(diffc=0.0),
    "alt_lake_face_as_GHB_with_brine_DENSITY_and_conductance_1e6 (plus fixed TDS)": dict(lake="ghb_density"),
    "no_viscosity_effect (for the analytical comparison)": dict(vsc="none"),
}


def job(name):
    tag = HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40])
    a, d = run(tag, **CASES[name])
    shutil.rmtree(tag, ignore_errors=True)
    return name, a, d


if __name__ == "__main__":
    with Pool(8) as p:
        res = {n: (a, d) for n, a, d in p.map(job, list(CASES), chunksize=1)}
    ref = res["reference"][0]
    out = {"tolerances": TOL, "reference": {"answer": ref, "diag": res["reference"][1]}}
    for n, (a, d) in res.items():
        if n == "reference":
            continue
        sh = {k: round((a[k] - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 3) for k in TOL}
        out[n] = {"answer": a, "shift_in_tol": sh, "diag": d}
        print(n, a, sh, flush=True)
    # analytical context: Dupuit sharp interface in a confined aquifer between a fixed inland head and the lake face,
    #   q * x_toe = K * delta * B^2 / 2  and  q = K * B * (h_in - phi_toe) / (L - x_toe),  phi_toe = stage + delta * (stage - BOT)
    delta = RHO_BR_GCM3 - 1.0
    K, B = K_MS * 86400.0, TOP - BOT
    an = {}
    for name, stage in (("1996", -414.0), ("2020", -420.0)):
        phi = stage + delta * (stage - BOT)
        q = (K * B * (H_INLAND - phi) + K * delta * B ** 2 / 2.0) / L
        x = K * delta * B ** 2 / (2.0 * q)
        corr = 1.0 - (0.5 / B) ** (1.0 / 6.0)        # Pool and Carrera (2011) dispersive correction, aT = 0.5 m
        an[name] = {"q_m2d": q, "sharp_toe_m": x, "toe_with_dispersive_correction_m": x * corr}
    an["model_inland_inflow_1996_m2d"] = res["reference"][1]["inland_inflow_1996_m3d"]
    an["model_toe_no_viscosity_effect_m"] = [res["no_viscosity_effect (for the analytical comparison)"][0][k] for k in ("toe_1996_m", "toe_2020_m")]
    out["analytical_context"] = an
    print(an)
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
