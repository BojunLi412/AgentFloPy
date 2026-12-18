"""XSS16 verification -> verify.json

    python verify.py            (about 10 minutes on two cores; run it through drafts/special_sites/sr)

A  states of the reference run (convergence, budgets, dry cells, heads above land, rejected infiltration, lake
   never dry, sign of the boundary flows, range of the concentrations)
B  refinement in time (two steps per day) and of the solver closure; the grid is part of the delivered model
C  one independent check per graded key
   stage      : water balance of the pond from the LAK budget file and the pond geometry
   pond Cl    : chloride balance of the pond recomputed outside MF6 from the LAK flows, the cell concentrations,
                the rain chloride and the moved drain water (evaporation removes no chloride)
   p1, p2     : alternative formulation (separate transport simulation through FMI, transpiration through an
                auxiliary variable with AUXMIXED, rain chloride through time series) and the chloride balance of
                the whole system recomputed from the flow budget files (ET terms remove no chloride)
   seepage Cl : sum over drains and time steps of (DRN + DRN-TO-MVR flow) x cell concentration
D  spread over what the request leaves open or to the solver (time step, closure, XT3D, input route) and the
   worst combination of these
"""
from __future__ import annotations
import json, re, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, INPUTS, DRAFT, scratch, shifts, clean_binaries  # noqa: E402
import flopy  # noqa: E402
import model as M  # noqa: E402

TID = "XSS16"
HERE = REF / TID

RUNS = [
    ("dt_half", {"nstp": "x2"}),
    ("dt_2day", {"nstp": 15}),
    ("dt_5day", {"nstp": 6}),
    ("ims_tighter", {"ims": {"outer_dvclose": 1e-9, "inner_dvclose": 1e-10, "rclose": 1e-7}, "cl_tol": 1e-9}),
    ("ims_1e-4", {"ims": {"outer_dvclose": 1e-4, "inner_dvclose": 1e-5, "rclose": 1e-2}}),
    ("cl_tol_1e-4", {"cl_tol": 1e-4}),
    ("xt3d_off", {"xt3d_off": True}),
    ("tvd", {"scheme": "tvd"}),
    ("alt_fmi_auxmixed_ts", {"coupling": "fmi", "evt": "auxmixed", "rain_input": "ts"}),
    ("no_ghb_conc", {"ghb": False}),
    ("season_changes_one_period_early", {"season_shift": -1}),
    ("other_dispersivities_zero", {"dsp_extra": {"alv": 0.0, "ath2": 0.0, "atv": 0.0}}),
    ("worst_combination", {"nstp": 15, "ims": {"outer_dvclose": 1e-4, "inner_dvclose": 1e-5, "rclose": 1e-2},
                           "cl_tol": 1e-4, "xt3d_off": True, "coupling": "fmi", "evt": "auxmixed", "rain_input": "ts"}),
]


def one(job):
    name, v = job
    t0 = time.time()
    ws = scratch(TID, "v_" + name)
    a = M.solve(v, ws=ws)
    clean_binaries(ws)
    return name, v, {k: a[k] for k in M.KEYS}, time.time() - t0


def disc(lst, title):
    """Largest absolute per-step percent discrepancy of the budget tables with this title in a listing file."""
    txt = Path(lst).read_text()
    vals = [float(m.group(1)) for m in re.finditer(
        re.escape(title) + r" BUDGET FOR ENTIRE MODEL.*?PERCENT DISCREPANCY =\s+\S+\s+PERCENT DISCREPANCY =\s+(\S+)", txt, re.S)]
    return (max(abs(x) for x in vals), len(vals)) if vals else (None, 0)


def reference_checks():
    ws = scratch(TID, "v_ref")
    t0 = time.time()
    ans = M.solve({"pkg_budgets": True, "print_all": True}, ws=ws)
    wall = time.time() - t0
    ref = {k: ans[k] for k in M.KEYS}
    out = {"answer": ref, "wall_s": wall}
    site = json.loads((HERE / "site.json").read_text())
    top, botm, area = np.array(site["top"]), np.array(site["botm"]), np.array(site["area"])
    ispond, isfr, isup, isseep = (np.array(site[k]) for k in ("ispond", "isfringe", "isup", "isseep"))
    ncpl = len(top)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INPUTS / TID / "model"), verbosity_level=0)
    gwf = sim.get_model()
    # the builder-side site description must be the delivered model
    assert np.allclose(gwf.disv.top.array, top, atol=6e-4) and np.allclose(gwf.disv.botm.array.ravel(), botm, atol=6e-4)
    pond_cells = np.array([int(r[2][1]) for r in gwf.get_package("pond").connectiondata.array])
    assert set(pond_cells) == set(np.where(ispond)[0])
    uz_cells = np.array([int(r[1][1]) for r in gwf.get_package("upland").packagedata.array])
    assert set(uz_cells) == set(np.where(isup)[0])
    drn_cells = np.array([int(r[0][1]) for r in gwf.get_package("seep").stress_period_data.get_data()[0]])
    assert set(drn_cells) == set(np.where(isseep)[0])
    top, botm = gwf.disv.top.array, gwf.disv.botm.array.ravel()

    hds = flopy.utils.HeadFile(ws / "marram.hds"); T = np.array(hds.get_times())
    H = hds.get_alldata().reshape(len(T), ncpl)
    ucn = flopy.utils.HeadFile(ws / "cl.ucn", text="CONCENTRATION")
    C = ucn.get_alldata().reshape(len(T), ncpl)
    clk = flopy.utils.HeadFile(ws / "cl.pond.ucn", text="CONCENTRATION").get_alldata().reshape(len(T))
    cuz = flopy.utils.HeadFile(ws / "cl.upland.ucn", text="CONCENTRATION").get_alldata().reshape(len(T), -1)
    st = pd.read_csv(ws / "marram.pond.obs.csv")
    assert len(T) == 731 and np.allclose(T, np.arange(1, 732)) and np.allclose(st.time, T)
    dt = np.diff(np.concatenate([[0.0], T]))
    cb = flopy.utils.CellBudgetFile(ws / "marram.cbc", precision="double")
    lb = flopy.utils.CellBudgetFile(ws / "marram.pond.bud", precision="double")
    ub = flopy.utils.CellBudgetFile(ws / "marram.upland.bud", precision="double")

    # ---------------------------------------------------------------- A: states
    dtw = top[None, :] - H
    A = {}
    A["flow_budget_max_step_discrepancy_pct"] = disc(ws / "marram.lst", "VOLUME")[0]
    A["pond_budget_max_step_discrepancy_pct"] = disc(ws / "marram.lst", "POND")[0]
    A["uzf_budget_max_step_discrepancy_pct"] = disc(ws / "marram.lst", "UPLAND")[0]
    A["mass_budget_max_step_discrepancy_pct"] = disc(ws / "cl.lst", "MASS")[0]
    A["lkt_budget_max_step_discrepancy_pct"] = disc(ws / "cl.lst", "POND")[0]
    A["uzt_budget_max_step_discrepancy_pct"] = disc(ws / "cl.lst", "UPLAND")[0]
    A["budget_tables_checked_per_listing"] = [disc(ws / "marram.lst", "VOLUME")[1], disc(ws / "cl.lst", "MASS")[1]]
    assert A["budget_tables_checked_per_listing"] == [731, 731]
    assert max(A[k] for k in A if k.endswith("_discrepancy_pct")) <= 0.01
    A["all_steps_converged"] = "did not converge" not in (ws / "mfsim.lst").read_text().lower()
    A["min_depth_to_water_upland_m"] = float(dtw[:, isup].min())
    A["min_depth_to_water_fringe_m"] = float(dtw[:, isfr].min())
    A["min_saturated_thickness_m"] = float((H - botm[None, :]).min())
    A["pond_stage_min_m"], A["pond_stage_max_m"] = float(st.POND_STAGE.min()), float(st.POND_STAGE.max())
    A["pond_bed_highest_m"] = float(top[ispond].max())
    A["pond_never_dry"] = bool(st.POND_STAGE.min() > top[ispond].max() + 0.3)
    A["days_with_weir_outflow"] = int((st.POND_OUTFLOW < -1e-9).sum())
    rej, ghb_e_in, ghb_e_out, ghb_w_in, ghb_w_out = 0.0, 0.0, 0.0, 0.0, 0.0
    for j, t in enumerate(T):
        rej += abs(float(ub.get_data(totim=t, text="REJ-INF")[0]["q"].sum())) * dt[j]
        ge = cb.get_data(totim=t, text="GHB", paknam2="GHB_EAST")[0]      # the file order is not the name-file order
        gw_ = cb.get_data(totim=t, text="GHB", paknam2="GHB_WEST")[0]
        ghb_e_in += ge["q"].clip(min=0).sum() * dt[j]; ghb_e_out += -ge["q"].clip(max=0).sum() * dt[j]
        ghb_w_in += gw_["q"].clip(min=0).sum() * dt[j]; ghb_w_out += -gw_["q"].clip(max=0).sum() * dt[j]
    A["uzf_rejected_infiltration_m3"] = rej
    A["ghb_east_in_m3"], A["ghb_east_out_m3"] = float(ghb_e_in), float(ghb_e_out)
    A["ghb_west_in_m3"], A["ghb_west_out_m3"] = float(ghb_w_in), float(ghb_w_out)
    A["conc_cells_min_max"] = [float(C.min()), float(C.max())]
    A["conc_uz_min_max"] = [float(cuz.min()), float(cuz.max())]
    A["conc_pond_min_max"] = [float(clk.min()), float(clk.max())]
    assert A["all_steps_converged"] and rej == 0.0 and A["min_depth_to_water_fringe_m"] > 0 and A["pond_never_dry"]
    assert C.min() > 0 and cuz.min() > 0 and ghb_w_in == 0.0
    out["states"] = A

    # ---------------------------------------------------------------- C1: pond stage from the lake water balance
    crain_p = M.season_values([1.0] + [31, 30, 31, 31, 28, 31, 30, 31, 30, 31, 31, 30] * 2)
    kper_of = np.searchsorted(M.MONTH_END, T - 1e-9)          # 0-based period of every daily step
    crain = np.array([crain_p[k] for k in kper_of])
    a_p = area[pond_cells]; bed = top[pond_cells]
    lak = {k: np.array([float(lb.get_data(totim=t, text=k)[0]["q"].sum()) for t in T])
           for k in ("RAINFALL", "EVAPORATION", "EXT-OUTFLOW", "FROM-MVR", "STORAGE", "GWF")}
    vol = np.array([float(lb.get_data(totim=t, text="STORAGE")[0]["VOLUME"][0]) for t in T])
    net = lak["RAINFALL"] + lak["EVAPORATION"] + lak["EXT-OUTFLOW"] + lak["FROM-MVR"] + lak["GWF"]
    vint = vol[0] + np.concatenate([[0.0], np.cumsum(net[1:] * dt[1:])])      # from the steady-state volume on
    stage_bal = (vint + (a_p * bed).sum()) / a_p.sum()
    j = int(np.argmin(abs(T - M.t_end_of(M.T_STAGE))))
    out["check_stage"] = {"stage_from_water_balance_and_geometry_m": float(stage_bal[j]), "mf6_m": float(st.POND_STAGE[j]),
                          "difference_m": float(stage_bal[j] - st.POND_STAGE[j]),
                          "max_abs_difference_all_days_m": float(abs(stage_bal - st.POND_STAGE.values).max())}

    # ---------------------------------------------------------------- C2: pond chloride recomputed outside MF6
    c_rec = np.zeros(len(T)); c0 = M.CL_POND0
    mvr_mass = np.zeros(len(T)); drn_all = np.zeros(len(T))
    for j, t in enumerate(T):
        g = lb.get_data(totim=t, text="GWF")[0]
        cell = g["node2"] - 1
        qin, qout = g["q"].clip(min=0), g["q"].clip(max=0)
        d1 = cb.get_data(totim=t, text="DRN")[0]; d2 = cb.get_data(totim=t, text="DRN-TO-MVR")[0]
        mvr_mass[j] = float((-d2["q"] * C[j, d2["node"] - 1]).sum())                  # g/d into the pond
        drn_all[j] = float((-(d1["q"]) * C[j, d1["node"] - 1]).sum()) + mvr_mass[j]   # g/d leaving groundwater
        v1 = vol[j]; v0 = v1 + lak["STORAGE"][j] * dt[j]
        num = c0 * v0 + dt[j] * (lak["RAINFALL"][j] * crain[j] + float((qin * C[j, cell]).sum()) + mvr_mass[j])
        den = v1 - dt[j] * (float(qout.sum()) + lak["EXT-OUTFLOW"][j])               # evaporation takes no chloride
        c_rec[j] = num / den
        c0 = c_rec[j]
    out["check_pond_chloride"] = {
        k: {"recomputed": float(c_rec[int(np.argmin(abs(T - tt)))]), "mf6": float(clk[int(np.argmin(abs(T - tt)))]),
            "rel_difference": float(c_rec[int(np.argmin(abs(T - tt)))] / clk[int(np.argmin(abs(T - tt)))] - 1)}
        for k, tt in ((M.KEYS[1], M.t_end_of(M.T_CL1)), (M.KEYS[2], M.t_end_of(M.T_CL2)))}
    out["check_pond_chloride"]["max_rel_difference_all_days"] = float(abs(c_rec / clk - 1).max())

    # ---------------------------------------------------------------- C6: seepage chloride from flows x concentration
    wy = (T > M.t_end_of(M.WY[0]) - 1.0 + 1e-9) & (T <= M.t_end_of(M.WY[1]) + 1e-9)
    assert wy.sum() == 365
    seep = float((drn_all[wy] * dt[wy]).sum()) / 1000.0
    out["check_seepage_chloride"] = {"sum_flow_x_conc_kg": seep, "mf6_listing_kg": ref[M.KEYS[5]],
                                     "rel_difference": seep / ref[M.KEYS[5]] - 1,
                                     "moved_to_pond_kg": float((mvr_mass[wy] * dt[wy]).sum()) / 1000.0}

    # ---------------------------------------------------------------- C4/5: chloride balance of the whole system
    vcell = area * (top - botm)
    sat = np.clip((H - botm[None, :]) / (top - botm)[None, :], 0.0, 1.0)
    cin = {"fringe rain": 0.0, "upland infiltration": 0.0, "pond rain": 0.0, "ghb inflow": 0.0}
    cout = {"ghb outflow": 0.0, "drain water leaving the site": 0.0, "weir": 0.0}
    et_at_cell_conc = 0.0
    dm_gw = dm_uz = dm_lake = 0.0
    cold = np.zeros(ncpl); cold[:] = pd.read_csv(INPUTS / TID / "initial_chloride.csv").sort_values("icell2d").chloride_mg_per_L.values
    cuz_old = np.full(cuz.shape[1], M.CL_UZ0); clk_old = M.CL_POND0
    for j, t in enumerate(T):
        d = dt[j]
        vnew = M.POROSITY * sat[j] * vcell
        vold = vnew + (cb.get_data(totim=t, text="STO-SS")[0].ravel() + cb.get_data(totim=t, text="STO-SY")[0].ravel()) * d
        dm_gw += float((vnew * C[j] - vold * cold).sum())
        us = ub.get_data(totim=t, text="STORAGE")[0]
        v1 = us["VOLUME"]; v0 = v1 + us["q"] * d
        dm_uz += float((v1 * cuz[j] - v0 * cuz_old).sum())
        v1 = vol[j]; v0 = v1 + lak["STORAGE"][j] * d
        dm_lake += float(v1 * clk[j] - v0 * clk_old)
        cin["fringe rain"] += float(cb.get_data(totim=t, text="RCHA")[0]["q"].sum()) * crain[j] * d
        cin["upland infiltration"] += float(ub.get_data(totim=t, text="INFILTRATION")[0]["q"].sum()) * crain[j] * d
        cin["pond rain"] += lak["RAINFALL"][j] * crain[j] * d
        for pk, cb_ in (("GHB_EAST", M.CL_EAST), ("GHB_WEST", M.CL_WEST)):
            g = cb.get_data(totim=t, text="GHB", paknam2=pk)[0]
            cin["ghb inflow"] += float(g["q"].clip(min=0).sum()) * cb_ * d
            cout["ghb outflow"] += float((-g["q"].clip(max=0) * C[j, g["node"] - 1]).sum()) * d
        d1 = cb.get_data(totim=t, text="DRN")[0]
        cout["drain water leaving the site"] += float((-d1["q"] * C[j, d1["node"] - 1]).sum()) * d
        cout["weir"] += -lak["EXT-OUTFLOW"][j] * clk[j] * d
        e = cb.get_data(totim=t, text="EVTA")[0]
        et_at_cell_conc += float((-e["q"] * C[j, e["node"] - 1]).sum()) * d
        cold, cuz_old, clk_old = C[j], cuz[j], clk[j]
    tin, tout = sum(cin.values()), sum(cout.values())
    resid = (dm_gw + dm_uz + dm_lake) - (tin - tout)
    out["check_system_chloride_balance"] = {
        "in_kg": {k: v / 1000 for k, v in cin.items()}, "out_kg": {k: v / 1000 for k, v in cout.items()},
        "storage_change_kg": {"groundwater": dm_gw / 1000, "unsaturated zone": dm_uz / 1000, "pond": dm_lake / 1000},
        "residual_kg": resid / 1000, "residual_over_total_in": resid / tin,
        "chloride_that_transpiration_would_remove_at_cell_concentration_kg": et_at_cell_conc / 1000}
    out["check_cell_balance_reference"] = cell_balance(ws, gwf, crain)
    clean_binaries(ws)
    for f in ("marram.lst", "cl.lst"):
        (ws / f).unlink()                      # 731 budget tables each
    # the same cell balance in an advection-only variant, where it must close exactly (upstream weighting)
    ws2 = scratch(TID, "v_adv")
    a2 = M.solve({"pkg_budgets": True, "alh": 0.0, "ath": 0.0}, ws=ws2)
    out["check_cell_balance_advection_only"] = cell_balance(ws2, gwf, crain)
    out["check_cell_balance_advection_only"]["answer"] = {k: a2[k] for k in M.KEYS}
    clean_binaries(ws2)
    return out


def cell_balance(ws, gwf, crain):
    """Chloride balance of the two piezometer cells recomputed from the flow budget file: storage change against
    advection across the cell faces (upstream concentration), fringe rain at the rain chloride, recharge from the
    unsaturated zone at the UZT concentration and transpiration that removes no chloride. Without dispersion the
    balance must close; with dispersion the remainder is the net dispersive flux."""
    from flopy.mf6.utils import MfGrdFile
    grb = MfGrdFile(str(ws / "marram.disv.grb"))
    ia, ja = np.array(grb.ia), np.array(grb.ja)
    if ia[0] == 1:
        ia, ja = ia - 1, ja - 1
    ncpl = int(gwf.disv.ncpl.get_data())
    top, botm = gwf.disv.top.array, gwf.disv.botm.array.ravel()
    polys = M.cell_polygons(gwf)
    area = np.array([0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1))) for p in polys])
    hds = flopy.utils.HeadFile(ws / "marram.hds"); T = np.array(hds.get_times())
    H = hds.get_alldata().reshape(len(T), ncpl)
    C = flopy.utils.HeadFile(ws / "cl.ucn", text="CONCENTRATION").get_alldata().reshape(len(T), ncpl)
    cuz = flopy.utils.HeadFile(ws / "cl.upland.ucn", text="CONCENTRATION").get_alldata().reshape(len(T), -1)
    cb = flopy.utils.CellBudgetFile(ws / "marram.cbc", precision="double")
    uz_cells = [int(r[1][1]) for r in gwf.get_package("upland").packagedata.array]
    dt = np.diff(np.concatenate([[0.0], T]))
    c0 = pd.read_csv(INPUTS / TID / "initial_chloride.csv").sort_values("icell2d").chloride_mg_per_L.values
    res = {}
    for name, (x, y) in M.PZ.items():
        n = M.locate(gwf, x, y)
        vcell = area[n] * (top[n] - botm[n])
        cold = c0[n]; worst = 0.0; resid_sum = 0.0; thru = 0.0
        for j, t in enumerate(T):
            sat = min(max((H[j, n] - botm[n]) / (top[n] - botm[n]), 0.0), 1.0)
            vnew = M.POROSITY * sat * vcell
            vold = vnew + (cb.get_data(totim=t, text="STO-SS")[0].ravel()[n] + cb.get_data(totim=t, text="STO-SY")[0].ravel()[n]) * dt[j]
            fj = cb.get_data(totim=t, text="FLOW-JA-FACE")[0].ravel()
            rhs = 0.0
            for pos in range(ia[n] + 1, ia[n + 1]):
                q = fj[pos]
                rhs += q * (C[j, ja[pos]] if q > 0 else C[j, n])
            r = cb.get_data(totim=t, text="RCHA")[0]
            rhs += float(r["q"][r["node"] == n + 1].sum()) * crain[j]
            if n in uz_cells:
                u = cb.get_data(totim=t, text="UZF-GWRCH")[0]
                qq = float(u["q"][u["node"] == n + 1].sum())
                assert qq >= 0.0
                rhs += qq * cuz[j, uz_cells.index(n)]
            # transpiration (EVTA) removes water only: no term
            lhs = (vnew * C[j, n] - vold * cold) / dt[j]
            resid = lhs - rhs
            worst = max(worst, abs(resid) / (vnew * C[j, n] / dt[j]))
            resid_sum += resid * dt[j]; thru += abs(rhs) * dt[j]
            cold = C[j, n]
        res[name] = {"cell_1based": n + 1, "max_step_residual_over_cell_mass_per_step": worst,
                     "cumulative_residual_over_cell_mass": resid_sum / (vnew * C[-1, n])}
    return res


if __name__ == "__main__":
    t0 = time.time()
    res = reference_checks()
    ref = res["answer"]
    stored = json.loads((HERE / "answer.json").read_text())
    assert all(abs(ref[k] - stored[k]) <= 1e-9 * max(1.0, abs(stored[k])) for k in M.KEYS), "answer.json is stale"
    with Pool(2) as p:
        runs = p.map(one, RUNS, chunksize=1)
    res["runs"] = {}
    for name, v, a, wall in runs:
        s = shifts(ref, a, M.TOL)
        res["runs"][name] = {"variant": v, "answer": a, "wall_s": wall, "shift_over_tol": {k: s[k]["ratio"] for k in M.KEYS},
                             "max_shift_over_tol": max(s[k]["ratio"] for k in M.KEYS)}
        print(f"{name:22s} {wall:5.0f}s max shift/tol {res['runs'][name]['max_shift_over_tol']:.3f}  " +
              " ".join(f"{s[k]['ratio']:.3f}" for k in M.KEYS))
    half = ("dt_half", "ims_tighter", "cl_tol_1e-4", "xt3d_off", "alt_fmi_auxmixed_ts", "dt_2day", "ims_1e-4", "no_ghb_conc",
            "other_dispersivities_zero")
    for n in half:
        assert res["runs"][n]["max_shift_over_tol"] < 0.5, n
    assert res["runs"]["worst_combination"]["max_shift_over_tol"] < 1.0
    res["tol"] = M.TOL
    res["total_wall_s"] = time.time() - t0
    (HERE / "verify.json").write_text(json.dumps(res, indent=1, default=float))
    for k in ("states", "check_stage", "check_pond_chloride", "check_seepage_chloride", "check_system_chloride_balance",
              "check_cell_balance_reference", "check_cell_balance_advection_only"):
        print(k, json.dumps(res[k], indent=1, default=float))
