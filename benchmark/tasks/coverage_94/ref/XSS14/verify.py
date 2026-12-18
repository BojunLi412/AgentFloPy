"""XSS14 verification -> verify.json.

  A  time: the reference series of steps against one single very long step and against 400 equal steps
  B  route: one simulation with a GWF-GWT exchange against flow first and transport from the saved budget (FMI)
  C  flow closure: looser and MF6-default closure settings
  D  independent checks, one per graded key
       D1 ages without dispersion from an own sparse upstream solver fed with the MF6 flows (all age keys)
       D2 age balance of the whole basin: sum over outlets of Q x age = pore volume + inflow x 9000 yr
       D3 Warm Springs: mean age from the mass budget of the transport model (SSM record)
       D4 playa ET recomputed from the heads with the linear ET function; water budget of the flow model
  E  what the text leaves open (must stay below tol/2)
  F  space: the same basin generated on refined grids (information: the grid is part of the delivered model)

Run on a compute node:  drafts/special_sites/sr tasks/coverage_94/ref/XSS14 verify.py
"""
import csv, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REF, DRAFT, scratch, clean_binaries
import model as M
import build_basin as bb

TID = "XSS14"
TOL = {"age_mw3_yr": 0.03, "age_mw9_yr": 0.03, "age_mw10_yr": 0.03, "mean_age_warm_springs_yr": 0.03,
       "playa_et_m3_per_yr": 0.02}


def rel(a, ref):
    return {k: a[k] / ref[k] - 1.0 for k in ref}


def worst(d):
    """largest |relative change| / tolerance over the keys"""
    return max(abs(d[k]) / TOL[k] for k in d)


def own_advective_age(L, inflow_age):
    """Steady upstream age without dispersion, from the MF6 flows (FLOW-JA-FACE and the package flows)."""
    import flopy
    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import spsolve
    cbc = flopy.utils.CellBudgetFile(str(L["ws"] / f"{L['gname']}.cbc"), precision="double")
    fja = cbc.get_data(text="FLOW-JA-FACE")[-1].ravel()
    iac, ja = L["iac"], L["ja"]
    n = len(iac)
    assert ja[0] == 0, "flopy gives JA zero-based"
    A = lil_matrix((n, n))
    b = np.zeros(n)
    sat = np.clip((L["head"] - L["bot"]) / (L["top"] - L["bot"]), 0.0, 1.0)
    b += L["por"] * sat * L["area"] * (L["top"] - L["bot"])          # production: 1 yr per yr in the water
    ipos = 0
    resid = np.zeros(n)
    for i in range(n):
        for jj in range(ipos + 1, ipos + iac[i]):
            m, q = ja[jj], fja[jj]                                    # q > 0: flow into cell i from cell m
            resid[i] += q
            if q > 0:
                A[i, m] -= q
            else:
                A[i, i] += -q
        ipos += iac[i]
    for txt in ("RCH", "EVT", "DRN", "GHB"):
        for r in cbc.get_data(text=txt)[-1]:
            i, q = int(r["node"]) - 1, float(r["q"])
            resid[i] += q
            if q < 0:
                A[i, i] += -q
    for i, q in L["ghb"]["underflow_in"]:
        b[i] += q * inflow_age
    c = spsolve(A.tocsr(), b)
    return c, float(np.abs(resid).max())


def main():
    t00 = time.time()
    out = {}
    ref = json.loads((REF / TID / "answer.json").read_text())
    a = M.solve({"keep": True}, ws=scratch(TID, "v_ref"))
    L = dict(M.solve.last)
    assert all(abs(a[k] / ref[k] - 1) < 1e-9 for k in ref), "answer.json is not the current reference"
    info = L["info"]

    def run(variant, name):
        r = M.solve(variant, ws=scratch(TID, f"v_{name}"))
        return r, dict(M.solve.last["info"])

    # ---- A time
    A = {}
    for nm, var in (("one_step_1e12yr", dict(perlen=1e12, nstp=1, tsmult=1.0)),
                    ("400_equal_steps_2e6yr", dict(perlen=2e6, nstp=400, tsmult=1.0)),
                    ("20_steps_x2.5", dict(nstp=20, tsmult=2.5)),
                    ("80_steps_x1.25_1e8yr", dict(perlen=1e8, nstp=80, tsmult=1.25))):
        r, _ = run(var, "A_" + nm)
        A[nm] = rel(r, ref)
    out["A_time"] = dict(runs=A, worst_over_tol=max(worst(d) for d in A.values()),
                         reference_last_step_rel_change=info["last_step_rel_change"])
    # ---- B route
    r, ib = run(dict(route="fmi"), "B_fmi")
    out["B_route_fmi"] = dict(rel=rel(r, ref), worst_over_tol=worst(rel(r, ref)))
    # ---- C flow closure
    C = {}
    base = dict(linear_acceleration="bicgstab", under_relaxation="dbd", under_relaxation_theta=0.7,
                under_relaxation_kappa=0.1, under_relaxation_gamma=0.2, under_relaxation_momentum=0.0,
                relaxation_factor=0.97, outer_maximum=200, inner_maximum=200)
    for nm, kw in (("dvclose_1e-3_rclose_100", dict(base, outer_dvclose=1e-3, inner_dvclose=1e-4, rcloserecord=[100.0, "strict"])),
                   ("dvclose_1e-2_rclose_1000", dict(base, outer_dvclose=1e-2, inner_dvclose=1e-3, rcloserecord=[1000.0, "strict"])),
                   ("mf6_complexity_moderate", dict(linear_acceleration="bicgstab", complexity="moderate"))):
        r, ii = run(dict(ims=kw, route="fmi"), "C_" + nm)
        C[nm] = dict(rel=rel(r, ref), discrepancy_percent=ii["flow_budget_discrepancy_percent"])
    out["C_flow_closure"] = dict(runs=C, worst_over_tol=max(worst(d["rel"]) for d in C.values()))

    # ---- D1 own advective solver against MF6 without dispersion
    r0 = M.solve({"alpha": None, "keep": True}, ws=scratch(TID, "v_D1_nodsp"))
    L0 = dict(M.solve.last)
    c, resid = own_advective_age(L0, M.YEAR_INFLOW)
    own = {k: float(c[L0["node"][w]]) for k, w in M.KEY_WELLS.items()}
    q = np.array([x for _, x in L0["drn"]["warm_springs"]]); cc = np.array([c[i] for i, _ in L0["drn"]["warm_springs"]])
    own["mean_age_warm_springs_yr"] = float((q * cc).sum() / q.sum())
    agekeys = [k for k in ref if k != "playa_et_m3_per_yr"]
    out["D1_own_upstream_solver_no_dispersion"] = dict(
        mf6_no_dispersion={k: r0[k] for k in agekeys}, own_solver=own,
        rel_diff={k: own[k] / r0[k] - 1 for k in agekeys},
        max_rel_diff_all_cells=float(np.abs(c / L0["age"] - 1).max()),
        max_cell_flow_residual_m3_per_yr=resid,
        effect_of_dispersion_on_reference={k: ref[k] / r0[k] - 1 for k in agekeys})
    # ---- D2 age balance of the basin (reference run, with dispersion)
    sat = np.clip((L["head"] - L["bot"]) / (L["top"] - L["bot"]), 0.0, 1.0)
    pore = float((L["por"] * sat * L["area"] * (L["top"] - L["bot"])).sum())
    qin = sum(x for _, x in L["ghb"]["underflow_in"])
    outflux, qout = 0.0, 0.0
    for grp in (L["evt"], L["drn"], {"o": L["ghb"]["underflow_out"]}):
        for name, lst in grp.items():
            for i, x in lst:
                outflux += -x * L["age"][i]; qout += -x
    out["D2_age_balance"] = dict(pore_volume_m3=pore, inflow_m3_per_yr=qin, outflow_m3_per_yr=qout,
                                 sum_outlets_Q_age=outflux, pore_volume_plus_inflow_age=pore + qin * M.YEAR_INFLOW,
                                 rel_error=outflux / (pore + qin * M.YEAR_INFLOW) - 1.0,
                                 mean_age_all_outlets_yr=outflux / qout,
                                 pore_volume_over_throughflow_yr=pore / qout)
    # ---- D3 Warm Springs from the mass budget of the transport model
    import flopy
    tb = flopy.utils.CellBudgetFile(str(L["ws_t"] / "age.cbc"), precision="double")
    ssm = tb.get_data(text="SOURCE-SINK MIX")[-1]
    ws_nodes = {i: x for i, x in L["drn"]["warm_springs"]}
    gb = flopy.utils.CellBudgetFile(str(L["ws"] / f"{L['gname']}.cbc"), precision="double")
    drn_rec = gb.get_data(text="DRN")[-1]
    ndrn = len(drn_rec)
    # the SSM record lists the entries of every flow package one package after the other (node2 = entry number)
    starts = [i for i in range(len(ssm)) if int(ssm["node2"][i]) == 1 and
              np.array_equal(ssm["node"][i:i + ndrn], drn_rec["node"]) and
              np.array_equal(ssm["node2"][i:i + ndrn], np.arange(1, ndrn + 1))]
    assert len(starts) == 1, starts
    seg = ssm[starts[0]:starts[0] + ndrn]
    mass = sum(float(s_["q"]) for s_ in seg if int(s_["node"]) - 1 in ws_nodes)
    mean_ssm = mass / sum(ws_nodes.values())
    out["D3_springs_from_transport_budget"] = dict(mean_age_yr=mean_ssm, rel_diff=mean_ssm / ref["mean_age_warm_springs_yr"] - 1)
    # ---- D4 playa ET from the heads
    et = 0.0
    for r_ in L["evt_spd"]:
        if str(r_["boundname"]).lower() == "playa":
            i = int(r_["cellid"][0])
            f = np.clip(1.0 - (float(r_["surface"]) - L["head"][i]) / float(r_["depth"]), 0.0, 1.0)
            et += float(r_["rate"]) * L["area"][i] * f
    lst = (L["ws"] / f"{L['gname']}.lst").read_text()
    i = lst.rfind("TOTAL IN =");  tin = float(lst[i:].split("=")[1].split()[0])
    i = lst.rfind("TOTAL OUT ="); tout = float(lst[i:].split("=")[1].split()[0])
    out["D4_playa_et_from_heads"] = dict(et_m3_per_yr=et, rel_diff=et / ref["playa_et_m3_per_yr"] - 1,
                                         total_in=tin, total_out=tout, in_minus_out=tin - tout,
                                         budget=dict(recharge=tin - info["underflow_in_m3_per_yr"],
                                                     underflow_in=info["underflow_in_m3_per_yr"],
                                                     playa_et=ref["playa_et_m3_per_yr"],
                                                     phreatophyte_et=info["phreatophyte_et_m3_per_yr"],
                                                     warm_springs=info["warm_springs_m3_per_yr"],
                                                     willow_seeps=info["willow_seeps_m3_per_yr"],
                                                     underflow_out=info["underflow_out_m3_per_yr"]))
    clean_binaries(L["ws"], L0["ws"])

    # ---- E choices the text leaves open
    E = {}
    for nm, var in (("ATV_20_instead_of_2", dict(atv=20.0)),
                    ("aux_age_9000_also_on_outflow_cells", dict(aux_out=9000.0)),
                    ("fmi_route_with_flow_imbalance_correction", dict(route="fmi", fmi_correction=True)),
                    ("transport_ims_mf6_defaults_bicgstab", dict(gwt_ims=dict(linear_acceleration="bicgstab"))),
                    ("transport_ims_loose", dict(gwt_ims=dict(linear_acceleration="bicgstab", outer_dvclose=1.0,
                                                               inner_dvclose=0.1, rcloserecord=[1000.0, "strict"])))):
        r, _ = run(var, "E_" + nm)
        E[nm] = rel(r, ref)
    out["E_open_choices"] = dict(runs=E, worst_over_tol=max(worst(d) for d in E.values()))
    S = {}
    for nm, var in (("xt3d_off (text asks for the default XT3D form)", dict(xt3d_off=True)),
                    ("diffusion 0.03 m2/yr (text: no diffusion)", dict(diffc=0.03)),
                    ("ALV 20 (text: alpha_L 200 m for any flow direction)", dict(alv=20.0))):
        r, _ = run(var, "E2_" + nm.split()[0])
        S[nm] = rel(r, ref)
    out["E_stated_choices_for_information"] = S

    # ---- F refined grids (the delivered grid is prescribed; this shows how far it is from grid convergence)
    def objects(g):
        """Areas and totals of the boundary features of a generated grid (are the grids the same physical object?)."""
        st, k, k33 = bb.stresses(g)
        ar = g["area"]
        return dict(model_area_km2=float(g["colex"].sum() * g["dx"] ** 2 / 1e6),
                    playa_area_km2=float(sum(ar[n] for n, *_r, b in st["evt"] if b == "playa") / 1e6),
                    meadow_area_km2=float(sum(ar[n] for n, *_r, b in st["evt"] if b == "phreatophytes") / 1e6),
                    recharge_m3_per_yr=float(sum(ar[n] * r for n, r, b in st["rch"])),
                    warm_springs_area_km2=float(sum(ar[n] for n, *_r, b in st["drn"] if b == "warm_springs") / 1e6),
                    ghb_in_conductance_m2_per_yr=float(sum(c for n, h, c, b in st["ghb"] if b == "underflow_in")),
                    ghb_out_conductance_m2_per_yr=float(sum(c for n, h, c, b in st["ghb"] if b == "underflow_out")),
                    pumping_m3_per_yr=float(-sum(q for n, q, b in st["wel"])))

    F = {"delivered grid (plan x1, vertical x1)": dict(nodes=int(bb.build_grid(1, 1)["nodes"]), objects=objects(bb.build_grid(1, 1)))}
    for nref, vref in ((1, 2), (2, 1), (2, 2)):
        g = bb.build_grid(nref, vref)
        d = scratch(TID, f"v_F_grid_{nref}{vref}")
        zl = g["land"][g["row"], g["col"]]
        bb.write_gwf(d / "model", g, strt=np.clip(zl - 6.0, 1244.0, 1300.0), wells=True, ims="tight")
        with open(d / "sample_wells.csv", "w", newline="") as f:
            f.write((M.INP / "sample_wells.csv").read_text())
        with open(d / "hydrogeologic_units.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(["node", "unit"])
            for n in range(g["nodes"]):
                w.writerow([n + 1, bb.UNITS[int(g["lay"][n])]])
        t0 = time.time()
        r = M.solve({"model_dir": str(d / "model")}, ws=scratch(TID, f"v_F_run_{nref}{vref}"))
        F[f"plan x{nref}, vertical x{vref}"] = dict(nodes=g["nodes"], rel=rel(r, ref), wall_s=round(time.time() - t0, 1),
                                                    objects=objects(g))
        clean_binaries(d)
    out["F_refined_grids_information"] = F

    out["wall_s"] = round(time.time() - t00, 1)
    (REF / TID / "verify.json").write_text(json.dumps(out, indent=1, default=float))
    clean_binaries(DRAFT / "scratch" / TID)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
