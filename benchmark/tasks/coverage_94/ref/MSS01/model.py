"""MSS01 reference (benchmark 5, special_sites, dev task).

Deep sheet-piled excavation: an upper sand with a shallow water table, a thin silt, and a lower sand that is dewatered
inside the pile ring by eight wells. Steady state, DIS 120 x 120 x 4, HFB ring in layers 1-3 (pile toe at the base of
layer 3), MAW wells in layer 4, standard (non-Newton) formulation with the NPF option PERCHED, so that the seepage
through the silt is driven by (head in the silt - base of the silt) wherever the lower sand has been drawn down below
the base of the silt.

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys starting with "_")
`variant` switches one thing at a time for the trap, refinement and alternative runs.
Run as a script: writes answer.json and prints the wall time.  Model units: metres and seconds."""
import sys, json, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, REF, scratch, run_mf6  # noqa: E402

TID = "MSS01"
KEYS = ["water_table_upper_sand_at_house_m", "water_level_pit_centre_m", "leakage_through_silt_L_per_s"]

# ---- what the text states ------------------------------------------------------------------------------------
P = dict(
    Lx=600.0, Ly=600.0, dx=5.0,                      # model square [m], cell size [m]
    elev=[0.0, -6.0, -7.5, -24.0, -36.0],            # interfaces [m]: upper sand | silt | lower sand above toe | below toe
    k_sand=3e-4, kv_sand=6e-5,                       # upper sand [m/s]
    k_silt=2e-8, kv_silt=2e-8,                       # silt [m/s]
    k_low=1e-4, kv_low=2e-5,                         # lower sand [m/s]
    h_edge=[-1.5, None, -6.5, -6.5],                 # fixed heads on the four model edges per layer [m]; silt edge closed
    pit=(280.0, 270.0, 325.0, 305.0),                # x0, y0, x1, y1 of the sheet-pile ring [m]
    toe=-24.0,                                       # pile toe [m]
    wells=[(287.5, 277.5), (297.5, 277.5), (307.5, 277.5), (317.5, 277.5),
           (287.5, 297.5), (297.5, 297.5), (307.5, 297.5), (317.5, 297.5)],
    q_well_Lps=6.5,                                  # each [L/s]
    r_well=0.15,                                     # well radius [m]
    house=(237.5, 287.5),                            # observation point in the upper sand [m]
)


def solve(variant=None, ws=None):
    v = dict(variant or {})
    p = dict(P); p.update(v.get("params", {}))
    ws = Path(ws) if ws else scratch(TID, "ref")
    T = float(v.get("time_factor", 1.0))             # 1 = seconds; 86400 = days (alternative unit system)
    rf = v.get("refine", 1)
    dx = p["dx"] / rf
    ncol, nrow = int(round(p["Lx"] / dx)), int(round(p["Ly"] / dx))
    elev = p["elev"]; nlay = len(elev) - 1
    xc = (np.arange(ncol) + 0.5) * dx
    yc = p["Ly"] - (np.arange(nrow) + 0.5) * dx      # row 1 is the north row
    newton = bool(v.get("newton"))
    if rf == 1:
        assert (nlay, nrow, ncol) == (4, 120, 120)

    sim = flopy.mf6.MFSimulation(sim_name=TID.lower(), sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="seconds" if T == 1 else "days", nper=1, perioddata=[(1.0, 1, 1.0)])
    if v.get("ims_kwargs") is not None:
        flopy.mf6.ModflowIms(sim, **v["ims_kwargs"])
    elif v.get("ims_default"):
        flopy.mf6.ModflowIms(sim, complexity="COMPLEX" if newton else "SIMPLE", outer_maximum=500)
    else:
        flopy.mf6.ModflowIms(sim, complexity="COMPLEX" if newton else "SIMPLE",
                             outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-9 * T, "STRICT"],
                             outer_maximum=1000, inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="pit", save_flows=True,
                               newtonoptions="NEWTON UNDER_RELAXATION" if newton else None)
    # the block of cells inside the sheet-pile rectangle
    x0, y0, x1, y1 = p["pit"]
    jin = np.where((xc > x0) & (xc < x1))[0]
    iin = np.where((yc > y0) & (yc < y1))[0]
    assert abs(len(jin) * dx - (x1 - x0)) < 1e-6 and abs(len(iin) * dx - (y1 - y0)) < 1e-6, "ring not on cell faces"
    j0, j1, i0, i1 = jin[0], jin[-1], iin[0], iin[-1]
    idomain = np.ones((nlay, nrow, ncol), int)
    if v.get("inside_inactive"):                     # alternative: excavated soil inside the ring switched off
        idomain[0:2, i0:i1 + 1, j0:j1 + 1] = 0
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx,
                            top=elev[0], botm=elev[1:], idomain=idomain)
    hedge = p["h_edge"]
    strt = v.get("strt", [-1.5, -4.0, -6.5, -6.5])
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    kh = np.array([p["k_sand"], p["k_silt"], p["k_low"], p["k_low"]]) * T
    kv = np.array([p["kv_sand"], p["kv_silt"], p["kv_low"], p["kv_low"]]) * T
    # the silt stays saturated (icelltype 0); the sands are convertible (the lower sand becomes unconfined)
    icell = v.get("icelltype", [1, 0, 1, 1])
    npf_kw = dict(icelltype=icell, k=list(kh), k33=list(kv))
    if v.get("perched", True) and not newton:
        npf_kw["perched"] = True
    if v.get("cvoptions"):
        npf_kw["cvoptions"] = v["cvoptions"]
    flopy.mf6.ModflowGwfnpf(gwf, **npf_kw)

    chd = []
    for k in range(nlay):
        if hedge[k] is None:
            continue
        for i in range(nrow):
            for j in range(ncol):
                if i in (0, nrow - 1) or j in (0, ncol - 1):
                    chd.append(((k, i, j), hedge[k]))
    assert len(chd) == 3 * (2 * nrow + 2 * ncol - 4)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    # sheet-pile ring: the faces around the block of cells inside the pit rectangle, in every layer above the toe
    if rf == 1:
        assert (len(jin), len(iin)) == (9, 7) and (i0 + 1, i1 + 1, j0 + 1, j1 + 1) == (60, 66, 57, 65)
    toe_layers = [k for k in range(nlay) if elev[k + 1] >= p["toe"] - 1e-9]      # layers wholly above the toe
    assert toe_layers == [0, 1, 2] and elev[3] == p["toe"]
    hfb_layers = v.get("hfb_layers", toe_layers)
    hyd = v.get("hydchr", 0.0)                       # watertight (HYDCHR 0 = no flow in the standard formulation)
    hfb = []
    for k in hfb_layers:
        if v.get("inside_inactive") and k < 2:
            continue                                 # no barrier needed next to switched-off cells
        for j in range(j0, j1 + 1):
            hfb.append(((k, i0 - 1, j), (k, i0, j), hyd))       # north side
            hfb.append(((k, i1, j), (k, i1 + 1, j), hyd))       # south side
        for i in range(i0, i1 + 1):
            hfb.append(((k, i, j0 - 1), (k, i, j0), hyd))       # west side
            hfb.append(((k, i, j1), (k, i, j1 + 1), hyd))       # east side
    assert v.get("inside_inactive") or len(hfb) == 2 * (len(jin) + len(iin)) * len(hfb_layers)
    if rf == 1 and "hfb_layers" not in v and not v.get("inside_inactive"):
        assert len(hfb) == 96                         # 32 faces in each of 3 layers
    hfb += v.get("extra_hfb", [])                    # used only by the alternative (explicit) perched formulation
    assert abs(2 * (len(jin) + len(iin)) * dx - 160.0) < 1e-6                     # ring length 160 m
    flopy.mf6.ModflowGwfhfb(gwf, maxhfb=len(hfb), stress_period_data=hfb)

    # wells: screened over layer 4 (-24 to -36 m), all inside the ring
    q = -p["q_well_Lps"] / 1000.0 * T * v.get("q_factor", 1.0)      # L/s -> m3 per model time unit
    wcells = []
    for (xw, yw) in p["wells"]:
        j = int(xw // dx); i = int((p["Ly"] - yw) // dx)
        assert i0 <= i <= i1 and j0 <= j <= j1, "well outside the ring"
        wcells.append((nlay - 1, i, j))
    assert len(set(wcells)) == 8
    if rf == 1:
        assert abs(-q * 8 * 1000 / T / v.get("q_factor", 1.0) - 52.0) < 1e-9     # 8 x 6.5 = 52 L/s
    if v.get("wel"):
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(c, q) for c in wcells])
    else:
        pk = [(n, p["r_well"], elev[-1], -6.5, "THIEM", 1) for n in range(len(wcells))]
        cn = [(n, 0, c, elev[-2], elev[-1], 0.0, 0.0) for n, c in enumerate(wcells)]
        flopy.mf6.ModflowGwfmaw(gwf, no_well_storage=True, nmawwells=len(wcells), packagedata=pk, connectiondata=cn,
                                perioddata=[(n, "rate", q) for n in range(len(wcells))],
                                head_filerecord="pit.maw.hds")
    extra = v.get("extra")                           # hook for the alternative (explicit) perched formulation
    if extra:
        extra(gwf, dict(T=T, nrow=nrow, ncol=ncol, dx=dx, elev=elev, kv=kv))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="pit.hds", budget_filerecord="pit.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    rt = run_mf6(ws)

    h = flopy.utils.HeadFile(str(ws / "pit.hds")).get_data()
    cbc = flopy.utils.CellBudgetFile(str(ws / "pit.cbc"), precision="double")
    fja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
    grb = flopy.mf6.utils.MfGrdFile(str(ws / "pit.dis.grb"))
    ia, ja = grb.ia, grb.ja
    ncpl = nrow * ncol
    # downward flow through the base of the silt (layer 2 -> layer 3), whole model and inside the ring
    leak = leak_pit = 0.0
    if not v.get("inside_inactive"):
        for n in range(ncpl, 2 * ncpl):
            for ip in range(ia[n] + 1, ia[n + 1]):
                if ja[ip] == n + ncpl:
                    qf = -fja[ip]                   # flowja > 0 = into cell n ; flow to the cell below = -flowja
                    leak += qf
                    i, j = divmod(n - ncpl, ncol)
                    if i0 <= i <= i1 and j0 <= j <= j1:
                        leak_pit += qf

    def at(x, y, k):
        j = int(x // dx); i = int((p["Ly"] - y) // dx)
        if rf % 2 == 1:
            assert abs(xc[j] - x) < 1e-6 and abs(yc[i] - y) < 1e-6, "point is not a cell centre"
            return float(h[k, i, j])
        return float(h[k, i - 1:i + 1, j - 1:j + 1].mean())   # even refinement: the point is a cell corner
    xcen, ycen = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    assert (xcen, ycen) == (302.5, 287.5)
    chdq = cbc.get_data(text="CHD")[0]
    node = chdq["node"] - 1
    qin = [float(chdq["q"][(node >= k * ncpl) & (node < (k + 1) * ncpl)].sum()) * 1000 / T for k in range(nlay)]
    lst = (ws / "pit.lst").read_text()
    pd = float(lst[lst.rfind("PERCENT DISCREPANCY"):].split("=")[1].split()[0])
    wet = np.abs(h) < 1e20
    inside = np.zeros((nrow, ncol), bool); inside[i0:i1 + 1, j0:j1 + 1] = True
    out = {
        "water_table_upper_sand_at_house_m": at(*p["house"], 0),
        "water_level_pit_centre_m": at(xcen, ycen, 2),
        # in steady state all water that enters the upper sand (only across its fixed-head edges) leaves through the silt
        "leakage_through_silt_L_per_s": leak * 1000.0 / T if not v.get("inside_inactive") else qin[0],
        "_heads_centre": [at(xcen, ycen, k) for k in range(nlay)],
        "_heads_house": [at(*p["house"], k) for k in range(nlay)],
        "_leak_inside_ring_Lps": leak_pit * 1000.0 / T, "_chd_in_Lps_by_layer": qin,
        "_pumped_Lps": -q * len(wcells) * 1000 / T, "_budget_pct": pd, "_mf6_s": rt,
        "_ndry_by_layer": [int((~wet[k]).sum()) for k in range(nlay)],
        "_ndry_outside_ring": [int((~wet[k] & ~inside).sum()) for k in range(nlay)],
        "_n_cells_lower_sand_below_silt_base": int((h[2] < elev[2]).sum()),
        "_min_silt_head_minus_silt_top_outside": float((h[1] - elev[1])[~inside & wet[1]].min()),
        "_min_sat_upper_sand_outside": float((h[0] - elev[1])[~inside & wet[0]].min()),
        "_min_sat_L3": float((h[2] - elev[3])[wet[2]].min()),
        "_ring_rows_cols_1based": [int(i0) + 1, int(i1) + 1, int(j0) + 1, int(j1) + 1],
        "_h_lower_outside_wall_west": float(h[2, (i0 + i1) // 2, j0 - 1]),
        "_h_upper_outside_wall_west": float(h[0, (i0 + i1) // 2, j0 - 1]),
    }
    if not v.get("wel"):
        out["_well_levels"] = [float(x) for x in
                               flopy.utils.HeadFile(str(ws / "pit.maw.hds"), text="HEAD").get_data().ravel()]
    if v.get("return_arrays"):
        out["_h"] = h; out["_ws"] = str(ws)
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    ans = {k: a[k] for k in KEYS}
    # the reference state must be sane
    assert a["_ndry_outside_ring"] == [0, 0, 0, 0], a["_ndry_outside_ring"]
    assert a["_min_silt_head_minus_silt_top_outside"] > 0.3 and a["_min_sat_upper_sand_outside"] > 2.0
    assert a["_min_sat_L3"] > 2.0 and min(a["_well_levels"]) > -36.0 and abs(a["_budget_pct"]) < 0.01
    assert abs(a["leakage_through_silt_L_per_s"] - a["_chd_in_Lps_by_layer"][0]) < 1e-3
    (REF / TID / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(a, indent=1))
    print("wall time s:", round(time.time() - t0, 1))
