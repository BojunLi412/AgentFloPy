"""XSS14 reference: groundwater age in the Alkali Flat basin (steady GWF on a DISU grid + GWT age model).

Works only from what the solver receives (tasks/coverage_94/inputs/XSS14/): loads the delivered MODFLOW 6 model with flopy,
  1. takes the irrigation wells out (the request asks for the natural, pre-development flow system),
  2. tightens the solver closure (the request asks for a flow budget that closes with 0.00 % in the listing),
  3. adds a transport model for age: zero-order production of 1 yr per yr in the water (MST), porosity by
     hydrogeologic unit, upstream advection, dispersion (alpha_L -> ALH (= ALV), alpha_TH -> ATH1,
     alpha_TV -> ATH2 (= ATV)), no diffusion, age of the northern carbonate inflow given to the inflowing water
     through an auxiliary variable of the GHB package and SSM, recharge at age 0, sinks leave at the cell's age,
  4. runs flow and age together (GWF-GWT exchange) over a geometric series of time steps that ends far beyond
     every residence time, so that the last step is the steady state,
  5. reads the ages at the sampled wells (cell that contains the screen midpoint), the flow-weighted mean age of
     Warm Springs and the natural evapotranspiration from the playa.

solve(variant) changes one thing at a time for the trap, refinement and alternative runs.
Run as a script: writes answer.json and prints the wall time.
"""
from __future__ import annotations
import csv, json, shutil, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, REF, scratch, run_mf6, clean_binaries

TID = "XSS14"
INP = INPUTS / TID
YEAR_INFLOW = 9000.0                     # age of the water entering across the northern carbonate boundary (yr)
POROSITY = {"upper_fill": 0.25, "playa_clay": 0.40, "lower_fill": 0.18, "carbonate": 0.02}
ALPHA_L, ALPHA_TH, ALPHA_TV = 200.0, 20.0, 2.0
KEY_WELLS = {"age_mw3_yr": "MW-3", "age_mw9_yr": "MW-9", "age_mw10_yr": "MW-10"}
KEYS = [*KEY_WELLS, "mean_age_warm_springs_yr", "playa_et_m3_per_yr"]

DEFAULT = dict(
    remove_wells=True,        # natural state (trap: keep the delivered wells)
    ims="tight",              # "tight" | "delivered" (trap: keep the delivered closure criteria)
    route="exchange",         # "exchange" (one simulation) | "fmi" (flow first, then transport from the saved budget)
    inflow="aux",             # "aux" (SSM, flux-type) | "cnc" (fixed concentration cells) | "none" (age 0)
    ath2=True,                # alpha_TV given as ATH2 (trap: only ATV)
    locate="xyz",             # "xyz" | "top" (uppermost cell at x, y) | "layered" (regular-layer arithmetic)
    perlen=1.0e9, nstp=40, tsmult=1.6,
    scheme="upstream", xt3d_off=False, diffc=None, atv=None, alv=None, evt_mixed=False, decay=-1.0,
    fmi_correction=False, porosity=None, inflow_age=YEAR_INFLOW, alpha=(ALPHA_L, ALPHA_TH, ALPHA_TV),
    et_all=False,             # (trap) playa ET read as the EVT total of the model (playa + meadows)
    aux_out=0.0,              # auxiliary age written on the outflow (southern) GHB cells: has no effect with SSM AUX
    gwt_ims=None, model_dir=None, keep=False,
)


# ---------------------------------------------------------------- helpers that use only the delivered files
def read_wells(inp=INP):
    with open(inp / "sample_wells.csv") as f:
        return {r["well"]: (float(r["x_km"]) * 1000.0, float(r["y_km"]) * 1000.0, float(r["screen_mid_elev_m"]))
                for r in csv.DictReader(f)}


def read_units(inp=INP):
    with open(inp / "hydrogeologic_units.csv") as f:
        rows = list(csv.DictReader(f))
    u = [None] * len(rows)
    for r in rows:
        u[int(r["node"]) - 1] = r["unit"]
    return u


def grid_arrays(gwf):
    d = gwf.disu
    top, bot = np.array(d.top.array, float), np.array(d.bot.array, float)
    verts = {int(v[0]): (float(v[1]), float(v[2])) for v in d.vertices.array}
    polys, xc, yc = [], [], []
    for c in d.cell2d.array:
        c = list(c)
        nv = int(c[3])
        polys.append([verts[int(i)] for i in c[4:4 + nv]])
        xc.append(float(c[1])); yc.append(float(c[2]))
    return top, bot, polys, np.array(xc), np.array(yc)


def point_in_poly(x, y, poly):
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            inside = not inside
    return inside


def locate(x, y, z, top, bot, polys, how="xyz"):
    """0-based node of the cell that contains the point (x, y, z)."""
    col = [n for n, p in enumerate(polys) if point_in_poly(x, y, p)]          # all cells of that plan position
    assert col, (x, y)
    if how == "xyz":
        hit = [n for n in col if bot[n] <= z < top[n]]
        assert len(hit) == 1, (x, y, z, hit)
        return hit[0]
    if how == "top":                                                          # trap: uppermost cell at (x, y)
        return min(col)
    if how == "layered":
        # trap: read the grid as regular layers of ncpl cells in one plan order (ncpl = number of nodes before a
        # plan position repeats); go down from the uppermost cell in steps of ncpl nodes
        ncpl = _n_first_layer(polys)
        cand = [min(col) + k * ncpl for k in range(len(top) // ncpl + 1) if min(col) + k * ncpl < len(top)]
        hit = [n for n in cand if bot[n] <= z < top[n]]
        return hit[0] if hit else min(cand, key=lambda n: abs(0.5 * (top[n] + bot[n]) - z))
    raise ValueError(how)


def _n_first_layer(polys):
    """Number of nodes before the first node whose plan position repeats (what a layered reading takes as ncpl)."""
    seen = set()
    for n, p in enumerate(polys):
        key = tuple(p)
        if key in seen:
            return n
        seen.add(key)
    return len(polys)


def budget_by_name(cbcfile, pkg_text, spd):
    """Sum of a list-package budget record per boundname (entries of the record are in package order)."""
    import flopy
    cbc = flopy.utils.CellBudgetFile(str(cbcfile), precision="double")
    rec = cbc.get_data(text=pkg_text)[-1]
    assert len(rec) == len(spd), (pkg_text, len(rec), len(spd))
    out = {}
    for r, e in zip(rec, spd):
        assert int(r["node"]) - 1 == int(e["cellid"][0])
        out.setdefault(str(e["boundname"]).lower(), []).append((int(r["node"]) - 1, float(r["q"])))
    return out


# ---------------------------------------------------------------- the reference workflow
def solve(variant=None, ws=None):
    import flopy
    v = {**DEFAULT, **(variant or {})}
    inp = INP
    model_dir = Path(v["model_dir"]) if v["model_dir"] else inp / "model"
    data_dir = model_dir.parent
    ws = Path(ws) if ws else scratch(TID, "ref")
    t0 = time.time()

    sim = flopy.mf6.MFSimulation.load(sim_ws=str(model_dir), verbosity_level=0)
    sim.simulation_data.float_precision = 10
    sim.set_sim_path(str(ws))
    gwf = sim.get_model()
    gname = gwf.name
    nodes = int(gwf.disu.nodes.get_data())
    top, bot, polys, xc, yc = grid_arrays(gwf)
    assert gwf.disu.length_units.get_data().lower().startswith("meter")
    assert sim.tdis.time_units.get_data().lower().startswith("year")

    # 1. natural flow system: no pumping
    if v["remove_wells"]:
        assert gwf.get_package("wel") is not None
        gwf.remove_package("wel")
        assert gwf.get_package("wel") is None

    # 2. closure criteria of the flow solution
    if v["ims"] == "tight":
        sim.remove_package("ims")
        ims_f = flopy.mf6.ModflowIms(sim, print_option="summary", outer_dvclose=1e-8, outer_maximum=500,
                                     inner_maximum=300, inner_dvclose=1e-10, rcloserecord=[1e-4, "strict"],
                                     linear_acceleration="bicgstab", under_relaxation="dbd",
                                     under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
                                     under_relaxation_gamma=0.2, under_relaxation_momentum=0.0,
                                     relaxation_factor=0.97, filename=f"{gname}.ims")
        sim.register_ims_package(ims_f, [gname])
    elif isinstance(v["ims"], dict):          # (tests) any other closure settings
        sim.remove_package("ims")
        ims_f = flopy.mf6.ModflowIms(sim, print_option="summary", filename=f"{gname}.ims", **v["ims"])
        sim.register_ims_package(ims_f, [gname])

    # the package lists (needed for the outputs and for the inflow age)
    ghb = gwf.get_package("ghb")
    ghb_spd = ghb.stress_period_data.get_data(0)
    evt_spd = gwf.get_package("evt").stress_period_data.get_data(0)
    drn_spd = gwf.get_package("drn").stress_period_data.get_data(0)
    inflow_cells = [int(r["cellid"][0]) for r in ghb_spd if str(r["boundname"]).lower() == "underflow_in"]
    assert len(inflow_cells) == 18 or v["model_dir"], len(inflow_cells)

    # 3. inflow age as an auxiliary variable of the GHB package (only the cells of the northern boundary carry it)
    if v["inflow"] == "aux":
        rows = [(int(r["cellid"][0]), float(r["bhead"]), float(r["cond"]),
                 v["inflow_age"] if str(r["boundname"]).lower() == "underflow_in" else v["aux_out"], str(r["boundname"]))
                for r in ghb_spd]
        gwf.remove_package("ghb")
        flopy.mf6.ModflowGwfghb(gwf, pname="ghb", save_flows=True, boundnames=True, auxiliary=["AGE"],
                                maxbound=len(rows), stress_period_data={0: rows}, filename=f"{gname}.ghb")
    if v["evt_mixed"]:        # (not the reference) evapotranspiration that leaves the "solute" behind
        rows = [(int(r["cellid"][0]), float(r["surface"]), float(r["rate"]), float(r["depth"]), 0.0, str(r["boundname"]))
                for r in evt_spd]
        gwf.remove_package("evt")
        flopy.mf6.ModflowGwfevt(gwf, pname="evt", save_flows=True, boundnames=True, auxiliary=["AGE"], nseg=1,
                                maxbound=len(rows), stress_period_data={0: rows}, filename=f"{gname}.evt")

    # 4. time discretisation of the age run (the flow stays steady)
    sim.tdis.nper = 1
    sim.tdis.perioddata = [(v["perlen"], v["nstp"], v["tsmult"])]

    units = read_units(data_dir)
    assert len(units) == nodes
    por_by_unit = v["porosity"] or POROSITY
    por = np.array([por_by_unit[u] for u in units])
    aL, aTH, aTV = v["alpha"] or (0.0, 0.0, 0.0)

    def add_gwt(sim_t, exchange):
        gwt = flopy.mf6.ModflowGwt(sim_t, modelname="age", save_flows=True)
        d = gwf.disu
        flopy.mf6.ModflowGwtdisu(gwt, length_units="meters", nodes=nodes, nja=int(d.nja.get_data()),
                                 nvert=int(d.nvert.get_data()), top=d.top.array, bot=d.bot.array, area=d.area.array,
                                 iac=d.iac.array, ja=d.ja.array, ihc=d.ihc.array, cl12=d.cl12.array,
                                 hwva=d.hwva.array, angldegx=d.angldegx.array, vertices=d.vertices.array,
                                 cell2d=d.cell2d.array)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtadv(gwt, scheme=v["scheme"])
        dsp = dict(alh=aL, ath1=aTH)
        if v["ath2"]:
            dsp["ath2"] = aTV if v["ath2"] is True else v["ath2"]                      # vertical transverse dispersivity of horizontally flowing water
            dsp["atv"] = aTV if v["atv"] is None else v["atv"]
        else:
            dsp["atv"] = aTV                       # trap: ATH2 left out, so MF6 sets ATH2 = ATH1
        if v["alv"] is not None:
            dsp["alv"] = v["alv"]
        if v["diffc"] is not None:
            dsp["diffc"] = v["diffc"]
        if v["alpha"] is not None:
            flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=v["xt3d_off"], **dsp)
        flopy.mf6.ModflowGwtmst(gwt, porosity=por, zero_order_decay=True, decay=v["decay"])
        src = []
        if v["inflow"] == "aux":
            src.append(("ghb", "AUX", "AGE"))
        if v["evt_mixed"]:
            src.append(("evt", "AUXMIXED", "AGE"))
        flopy.mf6.ModflowGwtssm(gwt, sources=src if src else None)
        if v["inflow"] == "cnc":
            flopy.mf6.ModflowGwtcnc(gwt, stress_period_data={0: [(n, v["inflow_age"]) for n in inflow_cells]})
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="age.ucn", budget_filerecord="age.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")],
                               printrecord=[("BUDGET", "LAST")])
        kw = v["gwt_ims"] or dict(outer_dvclose=1e-6, outer_maximum=100, inner_maximum=500, inner_dvclose=1e-8,
                                  rcloserecord=[1e-10, "relative_rclose"], linear_acceleration="bicgstab",
                                  relaxation_factor=0.97)
        ims_t = flopy.mf6.ModflowIms(sim_t, print_option="summary", filename="age.ims", **kw)
        sim_t.register_ims_package(ims_t, ["age"])
        if exchange:
            flopy.mf6.ModflowGwfgwt(sim_t, exgtype="GWF6-GWT6", exgmnamea=gname, exgmnameb="age", filename="age.gwfgwt")
        return gwt

    if v["route"] == "exchange":
        add_gwt(sim, True)
        sim.write_simulation(silent=True)
        run_mf6(ws)
        ws_t = ws
    else:
        # flow alone (one steady step), then a transport simulation that reads the saved heads and budget (FMI)
        sim.tdis.perioddata = [(1.0, 1, 1.0)]
        sim.write_simulation(silent=True)
        run_mf6(ws)
        ws_t = ws / "transport"
        ws_t.mkdir(exist_ok=True)
        sim_t = flopy.mf6.MFSimulation(sim_name="age", sim_ws=str(ws_t), exe_name="mf6")
        sim_t.simulation_data.float_precision = 10
        flopy.mf6.ModflowTdis(sim_t, time_units="years", nper=1, perioddata=[(v["perlen"], v["nstp"], v["tsmult"])])
        gwt = add_gwt(sim_t, False)
        flopy.mf6.ModflowGwtfmi(gwt, flow_imbalance_correction=v["fmi_correction"],
                                packagedata=[("GWFHEAD", f"../{gname}.hds"), ("GWFBUDGET", f"../{gname}.cbc")])
        sim_t.write_simulation(silent=True)
        run_mf6(ws_t)

    # 5. results
    head = flopy.utils.HeadFile(str(ws / f"{gname}.hds")).get_data().ravel()
    ucn = flopy.utils.HeadFile(str(ws_t / "age.ucn"), text="CONCENTRATION")
    times = ucn.get_times()
    age = ucn.get_data(totim=times[-1]).ravel()
    age_prev = ucn.get_data(totim=times[-2]).ravel() if len(times) > 1 else None
    wells = read_wells(data_dir)
    node = {w: locate(*wells[w], top, bot, polys, v["locate"]) for w in wells}
    evt = budget_by_name(ws / f"{gname}.cbc", "EVT", evt_spd)
    drn = budget_by_name(ws / f"{gname}.cbc", "DRN", drn_spd)
    ghbq = budget_by_name(ws / f"{gname}.cbc", "GHB", ghb_spd)
    q_in = np.array([q for _, q in ghbq["underflow_in"]])
    q_out = np.array([q for _, q in ghbq["underflow_out"]])
    # uppermost cell of every plan position: the water table must not stand above the land surface
    first = {}
    for n, p in enumerate(polys):
        first.setdefault(tuple(p), n)
    topn = np.array(sorted(first.values()))
    ws_q = np.array([q for _, q in drn["warm_springs"]])
    ws_c = np.array([age[n] for n, _ in drn["warm_springs"]])
    assert (ws_q <= 0).all()
    ans = {
        **{k: float(age[node[w]]) for k, w in KEY_WELLS.items()},
        "mean_age_warm_springs_yr": float((ws_q * ws_c).sum() / ws_q.sum()),
        "playa_et_m3_per_yr": float(-sum(q for _, q in evt["playa"])),
    }
    if v["et_all"]:
        ans["playa_et_m3_per_yr"] = float(-sum(q for lst_ in evt.values() for _, q in lst_))
    # information for the checks (not graded)
    lst = (ws / f"{gname}.lst").read_text()
    i = lst.rfind("PERCENT DISCREPANCY")
    info = dict(
        wall_s=round(time.time() - t0, 1), nodes=nodes, well_nodes={w: int(n) + 1 for w, n in node.items()},
        well_ages={w: float(age[n]) for w, n in node.items()},
        flow_budget_discrepancy_percent=float(lst[i:].split("=")[1].split()[0]),
        warm_springs_m3_per_yr=float(-ws_q.sum()), n_warm_springs=int(len(ws_q)),
        phreatophyte_et_m3_per_yr=float(-sum(q for _, q in evt.get("phreatophytes", []))),
        n_playa=len(evt["playa"]), age_min=float(age.min()), age_max=float(age.max()),
        head_min=float(head.min()), head_max=float(head.max()),
        min_sat_thickness=float((head - bot).min()),
        n_columns=int(len(topn)), max_head_above_land=float((head[topn] - top[topn]).max()),
        underflow_in_m3_per_yr=float(q_in.sum()), n_underflow_in=int(len(q_in)), min_q_underflow_in=float(q_in.min()),
        underflow_out_m3_per_yr=float(-q_out.sum()), max_q_underflow_out=float(q_out.max()),
        willow_seeps_m3_per_yr=float(-sum(q for _, q in drn.get("willow_seeps", []))),
        last_step_rel_change=(None if age_prev is None else
                              float(max(abs(age[node[w]] / age_prev[node[w]] - 1.0) for w in KEY_WELLS.values()))),
        end_time_yr=float(times[-1]), n_steps=len(times),
    )
    solve.last = dict(ws=ws, ws_t=ws_t, head=head, age=age, top=top, bot=bot, xc=xc, yc=yc, por=por, info=info,
                      gname=gname, evt=evt, drn=drn, ghb=ghbq, node=node, units=units, topn=topn,
                      area=np.array(gwf.disu.area.array, float), iac=np.array(gwf.disu.iac.array, int),
                      ja=np.array(gwf.disu.ja.array, int), evt_spd=evt_spd)
    if not v["keep"]:
        clean_binaries(ws)
    return ans


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    info = solve.last["info"]
    # what the text states
    assert info["nodes"] == 2796 and info["n_warm_springs"] == 3 and info["n_underflow_in"] == 18
    assert info["min_q_underflow_in"] > 0 and info["max_q_underflow_out"] < 0      # inflow in the north only
    assert info["max_head_above_land"] < 0 and info["min_sat_thickness"] > 5       # no flooding, no dry cells
    assert abs(info["flow_budget_discrepancy_percent"]) < 0.005 and info["last_step_rel_change"] < 1e-6
    assert info["age_min"] > 0
    dt = time.time() - t0
    (REF / TID / "answer.json").write_text(json.dumps(a, indent=1))
    (REF / TID / "reference_info.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(a, indent=1))
    print(json.dumps(info, indent=1))
    print(f"wall time {dt:.1f} s")
