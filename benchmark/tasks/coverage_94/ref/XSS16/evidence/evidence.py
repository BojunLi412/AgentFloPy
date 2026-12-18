"""XSS16: minimal evidence models for the MF6 6.8.1 behaviour behind the mf6_behavior traps (and for one design
decision).  Each model has a handful of cells and runs in a second.

    python evidence.py          -> prints the results and writes RESULTS.txt

E1  SSM and an evapotranspiration sink (trap 1).  A closed box of water loses water to EVT only.
    No SSM entry, or an auxiliary concentration of 0 with AUX: the concentration stays at its initial value, i.e.
    the solute leaves with the transpired water.  AUXMIXED with 0 (or an SPC file with MIXED): the solute stays and
    the concentration rises as the water volume falls.
E2  MVR and the budget of the provider (trap 2).  A drain whose water is partly moved to a lake appears in the
    flow budget and in the transport budget as two entries, DRN (not moved) and DRN-TO-MVR (moved).
E3  A separate transport simulation without the mover file (trap 3).  With FMI reading the flow, lake and mover
    budget files plus MVT the lake concentration equals that of the coupled simulation; without GWFMOVER and MVT the
    run ends normally, without a message, and the moved water enters the lake with zero concentration.
    In one simulation (GWF-GWT exchange) MF6 refuses to run without MVT (so that case is not silent).
E5  Why the delivered UZF package has no groundwater ET and no seepage option (design decision, not a trap).
    Neither UZT nor SSM has a term for UZF-GWET or UZF-GWD: the water leaves, the solute stays in the cell.  For ET
    that happens to be the stated intent, for seepage it is not (and with a mover MVT would pass that water on at the
    infiltration concentration).
E4  Why the delivered model has no rejected infiltration (design decision, not a trap).  UZT books rejected
    infiltration at the infiltration concentration but removes it in the equations at the concentration of the UZF
    cell: the solute budget of UZT does not close, and MVT hands the moved water on at the infiltration
    concentration.
"""
import re, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries  # noqa: E402
import flopy  # noqa: E402

TID = "XSS16"
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def ims(sim, name, models, tol=1e-9):
    i = flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", outer_dvclose=tol, inner_dvclose=tol / 10, rcloserecord=tol,
                             outer_maximum=500, inner_maximum=200, linear_acceleration="bicgstab")
    sim.register_ims_package(i, models)


def budget_lines(lst, title, names):
    """Cumulative IN and OUT of the named entries in the last budget table with this title."""
    txt = Path(lst).read_text()
    m = list(re.finditer(re.escape(title) + r" BUDGET FOR ENTIRE MODEL.*?PERCENT DISCREPANCY =\s+(\S+)", txt, re.S))[-1]
    body = m.group(0)
    i_out = body.index("OUT:")
    res = {}
    for nm in names:
        pat = r"\s" + re.escape(nm) + r" =\s+(\S+)"
        a = re.search(pat, body[:i_out]); b = re.search(pat, body[i_out:])
        res[nm] = (float(a.group(1)) if a else None, float(b.group(1)) if b else None)
    res["percent discrepancy (cumulative)"] = float(m.group(1))
    return res


# ------------------------------------------------------------------------------------------------ E1
def e1(mode):
    ws = scratch(TID, "ev_e1_" + mode)
    sim = flopy.mf6.MFSimulation(sim_name="e1", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 100, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    ims(sim, "f", ["f"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=2, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=0.3, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    kw = {}
    if mode in ("aux", "auxmixed"):
        kw = dict(auxiliary=["c"], aux={0: [np.zeros((1, 2))]})
    # constant ET of 0.006 m/d (surface far above, large extinction depth keeps the rate nearly constant)
    flopy.mf6.ModflowGwfevta(gwf, pname="evt", surface=8.0, depth=1.0e6, rate=0.006 * 1.0e6 / (1.0e6 - 1.0), **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", saverecord=[("head", "last")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    ims(sim, "t", ["t"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=2, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    src, fin = None, None
    if mode == "aux":
        src = [("evt", "AUX", "c")]
    elif mode == "auxmixed":
        src = [("evt", "AUXMIXED", "c")]
    elif mode in ("spc", "spc_mixed"):
        (ws / "t.evt.spc").write_text("BEGIN options\n  READASARRAYS\nEND options\nBEGIN period 1\n  CONCENTRATION\n"
                                      "    CONSTANT 0.0\nEND period\n")
        fin = [("evt", "t.evt.spc", "MIXED")] if mode == "spc_mixed" else [("evt", "t.evt.spc")]
    flopy.mf6.ModflowGwtssm(gwt, sources=src, fileinput=fin)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("concentration", "last")],
                           printrecord=[("budget", "last")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "f.hds").get_data()[0, 0, 0]
    c = flopy.utils.HeadFile(ws / "t.ucn", text="CONCENTRATION").get_data()[0, 0, 0]
    clean_binaries(ws)
    return h, c


# ------------------------------------------------------------------------------------------------ E2, E3
def e23(coupling):
    """3 cells in a row: GHB (source water of 50 mg/L) - drain (75 % moved to the lake) - lake above cell 3."""
    ws = scratch(TID, "ev_e23_" + coupling)
    sim = flopy.mf6.MFSimulation(sim_name="e2", sim_ws=str(ws), exe_name=str(MF6))
    per = [(200.0, 200, 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=per, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    ims(sim, "f", ["f"])
    dis = dict(nlay=1, nrow=1, ncol=3, delr=10.0, delc=10.0, top=[[[10.0, 10.0, 8.0]]], botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    sep = coupling != "exchange"
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=5.0, save_saturation=sep or None, save_specific_discharge=sep or None)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.3, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=9.0)
    flopy.mf6.ModflowGwfghb(gwf, pname="ghb", auxiliary=["c"], stress_period_data=[[(0, 0, 0), 9.8, 5.0, 50.0]])
    flopy.mf6.ModflowGwfdrn(gwf, pname="drn", mover=True, stress_period_data=[[(0, 0, 1), 9.0, 4.0]])
    flopy.mf6.ModflowGwflak(gwf, pname="lak", nlakes=1, mover=True, packagedata=[[0, 9.0, 1]],
                            connectiondata=[[0, 0, (0, 0, 2), "vertical", 0.002, 0.0, 0.0, 0.0, 0.0]],
                            budget_filerecord="f.lak.bud", save_flows=True)
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=2, packages=[("drn",), ("lak",)],
                            perioddata={0: [["drn", 0, "lak", 0, "factor", 0.75]]}, budget_filerecord="f.mvr.bud")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", budget_filerecord="f.cbc",
                           saverecord=[("head", "all"), ("budget", "all")], printrecord=[("budget", "last")])
    if sep:
        sim.write_simulation(silent=True)
        run_mf6(ws)
        wst = ws / "t"
        wst.mkdir()
        simt = flopy.mf6.MFSimulation(sim_name="e3", sim_ws=str(wst), exe_name=str(MF6))
        flopy.mf6.ModflowTdis(simt, nper=1, perioddata=per, time_units="days")
    else:
        simt, wst = sim, ws
    gwt = flopy.mf6.ModflowGwt(simt, modelname="t")
    ims(simt, "t", ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=50.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("ghb", "AUX", "c")])
    flopy.mf6.ModflowGwtlkt(gwt, pname="lak", flow_package_name="lak", packagedata=[(0, 0.0)],
                            observations={"lkt.csv": [("c", "concentration", (0,)), ("m", "from-mvr", (0,))]})
    if coupling == "exchange":
        flopy.mf6.ModflowGwtmvt(gwt)
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    elif coupling == "exchange_nomvt":
        raise NotImplementedError
    else:
        pdl = [("GWFHEAD", "../f.hds"), ("GWFBUDGET", "../f.cbc"), ("lak", "../f.lak.bud")]
        if coupling == "fmi":
            pdl.append(("GWFMOVER", "../f.mvr.bud"))
            flopy.mf6.ModflowGwtmvt(gwt)
        flopy.mf6.ModflowGwtfmi(gwt, packagedata=pdl)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("concentration", "last")],
                           printrecord=[("budget", "last")])
    simt.write_simulation(silent=True)
    run_mf6(wst)
    rec = np.genfromtxt(wst / "lkt.csv", delimiter=",", names=True)
    fb = budget_lines(ws / "f.lst", "VOLUME", ["DRN", "DRN-TO-MVR"])
    tb = budget_lines(wst / "t.lst", "MASS", ["DRN", "DRN-TO-MVR"])
    warn = [ln for ln in (wst / "mfsim.lst").read_text().splitlines() if "warning" in ln.lower()]
    clean_binaries(ws)
    return dict(lake_conc_end=float(rec["C"][-1]), from_mvr_mass_rate_end=float(rec["M"][-1]), flow_budget=fb,
                mass_budget=tb, warnings=warn)


def e2_no_mvt_in_one_simulation():
    """The coupled simulation without the MVT package: MF6 stops with an error."""
    ws = scratch(TID, "ev_e2_nomvt")
    sim = flopy.mf6.MFSimulation(sim_name="e2", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    ims(sim, "f", ["f"])
    dis = dict(nlay=1, nrow=1, ncol=3, delr=10.0, delc=10.0, top=[[[10.0, 10.0, 8.0]]], botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=5.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.3, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=9.0)
    flopy.mf6.ModflowGwfghb(gwf, pname="ghb", stress_period_data=[[(0, 0, 0), 9.8, 5.0]])
    flopy.mf6.ModflowGwfdrn(gwf, pname="drn", mover=True, stress_period_data=[[(0, 0, 1), 9.0, 4.0]])
    flopy.mf6.ModflowGwflak(gwf, pname="lak", nlakes=1, mover=True, packagedata=[[0, 9.0, 1]],
                            connectiondata=[[0, 0, (0, 0, 2), "vertical", 0.002, 0.0, 0.0, 0.0, 0.0]])
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=2, packages=[("drn",), ("lak",)],
                            perioddata={0: [["drn", 0, "lak", 0, "factor", 0.75]]})
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    ims(sim, "t", ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=50.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtlkt(gwt, pname="lak", flow_package_name="lak", packagedata=[(0, 0.0)])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    try:
        run_mf6(ws)
        return "ran"
    except RuntimeError as e:
        m = re.search(r"GWF water mover is active.*?package\.", str(e).replace("\n", " "))
        return "MF6 stops: " + (re.sub(r"\s+", " ", m.group(0)) if m else str(e)[-200:])


# ------------------------------------------------------------------------------------------------ E4
def e4():
    """One UZF cell, rain of 4 mm/d on a soil that takes 2 mm/d: half of the water is rejected."""
    ws = scratch(TID, "ev_e4")
    sim = flopy.mf6.MFSimulation(sim_name="e4", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 100, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    ims(sim, "f", ["f"], tol=1e-8)
    dis = dict(nlay=1, nrow=1, ncol=2, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=5.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.25, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=4.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 1), 4.0]])
    flopy.mf6.ModflowGwfuzf(gwf, pname="uzf", nuzfcells=1, ntrailwaves=15, nwavesets=100,
                            packagedata=[[0, (0, 0, 0), 1, -1, 0.1, 0.002, 0.05, 0.30, 0.10, 3.5]],
                            perioddata={0: [[0, 0.004, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]})
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    ims(sim, "t", ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=50.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtuzt(gwt, pname="uzf", flow_package_name="uzf", packagedata=[(0, 50.0)],
                            uztperioddata={0: [(0, "INFILTRATION", 10.0)]}, print_flows=True)
    flopy.mf6.ModflowGwtoc(gwt, printrecord=[("budget", "last")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    run_mf6(ws)
    r = budget_lines(ws / "t.lst", "UZF", ["INFILTRATION", "REJ-INF", "GWF", "STORAGE"])
    clean_binaries(ws)
    return r


# ------------------------------------------------------------------------------------------------ E5
def e5(mode):
    """Two UZF cells. "gwet": a closed box that loses water only as UZF groundwater ET. "gwseep": solute-free water
    enters through a GHB and the same amount leaves as UZF seepage to the land surface. What happens to the solute?"""
    ws = scratch(TID, "ev_e5_" + mode)
    sim = flopy.mf6.MFSimulation(sim_name="e5", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 100, 1.0)], time_units="days")
    gwet = mode == "gwet"
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True, newtonoptions=None if gwet else "newton under_relaxation")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=1e-6,
                              outer_maximum=1000, inner_maximum=200, linear_acceleration="bicgstab",
                              under_relaxation=None if gwet else "dbd", under_relaxation_theta=0.7 if not gwet else None,
                              under_relaxation_kappa=0.1 if not gwet else None, under_relaxation_gamma=0.2 if not gwet else None)
    sim.register_ims_package(i1, ["f"])
    dis = dict(nlay=1, nrow=1, ncol=2, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=5.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.25, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=9.0 if gwet else 9.9)
    if not gwet:
        flopy.mf6.ModflowGwfghb(gwf, pname="ghb", stress_period_data=[[(0, 0, 0), 10.5, 2.0]])
    flopy.mf6.ModflowGwfuzf(gwf, pname="uzf", nuzfcells=2, ntrailwaves=15, nwavesets=100,
                            simulate_et=gwet or None, linear_gwet=gwet or None, simulate_gwseep=(not gwet) or None,
                            packagedata=[[i, (0, 0, i), 1, -1, 0.5, 0.5, 0.05, 0.30, 0.06, 3.5] for i in range(2)],
                            # extinction water content = THTS: no ET from the unsaturated zone, only from groundwater
                            perioddata={0: [[i, 0.0, 0.004 if gwet else 0.0, 3.0, 0.30, 0.0, 0.0, 0.0] for i in range(2)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", saverecord=[("head", "last")], printrecord=[("budget", "last")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    i2 = flopy.mf6.ModflowIms(sim, filename="t.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-4,
                              outer_maximum=200, inner_maximum=200, linear_acceleration="bicgstab")
    sim.register_ims_package(i2, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt)                      # the GHB inflow has concentration 0
    flopy.mf6.ModflowGwtuzt(gwt, pname="uzf", flow_package_name="uzf", packagedata=[(i, 100.0) for i in range(2)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("concentration", "last")],
                           printrecord=[("budget", "last")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "f.hds").get_data()[0, 0, :]
    c = flopy.utils.HeadFile(ws / "t.ucn", text="CONCENTRATION").get_data()[0, 0, :]
    term = "UZF-GWET" if gwet else "UZF-GWD"
    fb = budget_lines(ws / "f.lst", "VOLUME", [term] + ([] if gwet else ["GHB"]))
    txt = (ws / "t.lst").read_text()
    m = list(re.finditer(r"MASS BUDGET FOR ENTIRE MODEL.*?PERCENT DISCREPANCY", txt, re.S))[-1].group(0)
    entries = sorted(set(re.findall(r"\s([A-Z][A-Z\-]+) =", m[m.index("OUT:"):])) - {"TOTAL", "OUT"})
    clean_binaries(ws)
    return [round(float(x), 4) for x in h], [round(float(x), 4) for x in c], fb, entries


if __name__ == "__main__":
    say("MF6 6.8.1 evidence models for XSS16")
    say("\nE1  closed box, initial concentration 100, head falls from 8 m by ET only")
    for mode in ("none", "aux", "spc", "auxmixed", "spc_mixed"):
        h, c = e1(mode)
        say(f"    EVT in SSM: {mode:10s} head {h:.4f} m   concentration {c:.4f}   (mass conserved would give {100 * 8 / h:.4f})")
    say("\nE2  drain with 75 % of its water moved to a lake: cumulative budget entries (IN, OUT)")
    a = e23("exchange")
    say("    flow budget     :", a["flow_budget"])
    say("    transport budget:", a["mass_budget"])
    say("    coupled simulation without MVT ->", e2_no_mvt_in_one_simulation())
    say("\nE3  lake concentration at the end (lake starts at 0; all its solute comes with the moved water)")
    say(f"    one simulation (exchange + MVT)            : {a['lake_conc_end']:.4f}   mass rate from mover {a['from_mvr_mass_rate_end']:.4f}")
    b = e23("fmi")
    say(f"    separate run, FMI with GWFMOVER + MVT      : {b['lake_conc_end']:.4f}   mass rate from mover {b['from_mvr_mass_rate_end']:.4f}")
    c = e23("fmi_nomover")
    say(f"    separate run, FMI without GWFMOVER and MVT : {c['lake_conc_end']:.4f}   mass rate from mover {c['from_mvr_mass_rate_end']:.4f}"
        f"   (normal termination; warnings in mfsim.lst: {c['warnings'] or 'none'})")
    say("\nE4  UZT with rejected infiltration (infiltration 10 mg/L on soil water of 50 mg/L): cumulative UZT budget (IN, OUT)")
    say("   ", e4())
    say("\nE5  UZF groundwater ET (closed box) and UZF seepage to the surface (solute-free inflow); initial concentration 100")
    for mode in ("gwet", "gwseep"):
        h, c, fb, entries = e5(mode)
        say(f"    {mode:7s}: heads {h} m, cumulative water budget (IN, OUT) {fb}, cell concentrations {c}; "
            f"entries of the transport budget: {entries}")
    (Path(__file__).resolve().parent / "RESULTS.txt").write_text("\n".join(OUT) + "\n")
