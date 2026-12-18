"""Tests of skills_v2/tools/physics.py on small flopy models (MF6 6.8.1, flopy 3.11): a correct model passes, every
kind of violation is flagged by the check meant for it.

    python skills_v2/tools/test_physics.py [-k NAME] [--keep]       (script: prints PASS / FAIL per case)
    python -m pytest skills_v2/tools/test_physics.py

The models are written to a temporary folder (removed unless --keep). Some violations cannot come out of a
converged MF6 run (a head outside the boundary range, a plume moving up-gradient, a head rising at a pumping
well); they are made the way they happen in practice: the input files were changed after the run (stale output),
or the transport output is judged against another flow model's heads.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import physics as PH  # noqa: E402

try:
    import flopy
except ImportError:  # pragma: no cover
    flopy = None


def mf6_exe() -> str:
    import converge as C
    return C.find_exe(None)


_TMP: list[Path] = []
KEEP = False


def tmpdir(name: str) -> Path:
    d = Path(tempfile.mkdtemp(prefix=f"phys_{name}_"))
    _TMP.append(d)
    return d


def run(ws: Path):
    r = subprocess.run([mf6_exe()], cwd=str(ws), capture_output=True, text=True)
    lst = (ws / "mfsim.lst").read_text(errors="replace")
    assert "Normal termination" in lst, f"MF6 failed in {ws}:\n{lst[-2000:]}"


# ------------------------------------------------------------------------------------------------ model builders
NR, NC, D = 10, 30, 10.0


def build_flow_transport(ws: Path, k=10.0, rch=1e-4, scheme="TVD", wel_q=-50.0, alh=10.0, ath=1.0, por=0.3,
                         chd=(10.0, 5.0), cw=1.0, ce=0.0, decay=None, transport=True, sy=0.2, ss=1e-5,
                         rch_conc=0.0, run_it=True):
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="DAYS", perioddata=[(1.0, 1, 1.0), (200.0, 20, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NR, ncol=NC, delr=D, delc=D, top=20.0, botm=0.0,
                            length_units="METERS")
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=chd[0])
    flopy.mf6.ModflowGwfsto(gwf, ss=ss, sy=sy, iconvert=0, steady_state={0: True}, transient={1: True})
    cells = [[(0, i, 0), chd[0], cw] for i in range(NR)] + [[(0, i, NC - 1), chd[1], ce] for i in range(NR)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=cells, auxiliary=["CONCENTRATION"], pname="CHD-1")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch, auxiliary=["CONCENTRATION"], aux={0: [rch_conc]}, pname="RCH-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[(0, 5, 15), wel_q]]}, pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    if transport:
        gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
        imt = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                   outer_dvclose=1e-8, inner_dvclose=1e-9, filename="gwt.ims")
        sim.register_ims_package(imt, ["gwt"])
        flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=NR, ncol=NC, delr=D, delc=D, top=20.0, botm=0.0)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        kw = {}
        if decay is not None:
            kw = dict(first_order_decay=True, decay=decay)
        flopy.mf6.ModflowGwtmst(gwt, porosity=por, **kw)
        flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
        flopy.mf6.ModflowGwtdsp(gwt, alh=alh, ath1=ath)
        flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION"), ("RCH-1", "AUX", "CONCENTRATION")])
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    if run_it:
        run(ws)
    return sim


def build_gwe(ws: Path, ktw=0.58 * 86400, kts=2.5 * 86400, cps=840.0, rhos=2650.0):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, time_units="DAYS", perioddata=[(100.0, 10, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=40, delr=5.0, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 10.0, 30.0], [(0, 0, 39), 9.0, 10.0]],
                            auxiliary=["TEMPERATURE"], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    ime = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(ime, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=1, ncol=40, delr=5.0, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGweic(gwe, strt=10.0)
    flopy.mf6.ModflowGweest(gwe, porosity=0.3, heat_capacity_solid=cps, density_solid=rhos)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=1.0, ath1=0.1, ktw=ktw, kts=kts)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD-1", "AUX", "TEMPERATURE")])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc",
                           saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    run(ws)


def lines_of(ws: Path, only=PH.GROUPS, answer=False) -> list[str]:
    lines, _, _ = PH.check_sim(ws, only, ws_answer=ws if answer else None)
    return lines


def has(lines, tag, check, text=None) -> bool:
    return any(l.startswith(f"[{tag}] {check}") and (text is None or text in l) for l in lines)


def no_flags(lines) -> bool:
    return not any(l.startswith(("[WARN]", "[FAIL]")) for l in lines)


def _replace(path: Path, old: str, new: str):
    s = path.read_text()
    assert old in s, f"{old!r} not in {path.name}"
    path.write_text(s.replace(old, new))


# ------------------------------------------------------------------------------------------------ cases
def test_correct_model_passes():
    ws = tmpdir("ok")
    build_flow_transport(ws)
    L = lines_of(ws)
    assert no_flags(L), "\n".join(l for l in L if not l.startswith("[INFO]"))
    assert has(L, "INFO", "conc-bounds") and has(L, "INFO", "plume-direction") and has(L, "INFO", "drawdown")
    assert has(L, "INFO", "balance-applied") and has(L, "INFO", "range-k")


def test_correct_gwe_passes():
    ws = tmpdir("gwe_ok")
    build_gwe(ws)
    L = lines_of(ws)
    assert no_flags(L), "\n".join(l for l in L if not l.startswith("[INFO]"))
    assert has(L, "INFO", "range-thermal") and has(L, "INFO", "temp-bounds")


def test_thermal_conductivity_in_watts():
    ws = tmpdir("gwe_w")
    build_gwe(ws, ktw=0.58, kts=2.5)                  # W/m/K entered in a model in days
    L = lines_of(ws, ("range",))
    assert has(L, "FAIL", "range-thermal", "water thermal diffusivity"), L
    assert has(L, "FAIL", "range-thermal", "grain thermal diffusivity"), L


def test_heat_capacity_ratio():
    ws = tmpdir("gwe_cp")
    build_gwe(ws, cps=0.84)                           # kJ/kg/C next to the default cpw in J/kg/C
    L = lines_of(ws, ("range",))
    assert has(L, "FAIL", "range-thermal", "heat capacity ratio"), L


def test_k_out_of_range():
    ws = tmpdir("k")
    build_flow_transport(ws, k=1.0e6, transport=False)
    L = lines_of(ws, ("range",))
    assert has(L, "WARN", "range-k"), L
    ws2 = tmpdir("k2")
    build_flow_transport(ws2, k=1.0e-15, transport=False, run_it=False)      # input only: no run needed
    assert has(lines_of(ws2, ("range",)), "FAIL", "range-k")


def test_recharge_per_year_as_per_day():
    ws = tmpdir("rch")
    build_flow_transport(ws, rch=0.3, transport=False)        # 0.3 m/yr entered as m/d
    L = lines_of(ws, ("range",))
    assert has(L, "WARN", "range-recharge"), L
    ws2 = tmpdir("rch2")
    build_flow_transport(ws2, rch=300.0 / 1000 * 30, k=1000.0, transport=False)   # 9 m/d
    assert has(lines_of(ws2, ("range",)), "FAIL", "range-recharge")


def test_storage_and_porosity_ranges():
    ws = tmpdir("sto")
    build_flow_transport(ws, ss=0.5, por=0.9, sy=0.2, run_it=False)
    L = lines_of(ws, ("range",))
    assert has(L, "WARN", "range-ss"), L                     # 0.5 1/m: 25 x above plastic clay (2e-2)
    assert has(L, "WARN", "range-porosity"), L
    ws2 = tmpdir("sto2")
    build_flow_transport(ws2, ss=5.0, run_it=False)          # 250 x above: FAIL
    assert has(lines_of(ws2, ("range",)), "FAIL", "range-ss")


def test_dispersivity_swapped_and_decay():
    ws = tmpdir("dsp")
    build_flow_transport(ws, alh=1.0, ath=10.0, decay=100.0)   # half-life 10 min
    L = lines_of(ws, ("range",))
    assert has(L, "WARN", "range-disp", "transverse"), L
    assert has(L, "WARN", "range-decay"), L


def test_central_scheme_overshoot():
    ws = tmpdir("central")
    build_flow_transport(ws, scheme="CENTRAL", alh=0.01, ath=0.001, k=50.0)
    L = lines_of(ws, ("direction",))
    assert has(L, "WARN", "conc-bounds") or has(L, "FAIL", "conc-bounds"), L


def test_stale_boundary_values():
    """Input changed after the run: the heads and concentrations no longer fit the boundaries."""
    ws = tmpdir("stale")
    build_flow_transport(ws, rch=0.0, wel_q=0.0)
    chd = ws / "gwf.chd"
    s = chd.read_text().replace("1.00000000E+01", "8.00000000E+00")       # west head 10 -> 8, after the run
    s = s.replace(" 1.00000000E+00", " 5.00000000E-01")                   # west C 1 -> 0.5
    chd.write_text(s)
    _replace(ws / "gwf.ic", "10.0", "8.0")
    L = lines_of(ws, ("direction",))
    assert has(L, "FAIL", "head-bounds"), L
    assert has(L, "FAIL", "conc-bounds") or has(L, "WARN", "conc-bounds"), L


def test_plume_against_other_heads():
    """Transport output judged with the head file of a reversed flow field (the wrong flow model)."""
    ws = tmpdir("plume")
    build_flow_transport(ws, rch=0.0, wel_q=0.0)
    ws2 = tmpdir("plume_rev")
    build_flow_transport(ws2, rch=0.0, wel_q=0.0, chd=(5.0, 10.0), transport=False)
    shutil.copyfile(ws2 / "gwf.hds", ws / "gwf.hds")
    L = lines_of(ws, ("direction",))
    assert has(L, "WARN", "plume-direction"), L


def test_head_rose_at_pumping_well():
    ws = tmpdir("dd")
    build_flow_transport(ws, wel_q=+80.0, transport=False)               # injection in the run ...
    _replace(ws / "gwf.wel", "8.00000000E+01", "-8.00000000E+01")         # ... the file now says extraction
    (ws / "answer.json").write_text(json.dumps({"drawdown_well_m": -0.42}))
    L = lines_of(ws, ("direction",), answer=True)
    assert has(L, "WARN", "drawdown", "ROSE"), L
    assert has(L, "WARN", "drawdown", "negative"), L


def test_recharge_lost_in_dry_cells():
    """Two layers, layer 1 convertible and above the water table: its recharge and its well act on dry cells."""
    ws = tmpdir("dry")
    sim = flopy.mf6.MFSimulation(sim_name="d", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=20, delr=10.0, delc=10.0, top=20.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=[1, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(1, 0, 0), 5.0], [(1, 0, 19), 4.0]])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 10), -5.0]], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    L = lines_of(ws, ("balance",))
    assert has(L, "WARN", "balance-applied", "WEL-1"), L


def _libmf6() -> Path | None:
    for c in (Path(sys.executable).parent / "libmf6.so", HERE.parents[1] / ".bin" / "_mf6_6_8_1" / "libmf6.so"):
        if c.is_file():
            return c
    return None


def _run_api(ws: Path, q_period2: float):
    """Run ws through the MF6 API (modflowapi), setting the WEL-1 rate of every step of period 2 to q_period2 (a
    rule applied at run time, as api-builder does): the input file keeps its own rate."""
    from modflowapi import ModflowApi
    api = ModflowApi(str(_libmf6()), working_directory=str(ws))
    api.initialize()
    try:
        q = api.get_value_ptr(api.get_var_address("Q", "GWF", "WEL-1"))
        while api.get_current_time() < api.get_end_time():
            dt = api.get_time_step()
            api.prepare_time_step(dt)
            if int(api.get_value(api.get_var_address("KPER", "TDIS"))[0]) == 2:
                q[:] = q_period2
            api.do_time_step()
            api.finalize_time_step()
    finally:
        api.finalize()


def test_rates_set_at_run_time_api():
    """v2.6.1 (pilot HSP03): a rule run through the MF6 API shuts the well off at run time; the budget shows less
    than the input's rate. libmf6 wrote mfsim.stdout with this run's mfsim.lst: balance-applied is an INFO line."""
    if _libmf6() is None:
        return
    try:
        import modflowapi  # noqa: F401
    except ImportError:
        return
    ws = tmpdir("api")
    build_flow_transport(ws, transport=False, run_it=False)
    _run_api(ws, -10.0)                                    # 10 of the 50 m3/d of the input
    assert (ws / "mfsim.stdout").is_file()
    L = lines_of(ws, ("balance",))
    assert has(L, "INFO", "balance-applied", "driven through the MF6 API") and not has(L, "WARN", "balance-applied"), L
    run(ws)                                               # rerun with mf6: the rule is gone, the full rate applies
    import os
    st = (ws / "mfsim.stdout").stat()
    os.utime(ws / "mfsim.stdout", (st.st_atime, st.st_mtime - 3600))   # an older API run (as after a later mf6 run)
    L = lines_of(ws, ("balance",))
    assert has(L, "INFO", "balance-applied", "applied / specified") and not has(L, "WARN", "balance-applied"), L


def test_dry_cells_lost_also_after_an_old_api_run():
    """v2.6.1: a real dry-cell loss stays a WARN: the model's last run was mf6 (an mfsim.stdout left from an earlier
    API run is older than its mfsim.lst)."""
    import os
    ws = tmpdir("dry_api")
    sim = flopy.mf6.MFSimulation(sim_name="d", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=20, delr=10.0, delc=10.0, top=20.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=[1, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(1, 0, 0), 5.0], [(1, 0, 19), 4.0]])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 10), -5.0]], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    (ws / "mfsim.stdout").write_text("MODFLOW 6 (an earlier run through the API)\n")
    t = (ws / "mfsim.lst").stat().st_mtime
    os.utime(ws / "mfsim.stdout", (t - 3600, t - 3600))
    L = lines_of(ws, ("balance",))
    assert has(L, "WARN", "balance-applied", "WEL-1"), L


def test_package_budget_not_closing():
    """A package budget table whose IN - OUT is 20 % of its inflow (appended to the listing)."""
    ws = tmpdir("pkgbal")
    build_flow_transport(ws, transport=False)
    tab = ("\n  SFR-1 BUDGET FOR ENTIRE MODEL AT END OF TIME STEP    1, STRESS PERIOD   2\n"
           "  ---------------------------------------------------------------------------\n\n"
           "     CUMULATIVE SFR-1      L**3       RATES FOR THIS TIME STEP      L**3/T\n"
           "     ------------------                 ------------------------\n\n"
           "           IN:                                      IN:\n           ---                                      ---\n"
           "          EXT-INFLOW =         100.0000            EXT-INFLOW =         100.0000\n\n"
           "            TOTAL IN =         100.0000              TOTAL IN =         100.0000\n\n"
           "          OUT:                                     OUT:\n          ----                                     ----\n"
           "         EXT-OUTFLOW =          80.0000           EXT-OUTFLOW =          80.0000\n\n"
           "           TOTAL OUT =          80.0000             TOTAL OUT =          80.0000\n\n"
           "            IN - OUT =          20.0000              IN - OUT =          20.0000\n\n"
           " PERCENT DISCREPANCY =          22.22     PERCENT DISCREPANCY =          22.22\n")
    with open(ws / "gwf.lst", "a") as f:
        f.write(tab)
    L = lines_of(ws, ("balance",))
    assert has(L, "FAIL", "balance-pkg", "SFR-1"), L


def test_buy_reference_concentration():
    """BUY CRHOREF typed as 1000 (the reference density) instead of 0: densities around 300 kg/m3."""
    ws = tmpdir("buy")
    build_flow_transport(ws, cw=35.0, ce=0.0, run_it=False)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), verbosity_level=0)
    gwf = sim.get_model("gwf")
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, 0.7, 1000.0, "gwt", "CONCENTRATION")])
    sim.write_simulation(silent=True)
    run(ws)
    L = lines_of(ws, ("range",))
    assert has(L, "FAIL", "range-density", "CRHOREF"), L


def test_sfr_manning_without_time_conversion():
    ws = tmpdir("sfr")
    sim = flopy.mf6.MFSimulation(sim_name="s", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=100.0, delc=100.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, 9), 7.0]])
    pd = [(i, (0, 0, i), 100.0, 5.0, 0.001, 9.0 - 0.1 * i, 0.5, 0.1, 0.035, 1 if i in (0, 9) else 2, 1.0, 0)
          for i in range(10)]
    cd = [[0, -1]] + [[i, i - 1, -(i + 1)] for i in range(1, 9)] + [[9, 8]]
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=10, packagedata=pd, connectiondata=cd, perioddata={0: [(0, "INFLOW", 1000.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    L = lines_of(ws, ("range",))
    assert has(L, "FAIL", "range-manning"), L
    _replace(ws / "gwf.sfr", "BEGIN options", "BEGIN options\n  TIME_CONVERSION 86400.0")
    run(ws)
    L = lines_of(ws, ("range",))
    assert has(L, "INFO", "range-manning") and not has(L, "FAIL", "range-manning"), L


def test_maw_skin_larger_than_cell():
    ws = tmpdir("maw")
    sim = flopy.mf6.MFSimulation(sim_name="m", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=11, ncol=11, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 8.0] for i in range(11)])
    flopy.mf6.ModflowGwfmaw(gwf, packagedata=[(0, 0.15, 0.0, 8.0, "MEAN", 1)],
                            connectiondata=[(0, 0, (0, 5, 5), 10.0, 0.0, 5.0, 5.0)],
                            perioddata={0: [(0, "RATE", -50.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    L = lines_of(ws, ("range",))
    assert has(L, "WARN", "range-well", "skin radius"), L


def test_head_bounds_skipped_for_api_run():
    """v2.7.1: the WEL input holds rate 0 and the MF6 API pumps 200 m3/d at run time, so heads fall below both CHD
    heads. The sinks are not in the input files: head-bounds is skipped (v2.7 gave a false FAIL, pilot HSP03)."""
    from modflowapi import ModflowApi
    ws = tmpdir("api_hb")
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE")
    g = flopy.mf6.ModflowGwf(sim, modelname="g", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nrow=1, ncol=21, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, k=5.0, icelltype=0)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    flopy.mf6.ModflowGwfsto(g, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 10.0], [(0, 0, 20), 10.0]])
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, 0, 10), 0.0]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="g.hds", budget_filerecord="g.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    lib = next((p for p in (Path(mf6_exe()).parent / "libmf6.so", Path(sys.executable).parent / "libmf6.so")
                if p.is_file()), None)
    if lib is None:                       # no MF6 shared library installed: nothing to test here
        print("test_head_bounds_skipped_for_api_run: libmf6.so not found, skipped")
        return
    mf6 = ModflowApi(str(lib), working_directory=str(ws))
    mf6.initialize()
    addr = mf6.get_var_address("Q", "G", "WEL_0")
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step())
        mf6.get_value_ptr(addr)[:] = -200.0
        mf6.do_time_step()
        mf6.finalize_time_step()
    mf6.finalize()
    assert PH.api_run(ws), "the run should be recognised as driven through the MF6 API"
    out = PH.check_ws(ws)
    lines = [l for s in out["sims"] for l in s["lines"] if "head-bounds" in l]
    meas = [m for s in out["sims"] for m in (s.get("measures") or []) if m.get("check") == "head-bounds"]
    assert not lines, lines
    assert meas and all("API" in str(m.get("skipped", "")) for m in meas), meas


def test_budget_header_from_period_1000():
    """MF6 writes 'STRESS PERIOD1000' with no space from period 1000 on: the listing readers of physics.py and
    mf6_read.py must still find those budget tables (they stopped at period 999 before v2.6.2)."""
    import mf6_read
    for line, kper in (("  VOLUME BUDGET FOR ENTIRE MODEL AT END OF TIME STEP    1, STRESS PERIOD 999", 999),
                       ("  VOLUME BUDGET FOR ENTIRE MODEL AT END OF TIME STEP    1, STRESS PERIOD1002", 1002),
                       ("  MASS BUDGET FOR ENTIRE MODEL AT END OF TIME STEP   12, STRESS PERIOD7300", 7300)):
        for rx in (PH._HDR, mf6_read._HDR):
            m = rx.match(line)
            assert m and int(m.group(3)) == kper, (rx.pattern, line)


def test_two_flow_models_joined_by_exchange():
    """Two GWF models, each with one boundary head, joined by a GWF-GWF exchange: judged together, no flag."""
    ws = tmpdir("gwfgwf")
    sim = flopy.mf6.MFSimulation(sim_name="x", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE")
    for name, h, col in (("west", 10.0, 0), ("east", 5.0, 9)):
        g = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
        flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=10, delr=10.0, delc=10.0, top=20.0, botm=0.0)
        flopy.mf6.ModflowGwfnpf(g, k=5.0)
        flopy.mf6.ModflowGwfic(g, strt=7.5)
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, col), h]])
        flopy.mf6.ModflowGwfoc(g, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                               saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.register_ims_package(ims, ["west", "east"])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="west", exgmnameb="east", nexg=1,
                            exchangedata=[((0, 0, 9), (0, 0, 0), 1, 5.0, 5.0, 10.0)])
    sim.write_simulation(silent=True)
    run(ws)
    L = lines_of(ws, ("direction",))
    assert has(L, "INFO", "head-bounds", "5..10") and no_flags(L), L


CASES = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]


def main(argv=None) -> int:
    global KEEP
    args = list(sys.argv[1:] if argv is None else argv)
    KEEP = "--keep" in args
    sel = args[args.index("-k") + 1] if "-k" in args else None
    if flopy is None:
        print("[SKIP] flopy not importable")
        return 0
    bad = 0
    for f in CASES:
        if sel and sel not in f.__name__:
            continue
        try:
            f()
            print(f"PASS {f.__name__}")
        except AssertionError as e:
            bad += 1
            print(f"FAIL {f.__name__}: {str(e)[:1500]}")
        except Exception as e:  # noqa: BLE001
            bad += 1
            print(f"ERROR {f.__name__}: {type(e).__name__}: {e}")
    if not KEEP:
        for d in _TMP:
            shutil.rmtree(d, ignore_errors=True)
    print(f"test_physics: {len(CASES) if not sel else 'selected'} cases, {bad} failed")
    return 1 if bad else 0


def teardown_module(module):  # pytest
    for d in _TMP:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
