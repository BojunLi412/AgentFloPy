"""Tests of skills_v2/tools/placement.py on small flopy models (MF6 6.8.1, flopy 3.11): a correct model passes, each
kind of misplacement is flagged by the check meant for it.

    python skills_v2/tools/test_placement.py [-k NAME] [--keep]      (script: prints PASS / FAIL per case)
    python -m pytest skills_v2/tools/test_placement.py
"""
from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import placement as PL  # noqa: E402

try:
    import flopy
except ImportError:  # pragma: no cover
    flopy = None

_TMP: list[Path] = []


def mf6_exe() -> str:
    import converge as C
    return C.find_exe(None)


def tmpdir(name: str) -> Path:
    d = Path(tempfile.mkdtemp(prefix=f"plac_{name}_"))
    _TMP.append(d)
    return d


def run(ws: Path):
    subprocess.run([mf6_exe()], cwd=str(ws), capture_output=True, text=True)
    lst = (ws / "mfsim.lst").read_text(errors="replace")
    assert "Normal termination" in lst, f"MF6 failed in {ws}:\n{lst[-2000:]}"


def lines(ws: Path, rerun=True) -> list[str]:
    r = PL.check_ws(ws, sims=[ws], rerun=rerun)
    return [l for s in r["sims"] for l in s["lines"]]


def has(L, tag, check, text=None) -> bool:
    return any(l.startswith(f"[{tag}] {check}") and (text is None or text in l) for l in L)


def no_flags(L) -> bool:
    return not any(l.startswith(("[WARN]", "[FAIL]")) for l in L)


def _oc(m, kind="gwf"):
    if kind == "gwf":
        flopy.mf6.ModflowGwfoc(m, head_filerecord=f"{m.name}.hds", budget_filerecord=f"{m.name}.cbc",
                               saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    else:
        flopy.mf6.ModflowGwtoc(m, concentration_filerecord=f"{m.name}.ucn", budget_filerecord=f"{m.name}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])


def _sim(ws, nper=1, perlen=500.0, nstp=10):
    sim = flopy.mf6.MFSimulation(sim_name="p", sim_ws=str(ws), exe_name=mf6_exe())
    flopy.mf6.ModflowTdis(sim, nper=nper, time_units="DAYS", perioddata=[(perlen, nstp, 1.0)] * nper)
    return sim


def _gwt(sim, name, sources, nr, nc, cnc=None):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=name, save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB", filename=f"{name}.ims")
    sim.register_ims_package(ims, [name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5)
    if sources:
        flopy.mf6.ModflowGwtssm(gwt, sources=sources)
    if cnc:
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cnc)
    _oc(gwt, "gwt")
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=name, filename=f"{name}.gwfgwt")
    return gwt


def build_wellfield(ws: Path, q=-20.0, cw=3.0, ce=0.0, cnc_west=False, wel_in_chd=False):
    """West CHD 42 m (C cw), east CHD 39 m (C ce), a well near the east boundary."""
    nr, nc = 10, 30
    sim = _sim(ws)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=40.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 42.0, cw] for i in range(nr)],
                            auxiliary=["CONCENTRATION"], pname="CHD-W", filename="gwf.chdw")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, nc - 1), 39.0, ce] for i in range(nr)],
                            auxiliary=["CONCENTRATION"], pname="CHD-E", filename="gwf.chde")
    wcell = (0, 5, nc - 1) if wel_in_chd else (0, 5, nc - 3)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[wcell, q, 0.0]], auxiliary=["CONCENTRATION"], pname="WEL-1")
    _oc(gwf)
    src = [("CHD-E", "AUX", "CONCENTRATION"), ("WEL-1", "AUX", "CONCENTRATION")]
    cnc = None
    if cnc_west:
        cnc = [[(0, i, 0), cw] for i in range(nr)]
    else:
        src.append(("CHD-W", "AUX", "CONCENTRATION"))
    _gwt(sim, "gwt", src, nr, nc, cnc=cnc)
    sim.write_simulation(silent=True)
    run(ws)


def test_correct_wellfield_passes():
    ws = tmpdir("ok")
    build_wellfield(ws)
    L = lines(ws)
    assert no_flags(L), "\n".join(L)
    assert has(L, "INFO", "inflow", "CHD-W"), L


def test_east_boundary_inflow_under_pumping_same_value():
    ws = tmpdir("htr07")
    build_wellfield(ws, q=-600.0, cw=3.0, ce=3.0)
    L = lines(ws)
    assert has(L, "WARN", "inflow", "only under pumping"), "\n".join(L)


def test_east_boundary_inflow_under_pumping_own_value():
    ws = tmpdir("htr07ok")
    build_wellfield(ws, q=-600.0, cw=3.0, ce=0.0)
    L = lines(ws)
    assert has(L, "INFO", "inflow", "only under pumping") and no_flags(L), "\n".join(L)


def test_first_type_at_inflow_cells():
    ws = tmpdir("cnc")
    build_wellfield(ws, cnc_west=True)
    L = lines(ws, rerun=False)
    assert has(L, "WARN", "inflow", "FIXED by CNC"), "\n".join(L)


def test_well_in_chd_cell():
    ws = tmpdir("welchd")
    build_wellfield(ws, wel_in_chd=True)
    L = lines(ws, rerun=False)
    assert has(L, "WARN", "cells", "also CHD"), "\n".join(L)


def build_sfr(ws: Path, reverse=False):
    sim = _sim(ws, perlen=1.0, nstp=1)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=100.0, delc=100.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, 9), 7.0]])
    pd = [(i, (0, 0, i), 100.0, 5.0, 0.001, 9.0 - 0.1 * i, 0.5, 0.1, 0.035, 1 if i in (0, 9) else 2, 1.0, 0)
          for i in range(10)]
    cd = [[0, -1]] + [[i, i - 1, -(i + 1)] for i in range(1, 9)] + [[9, 8]]
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=10, packagedata=pd, connectiondata=cd, time_conversion=86400.0,
                            stage_filerecord="gwf.sfr.stg", perioddata={0: [(0, "INFLOW", 1000.0)]})
    _oc(gwf)
    sim.write_simulation(silent=True)
    if reverse:                    # swap every sign in CONNECTIONDATA: upstream <-> downstream (the haiku slip)
        f = ws / "gwf.sfr"
        out, blk = [], False
        for l in f.read_text().splitlines():
            t = l.split()
            if t and t[0].upper() == "BEGIN":
                blk = t[1].upper() == "CONNECTIONDATA"
            elif t and t[0].upper() == "END":
                blk = False
            elif blk and t:
                l = "  " + " ".join([t[0]] + [str(-int(x)) for x in t[1:]])
            out.append(l)
        f.write_text("\n".join(out) + "\n")
    run(ws)


def test_sfr_downhill_passes():
    ws = tmpdir("sfr")
    build_sfr(ws)
    L = lines(ws)
    assert no_flags(L) and has(L, "INFO", "sfr-direction", "downhill"), "\n".join(L)


def test_sfr_reversed_connections():
    ws = tmpdir("sfrrev")
    build_sfr(ws, reverse=True)
    L = lines(ws)
    assert has(L, "FAIL", "sfr-direction", "reversed"), "\n".join(L)


def build_lake(ws: Path, too_deep=False):
    """3 layers; the lake fills the inactive centre 3 x 3 cells of layer 1."""
    nr = nc = 9
    sim = _sim(ws, perlen=1.0, nstp=1)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE")
    idm = [[[1] * nc for _ in range(nr)] for _ in range(3)]
    lake = [(i, j) for i in range(3, 6) for j in range(3, 6)]
    for i, j in lake:
        idm[0][i][j] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=10.0,
                            botm=[5.0, 0.0, -5.0], idomain=idm)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, i, 0), 8.0] for k in range(3) for i in range(nr)])
    conn = []
    for i, j in lake:
        conn.append((0, len(conn), (1, i, j), "VERTICAL", 0.1, 0.0, 0.0, 0.0, 0.0))
    ring = [(i, j) for i in range(2, 7) for j in range(2, 7) if (i, j) not in lake and (i in (2, 6)) != (j in (2, 6))]
    layer = 1 if too_deep else 0
    for i, j in ring:
        conn.append((0, len(conn), (layer, i, j), "HORIZONTAL", 0.1, 0.0, 0.0, 5.0, 10.0))
    flopy.mf6.ModflowGwflak(gwf, nlakes=1, noutlets=0, packagedata=[(0, 8.0, len(conn))], connectiondata=conn,
                            perioddata={0: [(0, "STATUS", "CONSTANT"), (0, "STAGE", 8.5)]})
    _oc(gwf)
    sim.write_simulation(silent=True)
    run(ws)


def test_lake_connections_pass():
    ws = tmpdir("lak")
    build_lake(ws)
    L = lines(ws)
    assert no_flags(L) and has(L, "INFO", "lak-connections"), "\n".join(L)


def test_lake_connections_one_layer_too_deep():
    ws = tmpdir("lakdeep")
    build_lake(ws, too_deep=True)
    L = lines(ws)
    assert has(L, "WARN", "lak-connections", "no inactive (lake) neighbour"), "\n".join(L)
    assert has(L, "WARN", "lak-connections", "below the lake floor"), "\n".join(L)


def build_layers(ws: Path, drn_elev=12.0, drn_layer=1, ddrn=None, maw_screen=(4.0, 1.0), maw_layer=1):
    """Two layers (top 20, 10, 0): a drain and a MAW well, stated elevations vs cells."""
    nr = nc = 11
    sim = _sim(ws, perlen=1.0, nstp=1)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=20.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, i, 0), 15.0] for k in range(2) for i in range(nr)])
    if ddrn is None:
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[[(drn_layer, 5, 8), drn_elev, 10.0]])
    else:
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[[(0, 5, 8), drn_elev, 10.0, ddrn]], auxiliary=["DDRN"],
                                auxdepthname="DDRN")
    flopy.mf6.ModflowGwfmaw(gwf, packagedata=[(0, 0.15, 0.0, 15.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (maw_layer, 5, 5), maw_screen[0], maw_screen[1], 0.0, 0.0)],
                            perioddata={0: [(0, "RATE", -20.0)]})
    _oc(gwf)
    sim.write_simulation(silent=True)
    run(ws)


def test_layers_consistent_pass():
    ws = tmpdir("lay")
    build_layers(ws, drn_elev=5.0, drn_layer=1, maw_screen=(8.0, 1.0))
    L = lines(ws)
    assert no_flags(L), "\n".join(L)


def test_drain_and_screen_in_other_layer():
    ws = tmpdir("layx")
    build_layers(ws, drn_elev=15.0, drn_layer=1, maw_screen=(18.0, 12.0), maw_layer=1)
    L = lines(ws)
    assert has(L, "WARN", "cells", "drain elevation"), "\n".join(L)
    assert has(L, "WARN", "cells", "screen"), "\n".join(L)


def test_drain_full_conductance_above_land():
    ws = tmpdir("ddrn")
    build_layers(ws, drn_elev=20.0, ddrn=0.25, maw_screen=(8.0, 1.0))
    L = lines(ws)
    assert has(L, "WARN", "cells", "above the land surface"), "\n".join(L)


def build_species(ws: Path, aux_nh4_in_no3=False):
    """Ammonium and nitrate models on one flow model; a leak WEL with aux columns."""
    nr, nc = 5, 20
    sim = _sim(ws, perlen=100.0, nstp=5)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 10.0] for i in range(nr)]
                            + [[(0, i, nc - 1), 9.0] for i in range(nr)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 2, 3), 5.0, 40.0, 0.0]],
                            auxiliary=["NH4", "NO3"], pname="LEAK")
    _oc(gwf)
    _gwt(sim, "gwt_nh4", [("LEAK", "AUX", "NH4")], nr, nc)
    _gwt(sim, "gwt_no3", [("LEAK", "AUX", "NH4" if aux_nh4_in_no3 else "NO3")], nr, nc)
    sim.write_simulation(silent=True)
    run(ws)


def test_species_pass():
    ws = tmpdir("sp")
    build_species(ws)
    L = lines(ws, rerun=False)
    assert not has(L, "WARN", "species"), "\n".join(L)


def test_species_mixup():
    ws = tmpdir("spx")
    build_species(ws, aux_nh4_in_no3=True)
    L = lines(ws, rerun=False)
    assert has(L, "WARN", "species", "auxiliary 'NH4'"), "\n".join(L)
    assert has(L, "WARN", "species", "same 40"), "\n".join(L)


CASES = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]


def main(argv=None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    keep = "--keep" in args
    sel = args[args.index("-k") + 1] if "-k" in args else None
    if flopy is None:
        print("[SKIP] flopy not importable")
        return 0
    bad = n = 0
    for f in CASES:
        if sel and sel not in f.__name__:
            continue
        n += 1
        try:
            f()
            print(f"PASS {f.__name__}")
        except AssertionError as e:
            bad += 1
            print(f"FAIL {f.__name__}: {str(e)[:2000]}")
        except Exception as e:  # noqa: BLE001
            bad += 1
            print(f"ERROR {f.__name__}: {type(e).__name__}: {e}")
    if not keep:
        for d in _TMP:
            shutil.rmtree(d, ignore_errors=True)
    print(f"test_placement: {n} cases, {bad} failed")
    return 1 if bad else 0


def teardown_module(module):  # pytest
    for d in _TMP:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
