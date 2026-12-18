"""Tests of the v2.7 item-8 changes (skill-gap fixes; small flopy models, MF6 6.8.1, about 1 min; no model call).

  audit      npf-angle-xt3d FAILs ANGLE1 30 with K22 != K and no XT3D (none with XT3D, none for ANGLE1 90);
             dsp-xt3d-off WARNs XT3D_OFF in a 2-D GWT with ALH != ATH1 (none in a 1-D row); list-persist WARNs RCH
             given only in a steady period 1 before a transient one; dsp-ath2 is a WARN, a FAIL with
             AGENT_FLOPY_CANDIDATES=ath2
  chain      finish_gate.chain_check: two species (different MST decay) reading the same non-zero WEL aux ->
             chain:aux; two variants of one species, or clean (zero) aux, shared -> nothing; passes of two species on
             flow models with different packages -> chain:gwf; one species with / without an extraction well -> nothing
  readers    answer.head_at(z=, interp="linear") = hand interpolation between layer centres, the cell read and its
             centre z printed; time_to counts from the end of a leading steady period (t_origin=0.0: model time);
             provenance re-reads a time_to reading recorded without an origin as model time
  units      "20 t/yr NaCl" -> "g/d Cl" (x 0.6066); "KNO3" -> "NO3"; NaCl -> NO3 still refused
  reminder   time_reminder: nothing before 75 min, one message after, none again; nothing once answer.json exists
  tracer     trace_request (default since the evaluation): recharge x cell width in RCH -> UNIT (not answerable)
  olf        check_olf._outlet_gradient on a tilted DIS2D strip; tools_olf.cell_node: cell0 (0-based) = cell1 - 1,
             the centroid printed

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_v27_item8.py [--exe .bin/mf6]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_v27_item8.py
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("FINISH_GATE_ESTIMATOR", "off")

import flopy  # noqa: E402
import numpy as np  # noqa: E402

import answer as A  # noqa: E402
import audit_defaults as AD  # noqa: E402
import converge as C  # noqa: E402
import finish_gate as FG  # noqa: E402
import provenance as P  # noqa: E402
import time_reminder as TR  # noqa: E402
import trace_request as T  # noqa: E402
import units as U  # noqa: E402

EXE = None
FAILS, CHECKS = [], [0]


def check(ok, what):
    CHECKS[0] += 1
    if not ok:
        FAILS.append(what)
        print(f"    FAILED: {what}")
    else:
        print(f"  ok   {what}")


def gwf(ws: Path, nlay=1, nrow=5, ncol=5, angle=None, xt3d=False, k22=None, periods=((1.0, 1, 1.0),),
        sto=None, rch=None, wel_aux=None, gwt=None, extra_wel=False, delr=10.0):
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(periods), perioddata=list(periods))
    flopy.mf6.ModflowIms(sim, pname="ims_gwf", outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "strict"],
                         linear_acceleration="BICGSTAB", filename="gwf.ims")
    m = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    botm = [-10.0 * (k + 1) for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(m, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=10.0, top=0.0, botm=botm)
    kw = dict(k=5.0, icelltype=0, save_specific_discharge=True, save_saturation=True)
    if angle is not None:
        kw.update(k22=k22 if k22 is not None else 1.0, angle1=angle)
    if xt3d:
        kw["xt3doptions"] = True
    flopy.mf6.ModflowGwfnpf(m, **kw)
    flopy.mf6.ModflowGwfic(m, strt=10.0)
    if sto:
        flopy.mf6.ModflowGwfsto(m, ss=1e-5, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(m, stress_period_data=[((k, i, 0), 10.0) for k in range(nlay) for i in range(nrow)]
                            + [((k, i, ncol - 1), 9.0) for k in range(nlay) for i in range(nrow)])
    if rch is not None:
        flopy.mf6.ModflowGwfrcha(m, recharge={0: rch}) if False else flopy.mf6.ModflowGwfrch(
            m, stress_period_data={0: [((0, i, j), rch) for i in range(nrow) for j in range(1, ncol - 1)]})
    if wel_aux is not None:
        flopy.mf6.ModflowGwfwel(m, auxiliary=["CONCENTRATION"], pname="WEL-1",
                                stress_period_data=[((0, nrow // 2, ncol // 2), 5.0, wel_aux)])
    if extra_wel:
        kper = 1 if len(periods) > 1 else 0               # pumping starts after a steady first period
        flopy.mf6.ModflowGwfwel(m, pname="WEL-2", stress_period_data={kper: [((0, 0, ncol // 2), -50.0)]})
    flopy.mf6.ModflowGwfoc(m, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    if gwt is not None:
        t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
        flopy.mf6.ModflowIms(sim, pname="ims_gwt", outer_dvclose=1e-9, inner_dvclose=1e-10, filename="gwt.ims",
                             linear_acceleration="BICGSTAB")
        sim.register_ims_package(sim.get_package("ims_gwf"), ["gwf"])
        sim.register_ims_package(sim.get_package("ims_gwt"), ["gwt"])
        flopy.mf6.ModflowGwtdis(t, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=10.0, top=0.0, botm=botm)
        flopy.mf6.ModflowGwtic(t, strt=0.0)
        flopy.mf6.ModflowGwtadv(t, scheme="TVD")
        flopy.mf6.ModflowGwtdsp(t, alh=gwt.get("alh", 1.0), ath1=gwt.get("ath1", 0.1),
                                **({"xt3d_off": True} if gwt.get("xt3d_off") else {}))
        flopy.mf6.ModflowGwtmst(t, porosity=0.3, **({"first_order_decay": True, "decay": gwt["decay"]}
                                                    if gwt.get("decay") else {}))
        srcs = [("WEL-1", "AUX", "CONCENTRATION")] if wel_aux is not None else []
        flopy.mf6.ModflowGwtssm(t, sources=srcs or None)
        flopy.mf6.ModflowGwtoc(t, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"{ws} did not run"
    return ws


def audit(ws):
    res = AD.audit_sim(AD.load_sim(ws))
    return [(f.tag, f.rule) for f in res.found if f.tag in ("FAIL", "WARN")]


# ------------------------------------------------------------------------------------------------ tests
def test_audit(root):
    f = audit(gwf(root / "ang", angle=30.0, k22=1.0))
    check(("FAIL", "npf-angle-xt3d") in f, f"audit: ANGLE1 30, K22 != K, no XT3D -> FAIL npf-angle-xt3d: {f}")
    f = audit(gwf(root / "ang_xt3d", angle=30.0, k22=1.0, xt3d=True))
    check(not any(r == "npf-angle-xt3d" for _, r in f), f"audit: with XT3D nothing: {f}")
    f = audit(gwf(root / "ang90", angle=90.0, k22=1.0))
    check(not any(r == "npf-angle-xt3d" for _, r in f), f"audit: ANGLE1 90 (axes swapped) nothing: {f}")
    f = audit(gwf(root / "x2d", wel_aux=1.0, gwt={"alh": 1.0, "ath1": 0.1, "xt3d_off": True}))
    check(("WARN", "dsp-xt3d-off") in f, f"audit: 2-D GWT with xt3d_off, ALH != ATH1 -> WARN: {f}")
    f = audit(gwf(root / "x1d", nrow=1, ncol=8, wel_aux=1.0, gwt={"alh": 1.0, "ath1": 0.1, "xt3d_off": True}))
    check(not any(r == "dsp-xt3d-off" for _, r in f), f"audit: a 1-D row: nothing: {f}")
    f = audit(gwf(root / "persist", periods=((1.0, 1, 1.0), (10.0, 5, 1.0)), sto=True, rch=1e-3))
    check(("WARN", "list-persist") in f, f"audit: RCH only in a steady period 1 -> WARN list-persist: {f}")
    ws = root / "ath2"
    gwf(ws, wel_aux=1.0, gwt={"alh": 1.0, "ath1": 0.1})
    dsp = ws / "gwt.dsp"
    dsp.write_text(dsp.read_text().replace("  ath1", "  atv\n    CONSTANT 0.01\n  ath1"))
    old = os.environ.get("AGENT_FLOPY_CANDIDATES")
    os.environ["AGENT_FLOPY_CANDIDATES"] = ""
    f1 = audit(ws)
    os.environ["AGENT_FLOPY_CANDIDATES"] = "ath2"
    f2 = audit(ws)
    os.environ["AGENT_FLOPY_CANDIDATES"] = old or ""
    check(("WARN", "dsp-ath2") in f1 and ("FAIL", "dsp-ath2") in f2,
          f"audit: dsp-ath2 WARN by default, FAIL as a candidate: {f1} / {f2}")


def test_chain(root):
    top = root / "chain"
    gwf(top / "pce", wel_aux=150.0, gwt={"decay": 1e-3})
    gwf(top / "tce", wel_aux=150.0, gwt={"decay": 5e-3})
    r = FG.chain_check(top, [top / "pce", top / "tce"])
    check(len(r["items"]) == 1 and r["items"][0]["keys"][0][0] == "chain:aux:wel-1:concentration",
          f"chain: two species (different decay) reading the same WEL aux 150 -> chain:aux: "
          f"{[i['text'][:90] for i in r['items']]}")
    top1 = root / "chain_variant"
    gwf(top1 / "base", wel_aux=150.0, gwt={"decay": 1e-3})
    gwf(top1 / "fine", wel_aux=150.0, gwt={"decay": 1e-3})
    r = FG.chain_check(top1, [top1 / "base", top1 / "fine"])
    check(not r["items"], f"chain: two variants of one species share the source: nothing: {r['items']}")
    top2 = root / "chain_clean"
    gwf(top2 / "a", wel_aux=0.0, gwt={"decay": 1e-3})
    gwf(top2 / "b", wel_aux=0.0, gwt={"decay": 5e-3})
    r = FG.chain_check(top2, [top2 / "a", top2 / "b"])
    check(not r["items"], f"chain: clean (zero) water shared: nothing: {r['items']}")
    top3 = root / "chain_gwf"
    gwf(top3 / "nh4", wel_aux=40.0, gwt={"decay": 1e-3})          # the lagoon WEL (an injection) in this pass only
    gwf(top3 / "no3", gwt={"decay": 5e-3})
    r = FG.chain_check(top3, [top3 / "nh4", top3 / "no3"])
    check(any(i["keys"][0][0].startswith("chain:gwf:") and "WEL x1" in i["text"] for i in r["items"]),
          f"chain: passes of two species on different flow models -> chain:gwf: "
          f"{[i['text'][:120] for i in r['items']]}")
    top4 = root / "chain_scen"
    gwf(top4 / "q0", wel_aux=40.0, gwt={"decay": 1e-3})
    gwf(top4 / "qa", wel_aux=40.0, gwt={"decay": 1e-3}, extra_wel=True)   # the same species with a pumping well
    r = FG.chain_check(top4, [top4 / "q0", top4 / "qa"])
    check(not r["items"], f"chain: one species with and without an extraction well (scenarios): nothing: {r['items']}")


def test_readers(root):
    ws = gwf(root / "z3", nlay=3)
    hh = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()
    x, y = 25.0, 25.0
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        v = float(A.head_at(ws, x, y, z=-12.0, interp="linear"))
        A.head_at(ws, x, y, layer=1)
    w = (-5.0 - -12.0) / (-5.0 - -15.0)
    hand = hh[0, 2, 2] + w * (hh[1, 2, 2] - hh[0, 2, 2])
    check(abs(v - hand) < 1e-9 and "linear in z between layer index 0" in buf.getvalue()
          and "centre z = -15" in buf.getvalue(), f"readers: z linear = hand {v} {hand}; cell centre printed")
    ws2 = root / "origin"
    gwf(ws2, periods=((1.0, 1, 1.0), (10.0, 10, 1.3)), sto=True, extra_wel=True)
    with A._quiet():
        h0 = float(A.head_at(ws2, 25.0, 5.0, time=1.0))
        h1 = float(A.head_at(ws2, 25.0, 5.0))
    target = 0.5 * (h0 + h1)
    with A._quiet():
        t_auto = float(A.time_to(ws2, 25.0, 5.0, target, what="head", direction="down"))
        t_model = float(A.time_to(ws2, 25.0, 5.0, target, what="head", direction="down", t_origin=0.0))
    check(abs(t_model - t_auto - 1.0) < 1e-9 and 0 < t_auto < 10,
          f"readers: time_to counts from the end of the steady period: {t_auto} vs model time {t_model}")
    rd = {"fn": "time_to", "ws": str(ws2), "args": {"x": 25.0, "y": 5.0, "value": target, "what": "head",
                                                   "direction": "down"}}
    check(abs(P.reread(rd, ws2) - t_model) < 1e-9, "readers: a time_to reading recorded before v2.7 re-reads as "
          "model time")
    rd2 = dict(rd, time_origin=1.0)
    check(abs(P.reread(rd2, ws2) - t_auto) < 1e-9, "readers: a v2.7 reading (time_origin recorded) re-reads as made")


def test_units(root):
    f = U.convert("20 t/yr NaCl", "g/d Cl")
    v = f[0] if isinstance(f, tuple) else float(f)
    check(abs(v - 20e6 / 365.25 * 35.45 / 58.44) < 1e-6 * v, f"units: NaCl -> Cl x 0.6066: {v}")
    g = U.convert("1 kg/d KNO3", "kg/d NO3")
    gv = g[0] if isinstance(g, tuple) else float(g)
    check(abs(gv - 62.004 / 101.102) < 1e-3, f"units: KNO3 -> NO3: {gv}")
    try:
        U.convert("1 kg/d NaCl", "kg/d NO3")
        ok = False
    except ValueError:
        ok = True
    check(ok, "units: NaCl -> NO3 is refused (not contained)")


def test_reminder(root):
    ws = root / "rem"
    ws.mkdir(parents=True, exist_ok=True)
    hook = {"session_id": "s"}
    t0 = 1.0e9
    check(TR.check(ws, 75, hook, now=t0) is None, "reminder: first call records the start, nothing")
    check(TR.check(ws, 75, hook, now=t0 + 60 * 60) is None, "reminder: nothing at 60 min")
    m = TR.check(ws, 75, hook, now=t0 + 76 * 60)
    check(bool(m) and "answer.json" in m, f"reminder: one message after 75 min: {m and m[:60]}")
    check(TR.check(ws, 75, hook, now=t0 + 90 * 60) is None, "reminder: only once")
    ws2 = root / "rem2"
    ws2.mkdir(parents=True, exist_ok=True)
    (ws2 / "answer.json").write_text("{}")
    TR.check(ws2, 75, hook, now=t0)
    check(TR.check(ws2, 75, hook, now=t0 + 100 * 60) is None, "reminder: nothing when answer.json exists")


def test_tracer(root):
    ws = root / "unit"
    rate = 0.150 / 365.25
    gwf(ws, rch=rate * 10.0)                                 # recharge x the 10-m cell width
    req = "Recharge is 150 mm/yr (use 365.25 days per year) over the whole strip. Report the head (key h).\n"
    old = os.environ.get("AGENT_FLOPY_CANDIDATES")
    os.environ["AGENT_FLOPY_CANDIDATES"] = ""
    try:
        res = T.trace(ws, req, answers={"150 mm/yr": "it is the recharge per cell"})
    finally:
        os.environ["AGENT_FLOPY_CANDIDATES"] = old or ""
    q = next((q for q in res["flags"] if q.flag == "UNIT"), None)
    check(q is not None and q in res["unanswered"], f"tracer: rate x cell width in RCH -> UNIT, not answerable: "
          f"{[(x.flag, x.label, x.how[:60]) for x in res['flags']]}")


def test_olf(root):
    sys.path.insert(0, str(HERE.parent / "olf-builder" / "scripts"))
    sys.path.insert(0, str(HERE.parent / "olf-builder"))
    import check_olf as CO
    import tools_olf as TO
    bot = np.array([[0.02 * (4 - j) for j in range(5)]], float).ravel()          # slope 0.02 toward the last column
    grid = dict(kind="DIS2D", nrow=1, ncol=5, delr=np.full(5, 1.0), delc=np.full(1, 2.0), bottom=bot)
    g = CO._outlet_gradient(grid, 4)
    check(abs(g - 0.02) < 1e-12, f"olf: bottom gradient into the outlet cell = 0.02: {g}")
    ws = root / "olf"
    ws.mkdir(parents=True, exist_ok=True)
    TO.write_dis2d(ws, "olf.dis2d", 2, 3, [10.0] * 3, [5.0] * 2, 1.0)
    (ws / "olf.nam").write_text("BEGIN packages\n  DIS2D6  olf.dis2d  DIS\nEND packages\n")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        a = TO.cell_node(ws, "olf", cell0=(1, 2))
        b = TO.cell_node(ws, "olf", cell1=6)
        c = TO.cell_node(ws, "olf", cell=6)
    check(a == b == c == 5 and "centroid x = 25, y = 2.5" in buf.getvalue(),
          f"olf: cell0 (row 1, col 2) = cell1 6 = node 6; centroid printed: {a} {b} {c} {buf.getvalue()[:120]}")


TESTS = {"audit": test_audit, "chain": test_chain, "readers": test_readers, "units": test_units,
         "reminder": test_reminder, "tracer": test_tracer, "olf": test_olf}

try:
    import pytest
except ImportError:                                      # pragma: no cover
    pytest = None
if pytest is not None:
    @pytest.fixture(scope="module")
    def root(tmp_path_factory):
        global EXE
        EXE = C.find_exe(os.environ.get("MF6_EXE"))
        return tmp_path_factory.mktemp("v27_item8")

    @pytest.fixture(autouse=True)
    def _checks_pass():
        n = len(FAILS)
        yield
        assert len(FAILS) == n, "; ".join(FAILS[n:])


def main() -> int:
    global EXE
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--exe")
    ap.add_argument("--keep", type=Path)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    EXE = C.find_exe(a.exe or os.environ.get("MF6_EXE"))
    root = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_v27_item8_"))
    root.mkdir(parents=True, exist_ok=True)
    try:
        for name, fn in TESTS.items():
            if a.only and name not in a.only.split(","):
                continue
            print(f"[{name}]")
            fn(root)
    finally:
        if not a.keep:
            shutil.rmtree(root, ignore_errors=True)
    print(f"{CHECKS[0] - len(FAILS)}/{CHECKS[0]} checks passed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
