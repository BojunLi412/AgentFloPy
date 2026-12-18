"""Tests of skills_v2/tools/placement_statement.py: the solver's WS/placement.json against the grid and the package
files (one small flopy model: GWF on a 2-layer 10 x 20 grid with two GWT species models; MF6 6.8.1 writes the grid
file; about 10 s).

  right       west CHD (both layers), a well at a point in layer 2, a river line along the north row with its stage
              and bottom, a drain polygon 0.25 m below the cell tops, an HFB along x = 100 m, a well rate stated as
              "-250 gpm", nitrate 3.0 at the west boundary through SSM and 0 in the tracer model: no WARN
  wrong side  the west boundary stated, the package on the east column: WARN cells (missing and outside)
  layer       the well stated in layer 1, the model has it in layer 2: WARN cells
  values      river stage 24.5 stated, 24.0 in the model: WARN values; the drain at the cell top while the request
              says 0.25 m below it (HPK03 in small): WARN values
  species     the tracer model given the 3.0 mg/L of the nitrate boundary through the shared aux (MTR05 in small):
              WARN values naming the tracer model
  fault       an HFB that stops halfway along the stated line: WARN cells (a gap)
  trace.json  a line answers a WARN; --strict exits 1 on an unanswered WARN; invalid JSON is a FAIL (exit 1); no
              placement.json is a SKIP (exit 0)
  text forms  (v2.6.1, the four pilot statements that crashed the tool) location, cells and values written as text
              ("first column, layers 1-2", "x = 105 m, y = 55 m, layer 2", "(0,0,0)" read as 0-based, "h = 25.0
              m", "Q = -250 gpm", "stage 24, rbot 23"), a top-level list with "feature" names: read and compared
              (a text location on the wrong side still WARNs); an entry that cannot be read is a WARN under
              "placement:unreadable:<feature>"; a tool error on one feature is an [ERROR] item (not FAIL / WARN)
  limits      (v2.6.1) what the tool cannot check is INFO "not checked", never WARN: an NPF zone, an observation
              point ("OBS"), a value name the package has no column for; a missing package of a kind the tool reads
              ("WEL-9") still WARNs; a value stated to fewer digits matches when the model's value rounded to them
              gives it (-1362.75 and -1363 for -1362.748 m3/d), one off beyond them WARNs (-1362.8); "perimeter"
              is the four sides

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_placement_statement.py [--exe mf6] [--keep DIR]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_placement_statement.py
Exit code 1 if any check fails.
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
import traceback
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import flopy  # noqa: E402

import placement_statement as PS  # noqa: E402

RESULTS = []
EXE = None
GPM = 250 * 3.785411784e-3 * 1440.0


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + (f"  ({detail})" if detail and not ok else ""), flush=True)
    return ok


def find_exe(exe=None):
    for c in (exe, os.environ.get("MF6_EXE"), HERE.parents[1] / ".bin" / "mf6", Path(sys.executable).parent / "mf6"):
        if c and Path(c).is_file():
            return str(Path(c).resolve())
    return shutil.which("mf6") or "mf6"


def run(ws, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return PS.check(ws, **kw)


def warns(res, aspect=None, name=None):
    return [x for x in res["items"] if x["tag"] == "WARN" and (aspect is None or x.get("aspect") == aspect)
            and (name is None or x.get("key") == name)]


def model(ws: Path, chd_east=False, drn_at_top=False, tracer_gets_aux=False, hfb_half=False, well_layer=2):
    """2 layers (top 30, bottoms 20 and 0), 10 rows x 20 columns of 10 m; CHD-W (west column or, with chd_east, the
    east column; head 25, aux CONCENTRATION 3.0), CHD-E (east, 20 m, 0 mg/L; absent with chd_east), WEL-1 at
    (105, 55) in layer well_layer (-250 gpm), RIV-1 along the north row (stage 24, rbot 23), DRN-1 in the cells
    with centres inside x 150..200, y 0..40 (elev top - 0.25, or top with drn_at_top), HFB-1 on the faces between
    columns 10 and 11 (all rows, or rows 1-5 with hfb_half); GWT models nitrate (SSM CHD-W aux) and tracer (SSM
    of CHD-W only with tracer_gets_aux)."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(10.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    nr, nc = 10, 20
    dis = dict(nlay=2, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=30.0, botm=[20.0, 0.0])
    flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=24.0)
    col_w = nc - 1 if chd_east else 0
    flopy.mf6.ModflowGwfchd(gwf, pname="CHD-W", filename="gwf.chdw", auxiliary=["CONCENTRATION"],
                            stress_period_data=[[(k, i, col_w), 25.0, 3.0] for k in range(2) for i in range(nr)])
    if not chd_east:
        flopy.mf6.ModflowGwfchd(gwf, pname="CHD-E", filename="gwf.chde", auxiliary=["CONCENTRATION"],
                                stress_period_data=[[(k, i, nc - 1), 20.0, 0.0] for k in range(2) for i in range(nr)])
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL-1", stress_period_data=[[(well_layer - 1, 4, 10), -GPM]])
    flopy.mf6.ModflowGwfriv(gwf, pname="RIV-1", stress_period_data=[[(0, 0, j), 24.0, 50.0, 23.0] for j in range(1, nc - 1)])
    flopy.mf6.ModflowGwfdrn(gwf, pname="DRN-1", stress_period_data=[[(0, i, j), 30.0 - (0.0 if drn_at_top else 0.25), 5.0]
                                                                    for i in range(6, 10) for j in range(15, 19)])
    rows = range(5) if hfb_half else range(nr)
    flopy.mf6.ModflowGwfhfb(gwf, pname="HFB-1", stress_period_data=[[(k, i, 9), (k, i, 10), 1e-3] for k in range(2)
                                                                    for i in rows])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    for sp in ("nitrate", "tracer"):
        gwt = flopy.mf6.ModflowGwt(sim, modelname=sp)
        imt = flopy.mf6.ModflowIms(sim, filename=f"{sp}.ims", linear_acceleration="BICGSTAB")
        sim.register_ims_package(imt, [sp])
        flopy.mf6.ModflowGwtdis(gwt, **dis)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
        flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
        if sp == "nitrate" or tracer_gets_aux:
            flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-W", "AUX", "CONCENTRATION")])
        else:
            flopy.mf6.ModflowGwtssm(gwt)
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{sp}.ucn", saverecord=[("CONCENTRATION", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=sp, filename=f"gwf_{sp}.gwfgwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"mf6 failed in {ws}"
    return ws


FEATURES = [
    {"name": "west inflow", "request": "the west edge is held at 25.0 m and brings 3.0 mg/L nitrate (no tracer)",
     "location": {"side": "west"}, "package": "CHD-W",
     "values": {"head": 25.0, "concentration": {"nitrate": 3.0, "tracer": 0.0}}},
    {"name": "supply well", "request": "a well at (105, 55) in the lower layer pumping 250 gpm",
     "location": {"point": [105.0, 55.0], "layer": 2}, "package": "WEL-1", "values": {"q": "-250 gpm"}},
    {"name": "river", "request": "a river along the north edge, stage 24 m, bed bottom 23 m",
     "location": {"line": [[10.0, 95.0], [190.0, 95.0]], "layers": [1]}, "package": "RIV-1",
     "values": {"stage": 24.0, "rbot": 23.0}},
    {"name": "field drains", "request": "tile drains 0.25 m below land surface in the south-east field",
     "location": {"polygon": [[150, 0], [190, 0], [190, 40], [150, 40]], "layers": [1]}, "package": "DRN-1",
     "values": {"elev": {"below_top": 0.25}}},
    {"name": "fault", "request": "a fault along x = 100 m across the whole domain",
     "location": {"line": [[100.0, 0.0], [100.0, 100.0]]}, "package": "HFB-1"},
]


def write(ws, feats):
    (ws / "placement.json").write_text(json.dumps({"features": feats}, indent=1))


def case_all(root: Path):
    ws = model(root / "right")
    write(ws, FEATURES)
    res = run(ws)
    check("right: a correct statement gives no WARN", not warns(res) and res["code"] == 0, res["text"][-600:])
    # wrong side
    ws2 = model(root / "east", chd_east=True)
    write(ws2, FEATURES)
    res = run(ws2)
    w = warns(res, "cells", "west inflow")
    check("wrong side: west stated, package on the east column -> WARN cells (missing and outside)",
          len(w) >= 2 and "not in CHD-W" in w[0]["message"] and any("outside" in x["message"] for x in w),
          res["text"][-600:])
    # layer
    ws3 = model(root / "layer", well_layer=1)
    write(ws3, FEATURES)
    res = run(ws3)
    check("layer: well stated in layer 2, model in layer 1 -> WARN cells", bool(warns(res, "cells", "supply well")),
          res["text"][-400:])
    # values
    f = json.loads(json.dumps(FEATURES))
    f[2]["values"]["stage"] = 24.5
    write(ws, f)
    res = run(ws)
    w = warns(res, "values", "river")
    check("values: stage 24.5 stated, 24.0 in the model -> WARN values", bool(w) and "24.5" in w[0]["message"],
          res["text"][-400:])
    ws4 = model(root / "drn", drn_at_top=True)
    write(ws4, FEATURES)
    res = run(ws4)
    check("values: drain at the cell top, stated 0.25 m below (HPK03) -> WARN values",
          bool(warns(res, "values", "field drains")), res["text"][-400:])
    # species
    ws5 = model(root / "species", tracer_gets_aux=True)
    write(ws5, FEATURES)
    res = run(ws5)
    w = warns(res, "values", "west inflow")
    check("species: tracer model gets the nitrate boundary's 3.0 (MTR05) -> WARN values naming tracer",
          bool(w) and "tracer" in w[0]["message"], res["text"][-400:])
    # fault with a gap
    ws6 = model(root / "hfb", hfb_half=True)
    write(ws6, FEATURES)
    res = run(ws6)
    w = warns(res, "cells", "fault")
    check("fault: HFB stops halfway along the line -> WARN cells (gap)", bool(w) and "gap" in w[0]["message"],
          res["text"][-400:])
    # trace.json, strict, invalid, missing
    (ws4 / "trace.json").write_text(json.dumps({"placement:values:field drains": "the drains start discharging at "
                                                                                "the surface as the request says"}))
    res = run(ws4)
    check("trace.json: a line answers the WARN", not warns(res) and any(x.get("answer") for x in res["items"]),
          res["text"][-300:])
    with contextlib.redirect_stdout(io.StringIO()):
        rc = PS.main([str(ws3), "--strict"])
    check("strict: an unanswered WARN exits 1", rc == 1)
    (ws / "placement.json").write_text("{not json")
    with contextlib.redirect_stdout(io.StringIO()):
        rc = PS.main([str(ws)])
    check("invalid placement.json is a FAIL (exit 1)", rc == 1)
    (ws / "placement.json").unlink()
    res = run(ws)
    check("no placement.json is a SKIP (exit 0)", res["code"] == 0 and res["items"][0]["tag"] == "SKIP")


TEXT_FEATURES = [   # the forms of the pilot's placement.json files (haiku EHT02, sonnet EPK04 / EHT02, opus MSW02)
    {"feature": "west inflow", "request": "the west edge is held at 25.0 m", "location": "x = 0 to 10 m, first "
     "column, layers 1-2", "package": "CHD-W", "cells": "column 1, rows 1-10", "values": "h = 25.0 m, conc 3.0"},
    {"feature": "supply well", "request": "a well at (105, 55) in the lower layer pumping 250 gpm",
     "location": "x = 105 m, y = 55 m, layer 2", "package": "WEL-1", "cells": "(2,5,11) 1-based",
     "values": "Q = -250 gpm via WEL"},
    {"feature": "west corner", "request": "the west boundary", "location": "upstream end", "package": "CHD-W",
     "cells": "(0,0,0)", "values": "25.0"},
    {"feature": "river", "request": "a river along the north edge", "location": "first row, cols 2-19, layer 1",
     "package": "RIV-1", "values": "stage 24, rbot 23"},
]


def case_text_forms(root: Path):
    ws = model(root / "text")
    (ws / "placement.json").write_text(json.dumps(TEXT_FEATURES))
    res = run(ws)
    check("text forms: the pilot's text statements are read and agree (no WARN, no ERROR)",
          not warns(res) and not [x for x in res["items"] if x["tag"] in ("ERROR", "FAIL")] and res["code"] == 0
          and len(res["features"]) == 4, res["text"][-900:])
    check("text forms: '(0,0,0)' is read as 0-based and said so", "0-based" in res["text"], res["text"][-600:])
    bad = json.loads(json.dumps(TEXT_FEATURES))
    bad[0]["location"], bad[0]["cells"] = "last column, layers 1-2", None
    bad[1]["values"] = "Q = -300 gpm"
    bad[3]["values"] = "interp"
    bad.append({"feature": "observation", "location": "downstream end", "package": "CHD-W"})
    bad.append({"name": "no package", "location": {"point": [105.0, 55.0]}})
    bad.append("the east boundary at 20 m")
    (ws / "placement.json").write_text(json.dumps({"features": bad}))
    res = run(ws)
    check("text forms: a text location on the wrong side still WARNs cells",
          bool(warns(res, "cells", "west inflow")), res["text"][-900:])
    check("text forms: a rate written as text that differs WARNs values",
          bool(warns(res, "values", "supply well")), res["text"][-900:])
    u = {x["key"] for x in warns(res, "unreadable")}
    check("text forms: unreadable values, location, package and a non-object entry are WARN "
          "placement:unreadable:<feature>", {"river", "observation", "no package", "feature 7"} <= u
          and all(x["trace_key"] == f"placement:unreadable:{x['key']}" for x in warns(res, "unreadable"))
          and res["code"] == 0, f"{sorted(u)} {res['text'][-900:]}")
    old = PS.package_entries

    def broken(*a, **k):
        raise RuntimeError("simulated toolkit bug")
    PS.package_entries = broken
    try:
        (ws / "placement.json").write_text(json.dumps(TEXT_FEATURES))
        res = run(ws)
    finally:
        PS.package_entries = old
    err = [x for x in res["items"] if x["tag"] == "ERROR"]
    check("text forms: a tool error on a feature is an [ERROR] item naming it (not FAIL, not WARN, exit 0)",
          len(err) == 4 and "simulated toolkit bug" in err[0]["message"] and "toolkit bug" in err[0]["message"]
          and not warns(res) and res["code"] == 0, res["text"][-600:])


def case_limits(root: Path):
    ws = model(root / "limits")
    feats = [
        {"name": "K zone", "location": {"polygon": [[0, 0], [50, 0], [50, 50], [0, 50]]}, "package": "NPF",
         "values": {"k": 10.0}},
        {"name": "monitoring point", "location": {"point": [55.0, 55.0], "layer": 1}, "package": "OBS"},
        {"name": "river width", "location": {"line": [[10.0, 95.0], [190.0, 95.0]], "layers": [1]},
         "package": "RIV-1", "values": {"width": 4.0}},
        {"name": "ghost well", "location": {"point": [105.0, 55.0], "layer": 2}, "package": "WEL-9"},
        {"name": "well 2 decimals", "location": {"point": [105.0, 55.0], "layer": 2}, "package": "WEL-1",
         "values": {"q": -1362.75}},
        {"name": "well integer", "location": {"point": [105.0, 55.0], "layer": 2}, "package": "WEL-1",
         "values": {"q": -1363}},
        {"name": "well off", "location": {"point": [105.0, 55.0], "layer": 2}, "package": "WEL-1",
         "values": {"q": -1362.8}},
        {"name": "east perimeter", "location": "perimeter", "package": "CHD-E"},
    ]
    write(ws, feats)
    res = run(ws)
    nc = {x["key"] for x in res["items"] if x["tag"] == "INFO" and x.get("aspect") == "not checked"}
    check("limits: an NPF zone, an observation point, a column the package lacks: INFO not checked, no WARN",
          {"K zone", "monitoring point", "river width"} <= nc and not warns(res, name="K zone")
          and not warns(res, name="monitoring point") and not warns(res, name="river width"), res["text"][-900:])
    check("limits: a missing package of a kind the tool reads (WEL-9) still WARNs",
          bool(warns(res, "package", "ghost well")), res["text"][-600:])
    check("limits: -1362.75 and -1363 match -1362.748 (stated digits), -1362.8 WARNs",
          not warns(res, name="well 2 decimals") and not warns(res, name="well integer")
          and bool(warns(res, "values", "well off")), res["text"][-900:])
    w = warns(res, "cells", "east perimeter")
    check("limits: 'perimeter' is the four sides (CHD-E holds only the east one: WARN cells)",
          bool(w) and "perimeter" in w[0]["message"], res["text"][-600:])


CASES = {"all": case_all, "text": case_text_forms, "limits": case_limits}


def main(argv=None) -> int:
    global EXE
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe")
    ap.add_argument("--keep", type=Path)
    a = ap.parse_args(argv)
    EXE = find_exe(a.exe)
    root = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_placement_statement_"))
    root.mkdir(parents=True, exist_ok=True)
    print(f"flopy {flopy.__version__}, mf6 {EXE}, workspaces {root}")
    try:
        for name, fn in CASES.items():
            print(f"== {name}", flush=True)
            try:
                fn(root)
            except Exception:  # noqa: BLE001
                check(f"{name}: ran without exception", False, traceback.format_exc().strip().splitlines()[-1])
                traceback.print_exc()
    finally:
        if not a.keep:
            shutil.rmtree(root, ignore_errors=True)
    nf = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS)} checks, {nf} failed")
    for n, ok, d in RESULTS:
        if not ok:
            print(f"  FAIL {n}  {d}")
    return 1 if nf else 0


def test_all(tmp_path):
    global EXE
    EXE = EXE or find_exe()
    RESULTS.clear()
    case_all(tmp_path)
    bad = [f"{n}: {d}" for n, ok, d in RESULTS if not ok]
    assert not bad, bad



def test_text_forms(tmp_path):
    global EXE
    EXE = EXE or find_exe()
    RESULTS.clear()
    case_text_forms(tmp_path)
    bad = [f"{n}: {d}" for n, ok, d in RESULTS if not ok]
    assert not bad, bad



def test_limits(tmp_path):
    global EXE
    EXE = EXE or find_exe()
    RESULTS.clear()
    case_limits(tmp_path)
    bad = [f"{n}: {d}" for n, ok, d in RESULTS if not ok]
    assert not bad, bad


if __name__ == "__main__":
    sys.exit(main())
