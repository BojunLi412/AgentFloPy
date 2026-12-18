"""Tests of the output provenance: answer.py's record of where each value was read (WS/answer_provenance.json) and
provenance.py, which re-reads every answer from the MF6 output and compares the place, time and unit with the
request (small flopy models in a temp folder; MF6 6.8.1; about 30 s).

  record     head_at returns a Reading (a float) whose record holds the file, the 1-based cell (layer, row,
             column), layer_index (the 0-based argument), the cell centre x, y, z, the time read and the time
             interpolation; unit conversions (* 1000 / 86400), round() and a mean of two layers are kept in
             expr; a value passed through float() is matched by the unit in the key name (m3/d -> L/s); the CLI
             (answer.py head, then answer.py write in another process) is matched by the printed digits;
             drawdown, budget, conc_at, time_to, pumped and an element of pumped_series are recorded
  reread     provenance.py re-reads every key and passes; an answer.json edited by hand is a FAIL (exit 1); a
             model rerun with another rate after the reading is a FAIL that names the changed output
  request    against the request: a layer one too deep for "layer 2" (layer=2 as 0-based) and a mean of the
             layers below z = -3.0 m (MHT03 in small) are WARN layer; the right layers pass; a value read at
             the last time while the request says "after 6 days" is WARN time; a point in another cell is WARN
             point; a rate in m3/d under a key ..._L_per_s is WARN unit; no provenance is WARN missing; a
             trace.json line answers a WARN; --strict turns an unanswered WARN into exit 1
  by hand    note_provenance entries (a cell of the head file, a CHD budget sum): re-read and compared like
             answer.py's; a hand entry with a wrong value is a FAIL, one with a slipped layer a WARN; a "computed"
             entry (a fitted peak) is a WARN computed while its readings re-read unchanged, a FAIL once they do not
  spinup     (v2.6.1) a stated duration counted from the start of the first transient period (two 1-day steady
             periods, then 10 d: "after 10 days of pumping" read at t = 12 d passes; t = 6 d is still a WARN time);
             a provenance file next to the answer's simulation (prov_file, its paths relative to its own folder)
             is re-read as WS/answer_provenance.json would be
  limits     (v2.6.1) not compared, INFO: a reading of a package's own output (a MAW head file) for the request's
             point; the time of a computed value that fixes no single time (a maximum over the run); a model in
             seconds compares "t = 3 h" with 10800 s also for a file no model names (a listing); a cell of the head
             file at another point, a reading at the wrong time and a computed value at one wrong time still WARN
  fields     (v2.6.2) a hand reading of DATA-SPDIS (EFL03 in the v2.6.1 pilot rerun): "part": "qx" / "qy" re-reads
             that component; without "part" the key passes when any component gives the answer; "part": "qx" for
             an answer that is qy is still a FAIL (the tool re-reads it and the value differs); without "part" and
             no component equal, an unknown field, FLOW-JA-FACE by cell whose re-read differs, a record not in
             the file and a folder that is gone are WARN reread (answerable), never FAIL; FLOW-JA-FACE by cell
             whose re-read gives the answer passes (as in v2.6.1: HPK09 of the v2.6 pilot, SFR reach flows); a
             re-read that raises (a toolkit bug) is an ERROR line, not blocking; a CHD sum typed wrong stays a FAIL
  parse      key units (q_m3_per_d, temp_180d_C, max_daily_mean_flow_m3s, ..._mg_per_L_as_NO3) and the request
             parser on development-style sentences (MHT03, EFL02, MFL01, ETR05; MSP01 'KEY: description' with
             another key's x and 'years of 365.25 days'; EHT03 'with the key K'; EFL05 a boundary before 'report')

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_provenance.py [--exe mf6] [--keep DIR]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_provenance.py    (mf6: $MF6_EXE or the default)
Exit code 1 if any check fails.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import traceback
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import flopy  # noqa: E402
import numpy as np  # noqa: E402

import answer as A  # noqa: E402
import provenance as P  # noqa: E402

RESULTS = []
EXE = None
PY = sys.executable


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + (f"  ({detail})" if detail and not ok else ""), flush=True)
    return ok


def find_exe(exe=None):
    for c in (exe, os.environ.get("MF6_EXE"), HERE.parents[1] / ".bin" / "mf6", Path(sys.executable).parent / "mf6"):
        if c and Path(c).is_file():
            return str(Path(c).resolve())
    return shutil.which("mf6") or "mf6"


@contextlib.contextmanager
def quiet():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        yield buf


def run_check(ws, **kw):
    with quiet():
        return P.check(ws, **kw)


def tags(res, tag, aspect=None, key=None):
    return [x for x in res["items"] if x["tag"] == tag and (aspect is None or x.get("aspect") == aspect)
            and (key is None or x.get("key") == key)]


# ------------------------------------------------------------------------------------------------ models
def gwf_model(ws: Path, q=-20.0, nlay=6):
    """10 x 5 cells of 10 m, nlay layers of 1 m (0 to -nlay), CHD 10 m on the west column, a well in layer 2 at
    (75, 25); period 1 steady (1 d), period 2 transient (10 d, 5 steps)."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2, perioddata=[(1.0, 1, 1.0), (10.0, 5, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=5, ncol=10, delr=10.0, delc=10.0, top=0.0,
                            botm=[-float(k + 1) for k in range(nlay)], length_units="METERS")
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, k33=0.5)
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-4, transient={1: True}, steady_state={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, i, 0), 10.0] for k in range(nlay) for i in range(5)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(1, 2, 7), q]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"mf6 failed in {ws}"
    return ws


def gwt_model(ws: Path):
    """1 row x 30 columns of 10 m: CHD 5.0 m west (aux C = 100) and 0.0 m east, a well extracting 0.5 m3/d at
    x = 205 m; GWT with SSM on the CHD aux; 100 d in 20 steps."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(100.0, 20, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10)
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=30, delr=10.0, delc=1.0, top=5.0, botm=[-5.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=50.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"],
                            stress_period_data=[[(0, 0, 0), 5.0, 100.0], [(0, 0, 29), 0.0, 0.0]])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 20), -0.5]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imt = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_dvclose=1e-9,
                               inner_dvclose=1e-10)
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=30, delr=10.0, delc=1.0, top=5.0, botm=[-5.0])
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD_0", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"mf6 failed in {ws}"
    return ws


def fresh(ws: Path):
    for f in ("answer.json", "answer_provenance.json", "trace.json", ".request.md"):
        (ws / f).unlink(missing_ok=True)
    A._ALL.clear()
    A._PENDING.clear()


def prov(ws):
    return json.loads((ws / "answer_provenance.json").read_text())


# ================================================================================================ cases
def case_record(root: Path):
    ws = gwf_model(root / "rec")
    fresh(ws)
    with quiet():
        h = A.head_at(ws, 55.0, 25.0, layer=1, time=6.0)
    check("record: head_at returns a float (a Reading)", isinstance(h, float) and isinstance(h, A.Reading))
    raw = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data(totim=5.0)[1, 2, 5]
    raw2 = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data(totim=7.0)[1, 2, 5]
    check("record: the value itself is unchanged", abs(h - 0.5 * (raw + raw2)) < 1e-9, f"{h} vs {0.5 * (raw + raw2)}")
    rd = h.refs[h.expr]
    check("record: 1-based cell (2, 3, 6), layer_index 1, layer 2", rd["cellid"] == [2, 3, 6] and rd["layer_index"] == 1
          and rd["layer"] == 2, str({k: rd.get(k) for k in ('cellid', 'layer', 'layer_index')}))
    check("record: cell centre x, y, z and top / bottom", rd["centre"] == [55.0, 25.0, -1.5] and rd["cell_top"] == -1.0
          and rd["cell_bot"] == -2.0, str(rd.get("centre")))
    check("record: time read and interpolation between saved records", rd["time"] == 6.0 and rd["time_records"] == [5.0, 7.0]
          and "interpolated" in rd["time_how"], str(rd.get("time_how")))
    with quiet():
        q = A.budget(ws, "WEL")
        hz1 = A.head_at(ws, 55.0, 25.0, z=-2.5)
        hz2 = A.head_at(ws, 55.0, 25.0, z=-3.5)
        s = A.drawdown(ws, 75.0, 25.0, t0=1.0, t1=11.0, layer=1)
        A.write_answer(ws, {"q_L_per_s": q * 1000 / 86400, "q2_L_per_s": float(q) * 1000.0 / 86400.0,
                            "h_mid_m": 0.5 * (hz1 + hz2), "dd_m": round(s, 4), "h_x55_m": h})
        try:                                                    # v2.7: a typed number is refused, nothing written
            A.write_answer(ws, {"typed_m": 3.25})
            refused = False
        except A.UntracedAnswer as e:
            refused = "note_provenance" in str(e)
    check("record: write_answer refuses a typed number (v2.7) and names note_provenance", refused)
    a = json.loads((ws / "answer.json").read_text())
    check("record: the refused key is not in answer.json", "typed_m" not in a, str(a))
    a["typed_m"] = 3.25                                         # typed into answer.json by hand
    (ws / "answer.json").write_text(json.dumps(a))
    d = prov(ws)
    k = d["keys"]
    check("record: conversion kept in expr (q * 1000 / 86400)", "* 1000.0" in k["q_L_per_s"]["expr"] and
          "/ 86400.0" in k["q_L_per_s"]["expr"], k["q_L_per_s"].get("expr"))
    check("record: float() dropped it, matched by the key unit m3/d -> L/s", "unit m3/d -> L/s" in
          k["q2_L_per_s"]["resolved"], k["q2_L_per_s"].get("resolved"))
    check("record: mean of two layers kept in expr", k["h_mid_m"]["expr"].count("r") >= 2 and "0.5" in k["h_mid_m"]["expr"],
          k["h_mid_m"].get("expr"))
    check("record: round() kept", k["dd_m"]["expr"].startswith("round("), k["dd_m"].get("expr"))
    ddr = next(iter(k["dd_m"]["readings"].values()))
    check("record: drawdown has both head readings as parts and t0 as reference", len(ddr.get("parts", [])) == 2 and
          ddr.get("time_reference") == 1.0 and ddr.get("time") == 11.0, str(ddr.get("time")))
    check("record: a typed number has no provenance", "typed_m" not in k or k["typed_m"]["resolved"] is None)
    check("record: paths are relative to WS", ddr["ws"] == "." and not Path(ddr["file"]).is_absolute(), ddr["file"])
    check("record: readings log kept", len(d["readings"]) >= 5, str(len(d["readings"])))
    res = run_check(ws)
    bad = [x for x in res["items"] if x["tag"] in ("FAIL", "WARN") and x.get("key") != "typed_m"]
    check("reread: every traced key re-reads to its answer", not bad and res["code"] == 0, str(bad)[:300])
    check("reread: the typed number is WARN missing", bool(tags(res, "WARN", "missing", "typed_m")))
    # the CLI: two processes, the printed value typed back
    fresh(ws)
    env = dict(os.environ, PYTHONNOUSERSITE="1")
    out = subprocess.run([PY, str(HERE / "answer.py"), "head", str(ws), "55", "25", "--layer", "1", "--time", "6"],
                         capture_output=True, text=True, env=env).stdout
    printed = out.split("]")[1].split()[0]
    subprocess.run([PY, str(HERE / "answer.py"), "write", str(ws), f"h_cli_m={printed}"], capture_output=True, env=env)
    k = prov(ws)["keys"]
    check("record: CLI head then write (two processes) matched by the printed digits",
          k.get("h_cli_m", {}).get("expr", "").startswith("round("), str(k.get("h_cli_m"))[:200])
    res = run_check(ws)
    check("reread: the CLI key passes", res["code"] == 0 and not tags(res, "WARN"), res["text"][-300:])


def case_reread(root: Path):
    ws = gwf_model(root / "rr")
    fresh(ws)
    with quiet():
        h = A.head_at(ws, 75.0, 25.0, layer=1)
        A.write_answer(ws, {"h_well_m": h})
    a = json.loads((ws / "answer.json").read_text())
    a["h_well_m"] = a["h_well_m"] + 0.25
    (ws / "answer.json").write_text(json.dumps(a))
    res = run_check(ws)
    check("reread: answer.json edited by hand is a FAIL", bool(tags(res, "FAIL", "reread")) and res["code"] == 1,
          res["text"][-300:])
    with quiet():
        rc = P.main([str(ws)])
    check("reread: exit code 1 on FAIL", rc == 1)
    fresh(ws)
    with quiet():
        h = A.head_at(ws, 75.0, 25.0, layer=1)
        A.write_answer(ws, {"h_well_m": h})
    gwf_model(ws, q=-40.0)                                              # rerun with another rate
    res = run_check(ws)
    f = tags(res, "FAIL", "reread")
    check("reread: a model rerun after the reading is a FAIL naming the changed output",
          bool(f) and "output changed" in f[0]["message"], res["text"][-300:])


def case_request(root: Path):
    ws = gwf_model(root / "req")
    fresh(ws)
    (ws / ".request.md").write_text(
        "A small model. Report the head in layer 2 at x = 55 m, y = 25 m after 6 days (key h_l2_m). Report the "
        "head 3.0 m below the surface (z = -3.0 m; interpolate linearly between the cell centres at -2.5 and "
        "-3.5 m) at x = 55 m, y = 25 m at t = 11 d (key h_z3_m). The well rate in L/s (key q_L_per_s).\n---\n"
        "When you are done, write `answer.json` with exactly these keys: `h_l2_m`, `h_z3_m`, `q_L_per_s`\n")
    with quiet():
        ok_l2 = A.head_at(ws, 55.0, 25.0, layer=1, time=6.0)
        a, b = A.head_at(ws, 55.0, 25.0, layer=2), A.head_at(ws, 55.0, 25.0, layer=3)
        q = A.budget(ws, "WEL")
        A.write_answer(ws, {"h_l2_m": ok_l2, "h_z3_m": 0.5 * (a + b), "q_L_per_s": q * 1000 / 86400,
                            "rise_m": 10.0 - ok_l2})
    res = run_check(ws)
    check("request: right layers, time, point and unit pass (a rise 10 - h under _m is no unit slip)",
          not tags(res, "WARN") and not tags(res, "FAIL"), res["text"][-500:])
    fresh(ws)
    (ws / ".request.md").write_text(
        "A small model. Report the head in layer 2 at x = 55 m, y = 25 m after 6 days (key h_l2_m). Report the "
        "head 3.0 m below the surface (z = -3.0 m; interpolate linearly between the cell centres at -2.5 and "
        "-3.5 m) at x = 55 m, y = 25 m at t = 11 d (key h_z3_m). The well rate in L/s (key q_L_per_s). The head "
        "at the observation point (35, 15) in layer 2 at t = 11 d (key h_obs_m).\n")
    with quiet():
        slip = A.head_at(ws, 55.0, 25.0, layer=2, time=6.0)                  # layer=2 taken as layer 2: one too deep
        a, b = A.head_at(ws, 55.0, 25.0, layer=3), A.head_at(ws, 55.0, 25.0, layer=4)   # MHT03: one too deep
        q = A.budget(ws, "WEL")
        far = A.head_at(ws, 65.0, 25.0, layer=1)
        A.write_answer(ws, {"h_l2_m": slip, "h_z3_m": 0.5 * (a + b), "q_L_per_s": float(q), "h_obs_m": far})
    res = run_check(ws)
    w = tags(res, "WARN", "layer", "h_l2_m")
    check("request: layer=2 (0-based) for 'layer 2' is WARN layer with the 0-based hint", bool(w) and "0-based" in
          w[0]["message"], res["text"][-400:])
    w = tags(res, "WARN", "layer", "h_z3_m")
    check("request: mean of the layers below z = -3.0 (MHT03 slip) is WARN layer", bool(w), res["text"][-400:])
    check("request: a rate in m3/d under ..._L_per_s is WARN unit", bool(tags(res, "WARN", "unit", "q_L_per_s")))
    check("request: a point in another cell is WARN point", bool(tags(res, "WARN", "point", "h_obs_m")))
    check("request: no FAIL (the values are what the output gives)", not tags(res, "FAIL"))
    # time: the last saved time instead of 'after 6 days'
    fresh(ws)
    (ws / ".request.md").write_text("Report the head in layer 2 at x = 55 m, y = 25 m after 6 days (key h_l2_m).\n")
    with quiet():
        A.write_answer(ws, {"h_l2_m": A.head_at(ws, 55.0, 25.0, layer=1)})
    res = run_check(ws)
    w = tags(res, "WARN", "time", "h_l2_m")
    check("request: last saved time for 'after 6 days' is WARN time", bool(w) and "t = 11" in w[0]["message"],
          res["text"][-300:])
    # trace.json answers it; --strict
    with quiet():
        rc = P.main([str(ws), "--strict"])
    check("request: --strict exits 1 on an unanswered WARN", rc == 1)
    (ws / "trace.json").write_text(json.dumps({"provenance:time:h_l2_m": "the request's 6 days count from the end "
                                                                         "of the steady period"}))
    res = run_check(ws)
    check("request: a trace.json line answers the WARN", not tags(res, "WARN") and bool(tags(res, "INFO", "time")),
          res["text"][-300:])
    with quiet():
        rc = P.main([str(ws), "--strict"])
    check("request: --strict passes once answered", rc == 0)


def case_hand(root: Path):
    ws = gwf_model(root / "hand")
    fresh(ws)
    (ws / ".request.md").write_text("Report the head at (55, 25) in layer 3 at t = 11 d (key h_hand_m) and the "
                                    "steady CHD inflow in m3/d at the end (key chd_m3_per_d).\n")
    hh = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data(totim=11.0)
    cb = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    chd = float(cb.get_data(text="CHD", totim=11.0)[0]["q"].sum())
    with quiet():
        A.note_provenance(ws, "h_hand_m", [dict(file="gwf.hds", variable="HEAD", cell=[3, 3, 6], time=11.0)],
                          unit="m", value=float(hh[2, 2, 5]))      # v2.7: note_provenance first, then write_answer
        A.note_provenance(ws, "chd_m3_per_d", [dict(file="gwf.cbc", variable="CHD", time=11.0)], unit="m3/d")
        A.write_answer(ws, {"h_hand_m": float(hh[2, 2, 5]), "chd_m3_per_d": chd})
    res = run_check(ws)
    check("hand: a cell of the head file and a CHD budget sum re-read and pass",
          res["code"] == 0 and not tags(res, "WARN"), res["text"][-400:])
    with quiet():
        hb = A.budget(ws, "CHD")
    check("hand: the hand CHD sum equals answer.budget", abs(hb - chd) < 1e-9, f"{hb} {chd}")
    with quiet():
        A.write_answer(ws, {"h_hand_m": float(hh[2, 2, 5])})             # write again: the hand entry is kept
    check("hand: write_answer keeps the hand entry for the same number", prov(ws)["keys"]["h_hand_m"].get("auto") is False)
    with quiet():
        A.note_provenance(ws, "h_hand_m", [dict(file="gwf.hds", variable="HEAD", cell=[4, 3, 6], time=11.0)], unit="m")
    res = run_check(ws)
    check("hand: a hand entry naming another cell than the answer is a FAIL", bool(tags(res, "FAIL", "reread", "h_hand_m")))
    a = json.loads((ws / "answer.json").read_text())
    a["h_hand_m"] = float(hh[3, 2, 5])
    (ws / "answer.json").write_text(json.dumps(a))
    res = run_check(ws)
    check("hand: the same read one layer deep for 'layer 3' is WARN layer (no FAIL)",
          bool(tags(res, "WARN", "layer", "h_hand_m")) and not tags(res, "FAIL"), res["text"][-300:])
    # a computed answer (a peak refined between saved steps): readings re-checked, the computation is a WARN
    h3 = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    reads = [dict(file="gwf.hds", variable="HEAD", cell=[2, 3, 8], time=t, value=float(h3.get_data(totim=t)[1, 2, 7]))
             for t in (5.0, 7.0, 9.0)]
    with quiet():
        A.note_provenance(ws, "h_min_fit_m", reads, computed="parabola through the three saved steps around the minimum")
        A.write_answer(ws, {"h_min_fit_m": 7.9})
    res = run_check(ws, keys=["h_min_fit_m"])
    check("hand: a computed entry is WARN computed (its readings re-read unchanged)",
          bool(tags(res, "WARN", "computed")) and not tags(res, "FAIL"), res["text"][-300:])
    reads[1]["value"] += 0.5
    with quiet():
        A.note_provenance(ws, "h_min_fit_m", reads, computed="parabola through the three saved steps around the minimum")
    res = run_check(ws, keys=["h_min_fit_m"])
    check("hand: a computed entry whose reading no longer matches the output is a FAIL", bool(tags(res, "FAIL", "reread")))


def case_transport(root: Path):
    ws = gwt_model(root / "gwt")
    fresh(ws)
    (ws / ".request.md").write_text("Report the concentration at x = 105 m after 50 days (key c_x105_50d_mg_per_L), the "
                                    "time it first reaches 1.0 mg/L there (key t_reach_d), the concentration of the "
                                    "pumped water at 100 days (key c_pumped_mg_per_L) and its peak (key c_peak_mg_per_L).\n")
    with quiet():
        c = A.conc_at(ws, 105.0, 0.5, time=50.0)
        tr = A.time_to(ws, 105.0, 0.5, 1.0, what="conc")
        cp = A.pumped(ws, "WEL_0", time=100.0)
        ts, vs = A.pumped_series(ws, "WEL_0")
        A.write_answer(ws, {"c_x105_50d_mg_per_L": c, "t_reach_d": tr, "c_pumped_mg_per_L": cp,
                            "c_peak_mg_per_L": float(np.nanmax(vs))})
    k = prov(ws)["keys"]
    check("transport: pumped records the flow-weighted aggregation", "flow-weighted" in
          next(iter(k["c_pumped_mg_per_L"]["readings"].values())).get("aggregation", ""))
    check("transport: the peak of pumped_series is matched to a series element",
          "_e" in (k["c_peak_mg_per_L"].get("expr") or ""), str(k["c_peak_mg_per_L"].get("expr")))
    res = run_check(ws)
    check("transport: conc_at, time_to, pumped and the series peak re-read and pass", res["code"] == 0 and not
          tags(res, "WARN"), res["text"][-500:])


def case_parse(root: Path):
    ku = {k: A._key_unit(k) for k in ("q_m3_per_d", "temp_180d_C", "max_daily_mean_flow_m3s", "lake_stage_m",
                                      "wellfield_nitrate_25yr_mg_per_L_as_NO3", "capture_fraction", "frac_well_A",
                                      "outlet_flow_cfs", "Q_total_gpm", "road_salt_share_20yr_percent",
                                      "q_out_5min_L_per_s_per_m", "time_of_peak_h", "n_shutdowns")}
    want = {"q_m3_per_d": "m3/d", "temp_180d_C": "C", "max_daily_mean_flow_m3s": "m3/s", "lake_stage_m": "m",
            "wellfield_nitrate_25yr_mg_per_L_as_NO3": "mg/L", "capture_fraction": None, "frac_well_A": None,
            "outlet_flow_cfs": "cfs", "Q_total_gpm": "gpm", "road_salt_share_20yr_percent": "%",
            "q_out_5min_L_per_s_per_m": "L/s/m", "time_of_peak_h": "h", "n_shutdowns": None}
    check("parse: key units", ku == want, str({k: v for k, v in ku.items() if want[k] != v}))
    mht03 = ("Use TVD advection and 180 time steps of 1 d.\n\nReport after 180 days the pit (lake) temperature and the "
             "ground temperature below the centre of the pit, 3 m below the pit floor (z = -15 m; interpolate "
             "linearly between the cell centres at -14.5 and -15.5 m in the central column). Write answer.json with "
             "the keys pit_temp_180d_C and ground_temp_3m_below_floor_180d_C (degC).")
    t = P.targets(mht03, "ground_temp_3m_below_floor_180d_C", ["pit_temp_180d_C", "ground_temp_3m_below_floor_180d_C"])
    check("parse: MHT03 z = -15 (and the centres) and 180 d; 1-d time steps left out",
          -15.0 in t["zs"] and any(x["value"] == 180 and x["unit"] == "d" for x in t["times"]) and
          not any(x["value"] == 1 for x in t["times"]), str({k: t[k] for k in ("zs", "times")}))
    efl02 = ("Head before pumping is uniform. Report the drawdown at the observation well, in metres, at 1 day "
             "(key s_obs_1d_m) and at 10 days (key s_obs_10d_m) after pumping starts.")
    t1 = P.targets(efl02, "s_obs_1d_m", ["s_obs_1d_m", "s_obs_10d_m"])
    t2 = P.targets(efl02, "s_obs_10d_m", ["s_obs_1d_m", "s_obs_10d_m"])
    check("parse: EFL02 own segments: 1 d and 10 d", {x["value"] for x in t1["times"]} == {1.0} and
          {x["value"] for x in t2["times"]} == {10.0}, f"{t1['times']} | {t2['times']}")
    mfl01 = ("Report the steady heads in the sandstone at monitoring well MW-W (1225, 1425) (key h_obsW_m) and MW-E "
             "(2025, 575) (key h_obsE_m), in metres, taken as the head of the layer-2 cell containing each point.")
    tw = P.targets(mfl01, "h_obsW_m", ["h_obsW_m", "h_obsE_m"])
    te = P.targets(mfl01, "h_obsE_m", ["h_obsW_m", "h_obsE_m"])
    check("parse: MFL01 each key its own point; layer 2 from the shared tail",
          tw["points"] == [(1225.0, 1425.0)] and te["points"] == [(2025.0, 575.0)] and te["layers"] == [2],
          f"{tw['points']} {te['points']} {te['layers']}")
    etr05 = ("What are the steady-state nitrate concentrations at well A (x = 150 m, y = 0) and well B (x = 100 m, "
             "y = 10 m)? Report answer.json with keys no3_wellA_mg_per_L and no3_wellB_mg_per_L (mg/L as NO3).")
    ta = P.targets(etr05, "no3_wellA_mg_per_L", ["no3_wellA_mg_per_L", "no3_wellB_mg_per_L"])
    check("parse: ETR05 named wells with x =, y = are points; steady", (150.0, 0.0) in ta["points"] and ta["steady"],
          str(ta["points"]))
    msp01 = ("Use years of 365.25 days. Report toe_distance_m: the distance inland from the sea face (x = 300 m) to "
             "where the 17.5 g/L isochlor meets the aquifer base; and inland_head_m: the head at the inland boundary "
             "at mid-depth (mean of the two first-column cells centred at -24.5 m and -25.5 m).")
    ks = ["toe_distance_m", "inland_head_m"]
    t1, t2 = P.targets(msp01, "inland_head_m", ks), P.targets(msp01, "toe_distance_m", ks)
    check("parse: 'KEY: description' style: the other key's x = 300 is not this key's; 365.25 days is no time",
          not t1["xs"] and t2["xs"] == [300.0] and not t1["times"] and not t2["times"], f"{t1['xs']} {t2['xs']} "
          f"{t1['times']}")
    eht03 = ("The mat lies in layer 21 (5.00-5.25 m depth). Report the steady temperature of the mat layer (layer 21). "
             "Write answer.json with the key mat_layer_temp_steady_C (degC).")
    t3 = P.targets(eht03, "mat_layer_temp_steady_C", ["mat_layer_temp_steady_C"])
    check("parse: 'with the key K' listing takes the sentence before (layer 21)", t3["layers"] == [21], str(t3["layers"]))
    efl05 = ("Set up a model (river bank represented by a fixed-head cell centred at x = 0) and report the head rise "
             "above 10.0 m at a piezometer 1000 m from the river at t = 2 days (key rise_2d_m).")
    t4 = P.targets(efl05, "rise_2d_m", ["rise_2d_m"])
    check("parse: a boundary 'centred at x = 0' before 'report' is not the point asked for", not t4["xs"], str(t4["xs"]))


def spinup_model(ws: Path):
    """gwf_model's grid (3 layers) with two 1-day steady periods and a 10-day transient period (5 steps); the well
    pumps in period 3."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=3, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0), (10.0, 5, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=5, ncol=10, delr=10.0, delc=10.0, top=0.0, botm=[-1.0, -2.0, -3.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, k33=0.5)
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-4, steady_state={0: True, 1: True}, transient={2: True})
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, i, 0), 10.0] for k in range(3) for i in range(5)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={2: [[(1, 2, 7), -20.0]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"mf6 failed in {ws}"
    return ws


def case_spinup(root: Path):
    ws = spinup_model(root / "spinup" / "model")
    top = ws.parent
    fresh(ws)
    req = "Two steady days, then the well pumps. Report the head in layer 2 at x = 55 m, y = 25 m after 10 days " \
          "(key h_m).\n"
    with quiet():
        A.write_answer(ws, {"h_m": A.head_at(ws, 55.0, 25.0, layer=1)})          # the last saved time: t = 12 d
    res = run_check(ws, request_text=req)
    check("spinup: '10 days' read at t = 12 d (after 2 steady days) is no time WARN",
          not tags(res, "WARN", "time") and not tags(res, "FAIL"), res["text"][-400:])
    fresh(ws)
    with quiet():
        A.write_answer(ws, {"h_m": A.head_at(ws, 55.0, 25.0, layer=1, time=6.0)})
    res = run_check(ws, request_text=req)
    check("spinup: '10 days' read at t = 6 d is still a WARN time", bool(tags(res, "WARN", "time", "h_m")),
          res["text"][-300:])
    fresh(ws)                                             # the provenance next to the model, answer.json above it
    with quiet():
        A.write_answer(ws, {"h_m": A.head_at(ws, 55.0, 25.0, layer=1)})
    shutil.copy2(ws / "answer.json", top / "answer.json")
    (top / "answer_provenance.json").unlink(missing_ok=True)
    res = run_check(top, request_text=req, prov_file=ws / "answer_provenance.json")
    check("spinup: provenance next to the model (prov_file) re-reads equal from WS",
          res["keys"].get("h_m", {}).get("status") == "ok" and not tags(res, "WARN") and not tags(res, "FAIL"),
          res["text"][-400:])


def case_limits(root: Path):
    ws = root / "limits"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="SECONDS", nper=1, perioddata=[(10800.0, 3, 1.0)])
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=5, ncol=10, delr=10.0, delc=10.0, top=0.0, botm=[-10.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=1e-4)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 0.0] for i in range(5)])
    flopy.mf6.ModflowGwfmaw(gwf, head_filerecord="gwf.maw.hds", packagedata=[(0, 0.1, -10.0, 0.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (0, 2, 7), 0.0, -10.0, 0.0, 0.0)],
                            perioddata={0: [(0, "rate", -1e-4)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    req = "Report the water level in the well at (35, 15) at t = 3 h (key h_well_m).\n"
    tg = P.targets(req, "h_well_m", ["h_well_m"])

    def cmp(rd, **kw):
        notes = []
        out = P.compare("h_well_m", dict({"value": 1.0, "expr": "r1", "readings": {"r1": rd}}, **kw), tg, ws, notes)
        return {a for a, _ in out}, notes
    a, n = cmp({"file": "gwf.maw.hds", "variable": "HEAD", "node": 1, "time": 10800.0})
    check("limits: a MAW head-file reading is not compared with the request's point (INFO)",
          "point" not in a and "layer" not in a and any("MAW" in x for x in n), f"{a} {n}")
    a, n = cmp({"file": "gwf.hds", "variable": "HEAD", "cell": [1, 4, 9], "time": 10800.0})
    check("limits: a cell of the head file at another point still WARNs point", "point" in a, f"{a} {n}")
    a, n = cmp({"file": "gwf.lst", "variable": "MAW", "time": 10800.0})
    check("limits: a model in seconds: 't = 3 h' read at 10800 s is no time WARN (also for a listing file)",
          "time" not in a, f"{a} {n}")
    a, n = cmp({"file": "gwf.lst", "variable": "MAW", "time": 3600.0})
    check("limits: ... read at 3600 s still WARNs time", "time" in a, f"{a} {n}")
    a, n = cmp({"file": "gwf.lst", "variable": "MAW", "time": 3600.0}, computed="maximum over the run of the level")
    check("limits: a computed value that fixes no single time: its time is not compared (INFO)",
          "time" not in a and any("no single time" in x for x in n), f"{a} {n}")
    a, n = cmp({"file": "gwf.lst", "variable": "MAW", "time": 3600.0}, computed="linear in x between two cells")
    check("limits: a computed value at one wrong time still WARNs time", "time" in a, f"{a} {n}")


def case_fields(root: Path):
    ws = root / "fields"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=5, ncol=5, delr=10.0, delc=10.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    chd = [[(0, i, j), 10.0 - 0.2 * j - 0.1 * i] for i in range(5) for j in range(5) if i in (0, 4) or j in (0, 4)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"mf6 failed in {ws}"
    cb = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    sp = cb.get_data(text="DATA-SPDIS")[-1]
    row = sp[sp["node"] == 13][0]                                   # cell (1, 3, 3), 1-based: node 13
    qx, qy = float(row["qx"]), float(row["qy"])
    check("fields: the model has a non-zero qx and qy in the centre", abs(qx) > 1e-6 and abs(qy) > 1e-6, f"{qx} {qy}")
    rd = dict(file="gwf.cbc", variable="DATA-SPDIS", cell=[1, 3, 3])

    def run(answers, entries):
        fresh(ws)
        with quiet():
            for k, reads in entries.items():
                A.note_provenance(ws, k, reads, unit="m/d")
            A.write_answer(ws, answers)
        return run_check(ws)
    res = run({"qx_m_per_d": qx, "qy_m_per_d": round(qy, 6)},
              {"qx_m_per_d": [dict(rd, part="qx")], "qy_m_per_d": [dict(rd, part="qy")]})
    check("fields: part qx / qy re-read that component and pass", res["code"] == 0 and not tags(res, "WARN")
          and res["keys"]["qx_m_per_d"]["status"] == "ok", res["text"][-400:])
    res = run({"qx_m_per_d": qx, "qy_m_per_d": qy}, {"qx_m_per_d": [dict(rd)], "qy_m_per_d": [dict(rd, value=qy)]})
    check("fields: without part, the key passes when one component gives the answer (EFL03)",
          res["code"] == 0 and not tags(res, "WARN") and "field qy" in res["text"], res["text"][-400:])
    res = run({"qx_m_per_d": qy}, {"qx_m_per_d": [dict(rd, part="qx")]})
    check("fields: part qx for an answer that is qy is a FAIL (re-read, value differs)",
          bool(tags(res, "FAIL", "reread", "qx_m_per_d")), res["text"][-300:])
    res = run({"qx_m_per_d": qx * 3.0}, {"qx_m_per_d": [dict(rd)]})
    w = tags(res, "WARN", "reread", "qx_m_per_d")
    check("fields: without part and no component equal: WARN reread naming the fields, no FAIL",
          bool(w) and not tags(res, "FAIL") and "part" in w[0]["message"] and "qx" in w[0]["message"],
          res["text"][-300:])
    res = run({"qx_m_per_d": qx}, {"qx_m_per_d": [dict(rd, part="vx")]})
    check("fields: an unknown field is WARN reread, no FAIL",
          bool(tags(res, "WARN", "reread")) and not tags(res, "FAIL"), res["text"][-300:])
    res = run({"q_m3_per_d": 1.0}, {"q_m3_per_d": [dict(file="gwf.cbc", variable="FLOW-JA-FACE", cell=[1, 3, 3])]})
    check("fields: FLOW-JA-FACE by cell (one flow per connection) that differs is WARN reread, no FAIL",
          bool(tags(res, "WARN", "reread")) and not tags(res, "FAIL"), res["text"][-300:])
    with quiet():
        fj = P.reread(dict(file="gwf.cbc", variable="FLOW-JA-FACE", cell=[1, 3, 3]), ws)
    res = run({"q_m3_per_d": fj.options[0][1]},
              {"q_m3_per_d": [dict(file="gwf.cbc", variable="FLOW-JA-FACE", cell=[1, 3, 3])]})
    check("fields: FLOW-JA-FACE by cell whose re-read gives the answer passes (as v2.6.1)",
          res["code"] == 0 and not tags(res, "WARN"), res["text"][-300:])
    res = run({"h_m": 1.0}, {"h_m": [dict(file="gwf.hds", variable="HEAD", cell=[1, 3, 3, 3])]})
    check("fields: a re-read that raises (cell id that fits no grid) is an ERROR line, no FAIL or WARN",
          bool(tags(res, "ERROR")) and not tags(res, "FAIL") and not tags(res, "WARN"), res["text"][-300:])
    res = run({"q_m3_per_d": 1.0}, {"q_m3_per_d": [dict(file="gwf.cbc", variable="RCH", cell=[1, 3, 3])]})
    check("fields: a record not in the file is WARN reread, no FAIL",
          bool(tags(res, "WARN", "reread")) and not tags(res, "FAIL"), res["text"][-300:])
    res = run({"qx_m_per_d": qx}, {"qx_m_per_d": [dict(rd, file="gone/gwf.cbc", part="qx")]})
    check("fields: a folder that is gone is WARN reread, no FAIL",
          bool(tags(res, "WARN", "reread")) and not tags(res, "FAIL"), res["text"][-300:])
    sat = float(cb.get_data(text="DATA-SAT")[-1]["sat"][12])
    res = run({"sat_center": sat}, {"sat_center": [dict(file="gwf.cbc", variable="DATA-SAT", cell=[1, 3, 3])]})
    check("fields: DATA-SAT without part reads its one field", res["code"] == 0 and not tags(res, "WARN"),
          res["text"][-300:])
    chd_q = float(cb.get_data(text="CHD")[-1]["q"].sum())
    res = run({"chd_m3_per_d": chd_q + 1.0}, {"chd_m3_per_d": [dict(file="gwf.cbc", variable="CHD")]})
    check("fields: a CHD sum typed wrong stays a FAIL", bool(tags(res, "FAIL", "reread")), res["text"][-300:])


CASES = {"parse": case_parse, "record": case_record, "reread": case_reread, "request": case_request,
         "hand": case_hand, "transport": case_transport, "spinup": case_spinup, "limits": case_limits,
         "fields": case_fields}


def main(argv=None) -> int:
    global EXE
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe")
    ap.add_argument("--keep", type=Path)
    ap.add_argument("--only", default=",".join(CASES))
    a = ap.parse_args(argv)
    EXE = find_exe(a.exe)
    root = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_provenance_"))
    root.mkdir(parents=True, exist_ok=True)
    print(f"flopy {flopy.__version__}, mf6 {EXE}, workspaces {root}")
    try:
        for name in a.only.split(","):
            print(f"== {name}", flush=True)
            try:
                CASES[name](root)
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


# pytest entry points (python -m pytest skills_v2/tools/test_provenance.py)
def _with_root(fn):
    def run(tmp_path):
        global EXE
        EXE = EXE or find_exe()
        RESULTS.clear()
        fn(tmp_path)
        bad = [f"{n}: {d}" for n, ok, d in RESULTS if not ok]
        assert not bad, bad
    run.__name__ = fn.__name__
    return run


for _n, _f in CASES.items():
    globals()[f"test_{_n}"] = _with_root(_f)


if __name__ == "__main__":
    sys.exit(main())
