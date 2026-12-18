"""Tests of the v2.7 changes (no model call: the estimator's `claude` is a fake script; small flopy models; MF6 6.8.1;
about 30 s).

  estparse   estimator._parse: a fenced JSON reply, a bare number, a number as text, a missing key (null with why),
             no JSON at all (ValueError); request_body drops the answer.json trailer (same hash with or without)
  estget     estimator.get with FINISH_GATE_CLAUDE_BIN = a fake CLI: the call gets only the request and the keys on
             stdin, with --tools "" --safe-mode --no-session-persistence and the pinned model, in an empty folder;
             the answer is cached in WS (a second get does not call); a shared cache folder is read; mode off / cache;
             a failed call (is_error, a time-out, no JSON) is source "unavailable" with the error, never an exception
  estitems   finish_gate.estimator_items: outside x3 -> a blocking item "estimate:<key>" with the value and method;
             answered in trace.json -> a note; within -> counted; null and "no change" -> notes; unavailable -> INFO
  refuse     answer.write_answer refuses (UntracedAnswer, nothing written) a typed number, names note_provenance;
             note_provenance first, then write_answer: accepted; a Reading and arithmetic on it: accepted; a float()
             of a reading (matched in the log): accepted; a computed entry without readings (search.py): accepted
  template   write_answer writes WS/placement.json as a template of the request's features (location / package
             empty) when there is none; none when the request names no feature; an existing file is kept;
             placement_statement treats the template's entries as unfilled
  short      finish_gate.short_text keeps the FAIL lines, the summary, the trace.json keys still to answer and
             names the report file; drops INFO lines, notes, passing checks and silent-option notes
  provvalue  a key whose provenance entry is gone but whose value equals a logged reading: answer_provenance names
             that reading's simulation; choose_sims with incomplete provenance takes no newer side run of the same
             kind as a source (v2.7), but does take a simulation of another kind
  search     search.find_limit with answer_key writes answer.json under v2.7 (the searched input noted as computed)

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_v27.py [--exe .bin/mf6] [--keep DIR] [--only a,b]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_v27.py
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import stat
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("FINISH_GATE_ESTIMATOR", "off")

import flopy  # noqa: E402

import answer as A  # noqa: E402
import converge as C  # noqa: E402
import estimator as ES  # noqa: E402
import finish_gate as FG  # noqa: E402
import placement_statement as PS  # noqa: E402

EXE = None
FAILS, CHECKS = [], [0]
REQ = ("A confined sandy aquifer, 25 m thick, has a hydraulic conductivity of 20 m/d. A well in its centre pumps "
       "2000 m3/d.\n\n---\nWhen you are done, write `answer.json` in your working directory with exactly these keys\n"
       "(numbers in the units the key names state; JSON numbers, not strings):\n\n- `h`\n\nCompute every value from "
       "MODFLOW 6 output written by your own model run.\n")


def check(ok, what: str):
    CHECKS[0] += 1
    if not ok:
        FAILS.append(what)
        print(f"    FAILED: {what}")
    else:
        print(f"  ok   {what}")


def pumping_model(ws: Path, q: float = -2000.0):
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-9, rcloserecord=[1e-7, "strict"])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=21, ncol=21, delr=50.0, delc=50.0, top=0.0, botm=-25.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, j), 10.0) for i in range(21) for j in (0, 20)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 10, 10), q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"{ws} did not run"


def fake_cli(folder: Path, reply: str | None, sleep: float = 0.0, is_error: bool = False, raw: str | None = None):
    """A fake `claude` executable: records argv, stdin and cwd in folder/calls.jsonl and prints a CLI JSON result."""
    folder.mkdir(parents=True, exist_ok=True)
    exe = folder / "claude"
    body = raw if raw is not None else json.dumps({"type": "result", "is_error": is_error, "result": reply,
                                                   "total_cost_usd": 0.0123, "duration_ms": 1000})
    exe.write_text(f"""#!{sys.executable}
import json, os, sys, time
inp = sys.stdin.read()
with open({str(folder / 'calls.jsonl')!r}, "a") as f:
    f.write(json.dumps({{"argv": sys.argv[1:], "stdin": inp, "cwd": os.getcwd(), "files": os.listdir(".")}}) + "\\n")
time.sleep({sleep})
sys.stdout.write({body!r})
""")
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return exe


def calls(folder: Path) -> list:
    f = folder / "calls.jsonl"
    return [json.loads(x) for x in f.read_text().splitlines()] if f.is_file() else []


# ------------------------------------------------------------------------------------------------ tests
def test_estparse(root):
    r = ES._parse('```json\n{"a_m": {"estimate": 2.5, "method": "Thiem"}, "b_d": 7}\n```', ["a_m", "b_d", "c"])
    check(r["a_m"]["estimate"] == 2.5 and r["b_d"]["estimate"] == 7.0 and r["c"]["estimate"] is None
          and r["c"].get("why"), f"estparse: fenced JSON, a bare number, a missing key -> null with why: {r}")
    r = ES._parse('Here: {"a_m": {"estimate": "3.5", "method": "x"}} done', ["a_m"])
    check(r["a_m"]["estimate"] == 3.5, f"estparse: a number as text, prose around the object: {r}")
    try:
        ES._parse("I cannot estimate this.", ["a_m"])
        ok = False
    except ValueError:
        ok = True
    check(ok, "estparse: no JSON object -> ValueError")
    body = REQ.split("\n\n---\n")[0]
    check(ES.request_body(REQ) == body and ES.cache_hash(REQ, ["h"], "m") == ES.cache_hash(body, ["h"], "m")
          and ES.cache_hash(REQ, ["h"], "m") != ES.cache_hash(REQ, ["h", "q"], "m"),
          "estparse: the answer.json trailer is dropped (same hash with or without it); other keys, other hash")


def test_estget(root):
    ws = root / "estget"
    ws.mkdir(parents=True, exist_ok=True)
    fk = root / "fake_ok"
    exe = fake_cli(fk, json.dumps({"h": {"estimate": 8.0, "method": "Thiem", "inputs": {"Q": "2000 m3/d"}}}))
    old = os.environ.get("FINISH_GATE_CLAUDE_BIN")
    os.environ["FINISH_GATE_CLAUDE_BIN"] = str(exe)
    try:
        r = ES.get(ws, REQ, ["h"], mode="on")
        c = calls(fk)
        check(r["source"] == "call" and r["estimates"]["h"]["estimate"] == 8.0 and r["cost_usd"] == 0.0123
              and len(c) == 1, f"estget: one call, its estimate and cost: {r}")
        a = c[0]["argv"] if c else []
        check(a[:1] == ["-p"] and "--safe-mode" in a and "--no-session-persistence" in a
              and a[a.index("--tools") + 1] == "" and a[a.index("--model") + 1] == ES.DEFAULT_MODEL
              and "--system-prompt" in a, f"estget: the call has no tools, no hooks, no session file, the pinned "
              f"model: {a[:12]}")
        st = c[0]["stdin"] if c else ""
        check("hydraulic conductivity of 20 m/d" in st and "- h" in st and "answer.json" not in st
              and str(ws) not in st and c[0]["files"] == [],
              f"estget: stdin holds only the request and the keys, the call runs in an empty folder: {st[-200:]}")
        r2 = ES.get(ws, REQ, ["h"], mode="on")
        check(r2["source"] == "cache" and len(calls(fk)) == 1 and (ws / ES.CACHE_FILE).is_file(),
              f"estget: the second get is from WS/{ES.CACHE_FILE}, no call: {r2['source']}")
        r3 = ES.get(ws, REQ, ["h"], model="claude-other-1", mode="cache")
        check(r3["source"] == "unavailable" and "not in the cache" in r3["error"] and len(calls(fk)) == 1,
              f"estget: mode cache never calls; another model is another hash: {r3}")
        sh = root / "shared"
        sh.mkdir(exist_ok=True)
        ws2 = root / "estget2"
        ws2.mkdir(exist_ok=True)
        os.environ["FINISH_GATE_ESTIMATOR_CACHE"] = str(sh)
        r4 = ES.get(ws2, REQ, ["h"], mode="on")                      # a call, written to both caches
        ws3 = root / "estget3"
        ws3.mkdir(exist_ok=True)
        r5 = ES.get(ws3, REQ, ["h"], mode="cache")
        check(r4["source"] == "call" and r5["source"] == "shared cache" and r5["estimates"]["h"]["estimate"] == 8.0,
              f"estget: the shared cache folder is written and read: {r4['source']} {r5['source']}")
        os.environ.pop("FINISH_GATE_ESTIMATOR_CACHE", None)
        check(ES.get(ws3, REQ, ["h"], mode="off")["source"] == "off", "estget: mode off")
        for name, kw, want in (("is_error", dict(reply="overloaded", is_error=True), "the call failed"),
                               ("timeout", dict(reply="{}", sleep=5.0), "timed out"),
                               ("nojson", dict(reply=None, raw="Not logged in"), "no JSON"),
                               ("noobject", dict(reply="I would rather not."), "no JSON object")):
            exe2 = fake_cli(root / f"fake_{name}", **kw)
            os.environ["FINISH_GATE_CLAUDE_BIN"] = str(exe2)
            w = root / f"estget_{name}"
            w.mkdir(exist_ok=True)
            r = ES.get(w, REQ, ["h"], mode="on", timeout=2.0)
            check(r["source"] == "unavailable" and want in r["error"] and not (w / ES.CACHE_FILE).exists(),
                  f"estget: a failed call ({name}) is unavailable with the error, nothing cached: {r['error'][:100]}")
    finally:
        if old is None:
            os.environ.pop("FINISH_GATE_CLAUDE_BIN", None)
        else:
            os.environ["FINISH_GATE_CLAUDE_BIN"] = old


def _job(res, keys=("h",)):
    import threading
    th = threading.Thread(target=lambda: None)
    th.start()
    th.join()
    return {"thread": th, "box": {"res": res}, "keys": list(keys)}


def test_estitems(root):
    ws = root / "estitems"
    ws.mkdir(parents=True, exist_ok=True)
    (ws / "answer.json").write_text(json.dumps({"h": 8.6, "q": 5.0, "t": 3.0, "z": 10.4}))
    est = {"h": {"estimate": 0.5, "method": "Thiem"}, "q": {"estimate": 4.0, "method": "Darcy"},
           "t": {"estimate": None, "why": "needs the model"}, "z": {"estimate": 10.0, "relative_to": 10.0}}
    res = {"source": "call", "model": "m", "cost_usd": 0.02, "seconds": 9.0, "error": "", "estimates": est}
    o = FG.estimator_items(ws, ["h", "q", "t", "z"], _job(res, ["h", "q", "t", "z"]), {})
    it = o["items"]
    check(len(it) == 1 and "estimate: h: model 8.6, independent estimate 0.5 (Thiem)" in it[0]["text"]
          and it[0]["keys"][0][0] == "estimate:h" and o["report"]["flagged"] == ["h"] and o["report"]["within"] == 1,
          f"estitems: outside x3 -> an item with its key, value and method; within counted: {it} {o['report']}")
    check("1 within the band, 1 outside, 2 without an estimate (INFO)" in o["line"] and "$0.020" in o["line"]
          and any("no independent estimate" in n for n in o["notes"])
          and any("is no change" in n for n in o["notes"]), f"estitems: the line and the notes: {o['line']} {o['notes']}")
    o = FG.estimator_items(ws, ["h"], _job(res), {"estimate:h": "the estimate is the drawdown, not the head"})
    check(not o["items"] and any("answered in trace.json" in n for n in o["notes"]),
          f"estitems: answered in trace.json -> a note: {o['notes']}")
    o = FG.estimator_items(ws, ["h"], _job({"source": "unavailable", "error": "timed out after 120 s",
                                            "estimates": {}}), {})
    check(not o["items"] and "not available (timed out after 120 s) (INFO, never blocking)" in o["line"],
          f"estitems: a failed call is INFO: {o['line']}")
    o = FG.estimator_items(ws, ["h"], None, {})
    check(not o["items"] and "not available" in o["line"], f"estitems: no request -> INFO: {o['line']}")


def test_refuse(root):
    ws = root / "refuse"
    pumping_model(ws)
    with A._quiet():
        h = A.head_at(ws, 525.0, 525.0)
    try:
        A.write_answer(ws, {"h_typed": 9.123})
        ok = False
    except A.UntracedAnswer as e:
        ok = "note_provenance" in str(e) and "h_typed" in str(e)
    check(ok and not (ws / "answer.json").exists(), "refuse: a typed number is refused, nothing written")
    with A._quiet():
        A.write_answer(ws, {"h": h, "dd": 10.0 - h, "hf": float(h)})
    a = json.loads((ws / "answer.json").read_text())
    check(set(a) == {"h", "dd", "hf"}, f"refuse: a Reading, arithmetic on it, and float() of it are accepted: {a}")
    hb = float(flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()[0, 10, 9])
    try:
        A.write_answer(ws, {"h_hand": hb + 1e-3})
        ok = False
    except A.UntracedAnswer:
        ok = True
    check(ok, "refuse: a number read by flopy (no entry, no matching reading) is refused")
    with A._quiet():
        A.note_provenance(ws, "h_hand", [dict(file="gwf.hds", variable="HEAD", cell=[1, 11, 10])], unit="m",
                          value=hb + 1e-3)
        A.write_answer(ws, {"h_hand": hb + 1e-3})
        A.note_provenance(ws, "q_fit", [], computed="search over the rate (the searched input)", value=1234.5)
        A.write_answer(ws, {"q_fit": 1234.5})
    a = json.loads((ws / "answer.json").read_text())
    pv = json.loads((ws / A.PROV_FILE).read_text())["keys"]
    check(a.get("h_hand") == hb + 1e-3 and pv["h_hand"].get("auto") is False and a.get("q_fit") == 1234.5
          and pv["q_fit"].get("computed"), "refuse: note_provenance first, then write_answer: accepted, entry kept "
          "(also a computed entry without readings)")


def test_template(root):
    ws = root / "template"
    pumping_model(ws)
    (ws / ".request.md").write_text(REQ)
    with A._quiet():
        A.write_answer(ws, {"h": A.head_at(ws, 525.0, 525.0)})
    t = json.loads((ws / "placement.json").read_text())
    f = t.get("features") or []
    check([x["name"] for x in f] == ["well"] and f[0]["location"] == "" and f[0]["package"] == ""
          and "pumps 2000" in f[0]["request"] and "TEMPLATE" in t.get("note", ""),
          f"template: written with the request's feature and its sentence, location / package empty: {t}")
    check(PS.unfilled(f[0]) and not PS.unfilled({"name": "well", "location": {"point": [525, 525]},
                                                 "package": "WEL"}), "template: placement_statement.unfilled")
    res = PS.check(ws)
    check(res.get("unfilled") == ["well"], f"template: placement_statement lists the unfilled entry: "
          f"{res.get('unfilled')}")
    (ws / "placement.json").write_text(json.dumps({"features": [{"name": "well", "location": {"point": [525, 525]},
                                                                 "package": "WEL"}]}))
    with A._quiet():
        A.write_answer(ws, {"h": A.head_at(ws, 525.0, 525.0)})
    check("TEMPLATE" not in (ws / "placement.json").read_text(), "template: an existing placement.json is kept")
    ws2 = root / "template_none"
    pumping_model(ws2)
    (ws2 / ".request.md").write_text("Report the head at the centre of the aquifer (key h).\n")
    with A._quiet():
        A.write_answer(ws2, {"h": A.head_at(ws2, 525.0, 525.0)})
    check(not (ws2 / "placement.json").exists(), "template: none when the request names no feature")
    ws3 = root / "template_noreq"
    pumping_model(ws3)
    with A._quiet():
        A.write_answer(ws3, {"h": A.head_at(ws3, 525.0, 525.0)})
    check(not (ws3 / "placement.json").exists(), "template: none without a request")


def test_short(root):
    text = "\n".join([
        "finish_gate /x/ws",
        "  answer.json: OK (1 keys: h=8.6)",
        "  sim . (answer source): ok (0 FAIL, 0 WARN)",
        "  estimate (independent estimator m, called, 9 s, $0.020): 1 key(s) compared: 0 within the band, 1 outside",
        "  silent options (information on options in effect, never blocking):",
        "    [INFO] silent option gwf-npf (gwf.npf): REWET is not set",
        "[WARN] side run b: mfsim.lst missing",
        "[FAIL] estimate: h: model 8.6, independent estimate 0.5 (Thiem): ... -> WARN not answered",
        "[FAIL] statement: placement.json has 1 unfilled template entry (well)",
        "  ... 3 more blocking items (run finish_gate.py WS for the full list)",
        "finish_gate: FAIL (2 FAIL, 1 WARN; 12 s) -> fix each FAIL",
        "trace.json: to keep a flagged item as it is, give its key and a one-line reason in /x/ws/trace.json:",
        '  "estimate:h": "<why>"   <- blocks until fixed or answered',
        '  "statement:placement": "<the request places no features>"   <- blocks until fixed or answered',
    ])
    s = FG.short_text(text, Path("/x/ws") / FG.REPORT_FILE)
    keep = ["finish_gate /x/ws", "[FAIL] estimate: h", "[FAIL] statement: placement.json", "3 more blocking items",
            "finish_gate: FAIL", "trace.json: to keep", '"estimate:h"', '"statement:placement"', FG.REPORT_FILE]
    drop = ["answer.json: OK", "sim . (answer source)", "[INFO]", "silent options", "[WARN] side run",
            "estimate (independent"]
    check(all(k in s for k in keep) and not any(d in s for d in drop) and len(s) < len(text),
          f"short: blocking lines, summary, keys and the report file kept; the rest dropped:\n{s}")


def test_provvalue(root):
    ws = root / "provvalue"
    pumping_model(ws / "a")
    with A._quiet():
        h = A.head_at(ws / "a", 525.0, 525.0)               # logged in a/answer_provenance.json "readings"
    A._flush_all()                                           # as at the end of the solver's script
    (ws / "answer.json").write_text(json.dumps({"h": float(h)}))   # written by other code: no entry
    time.sleep(1.1)
    pumping_model(ws / "b", q=-2500.0)                      # a later side run of the same kind (a sweep)
    sims = FG.find_sims(ws)
    p = FG.answer_provenance(ws, sims, ["h"])
    check([s.name for s in p["sources"]] == ["a"] and p["complete"],
          f"provvalue: a key without an entry matched by value names a/: {p['sources']}")
    (ws / "answer.json").write_text(json.dumps({"h": float(h), "other": 1.0}))
    p = FG.answer_provenance(ws, sims, ["h", "other"])
    ch, src = FG.choose_sims(ws, sims, 4, p)
    check(not p["complete"] and {s.name for s in src} == {"a"},
          f"provvalue: incomplete provenance takes no newer run of the same kind as a source: {sorted(src)}")


def test_search(root):
    import search as S
    ws = root / "search"
    ws.mkdir(parents=True, exist_ok=True)
    g = lambda q: 0.25 * (q / 1000.0) ** 1.3  # noqa: E731
    with A._quiet():
        r = S.find_limit(g, 0.0, 5000.0, limit=0.25, xtol=0.5, ws=ws, answer_key="Q_L_s", to_answer=lambda q: q / 86.4)
    a = json.loads((ws / "answer.json").read_text()) if (ws / "answer.json").is_file() else {}
    pv = json.loads((ws / A.PROV_FILE).read_text())["keys"] if (ws / A.PROV_FILE).is_file() else {}
    check(abs(a.get("Q_L_s", 0) - r["x"] / 86.4) < 1e-9 and "search.py" in str(pv.get("Q_L_s", {}).get("computed")),
          f"search: answer.json written, the searched input noted as computed: {a} {pv.get('Q_L_s')}")


TESTS = {"estparse": test_estparse, "estget": test_estget, "estitems": test_estitems, "refuse": test_refuse,
         "template": test_template, "short": test_short, "provvalue": test_provvalue, "search": test_search}

try:
    import pytest
except ImportError:                                      # pragma: no cover
    pytest = None

if pytest is not None:
    @pytest.fixture(scope="module")
    def root(tmp_path_factory):
        global EXE
        EXE = C.find_exe(os.environ.get("MF6_EXE"))
        return tmp_path_factory.mktemp("v27")

    @pytest.fixture(autouse=True)
    def _checks_pass():
        n = len(FAILS)
        yield
        assert len(FAILS) == n, "; ".join(FAILS[n:])


def main() -> int:
    global EXE
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--exe", default=None)
    ap.add_argument("--keep", type=Path)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    EXE = C.find_exe(a.exe or os.environ.get("MF6_EXE"))
    root = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_v27_"))
    root.mkdir(parents=True, exist_ok=True)
    only = [x for x in a.only.split(",") if x]
    try:
        for name, fn in TESTS.items():
            if only and name not in only:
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
