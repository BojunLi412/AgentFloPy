"""Fast tests of tools/silent_notes.py: text input files and a small evidence table, no MF6 run (< 1 s).

Usage:
  python skills_v2/tools/test_silent_notes.py [-v]        (also collected by pytest)
Exit code 1 if any test fails.
"""
from __future__ import annotations

import contextlib
import io
import json
import sys
import tempfile
import traceback
from pathlib import Path

sys.dont_write_bytecode = True
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import silent_notes as sn  # noqa: E402


# ------------------------------------------------------------------------------ fixtures
def entry(comp, block, option, kind, direction, k, n, typ, big=None, cls="physics", rule=None, lead=None, **ev):
    return {"component": comp, "block": block, "option": option, "kind": kind, "direction": direction,
            "lead": lead or [option], "class": cls, "n_tested": n, "n_examples": n, "n_loud": 0, "n_quiet_warning": 0,
            "n_identical": n - k, "n_noise": 0, "n_silent": k, "n_silent_examples": k, "effect_typical": typ,
            "effect_max": big or typ, "budget_max": 0.0,
            "evidence": {"simulation": "ex-test", "file": "x", "from": ev.get("frm", ""), "to": ev.get("to", ""),
                         "effect": big or typ, "variable": ev.get("variable", "HEAD")} if k else None,
            "description": f"official text of {option}. Second sentence.", "auditor_rule": rule}


ENTRIES = [
    entry("gwf-npf", "OPTIONS", "THICKSTRT", "keyword", "add", 4, 10, 0.05, 0.5),
    entry("gwf-npf", "OPTIONS", "THICKSTRT", "keyword", "remove", 2, 2, 0.2, 0.3),
    entry("gwf-npf", "OPTIONS", "ALTERNATIVE_CELL_AVERAGING", "enum", "set:LOGARITHMIC", 8, 10, 0.004),
    entry("gwf-npf", "OPTIONS", "ALTERNATIVE_CELL_AVERAGING", "enum", "set:AMT-HMK", 9, 10, 0.006),
    entry("gwf-npf", "OPTIONS", "ALTERNATIVE_CELL_AVERAGING", "value", "remove", 1, 1, 0.002),
    entry("gwf-npf", "GRIDDATA", "K33", "array", "remove", 5, 10, 0.03, 0.9),
    entry("gwf-npf", "GRIDDATA", "ICELLTYPE", "flag-array", "set:0", 6, 8, 0.1, 0.4),
    entry("gwf-npf", "OPTIONS", "PERCHED", "keyword", "add", 1, 10, 1e-5),                       # too weak
    entry("gwf-npf", "OPTIONS", "K22OVERK", "keyword", "add", 0, 10, 0.0),                       # never silent
    entry("gwf-npf", "OPTIONS", "SAVE_FLOWS", "keyword", "remove", 3, 4, 0.9, cls="output"),     # output option
    entry("gwf-sto", "OPTIONS", "STORAGECOEFFICIENT", "keyword", "add", 9, 10, 0.5, rule="sto-ss"),  # auditor rule
    entry("sln-ims", "OPTIONS", "COMPLEXITY", "enum", "set:COMPLEX", 5, 10, 0.7, cls="solver"),  # solver setting
    entry("gwf-nam", "OPTIONS", "NEWTON", "record", "add", 30, 60, 0.02),
    entry("gwf-nam", "OPTIONS", "NEWTON", "record", "remove", 10, 20, 0.08),
    entry("gwf-nam", "OPTIONS", "NEWTON UNDER_RELAXATION", "record", "add", 3, 10, 0.01,
          lead=["NEWTON", "UNDER_RELAXATION"]),
    entry("gwf-maw", "PACKAGEDATA", "CONDEQN", "column", "set:THIEM", 2, 3, 0.07, frm="SKIN"),
    entry("gwf-maw", "PACKAGEDATA", "CONDEQN", "column", "set:SKIN", 2, 3, 0.09, frm="THIEM"),
    entry("sim-nam", "SOLUTIONGROUP", "MXITER", "value", "set:2x-default", 20, 40, 0.3, 0.98, to="2",
          variable="CONCENTRATION"),
    entry("gwt-dsp", "GRIDDATA", "GRIDDATA", "block", "remove", 12, 20, 0.15, variable="CONCENTRATION"),
    entry("gwt-ssm", "SOURCES", "SOURCES row", "row", "remove", 5, 5, 1.0, rule="ssm-missing"),
]


def table(tmp: Path, entries=None) -> dict:
    f = tmp / "table.json"
    f.write_text(json.dumps({"meta": {}, "entries": ENTRIES if entries is None else entries}))
    return sn.load_table(f)


def sim(tmp: Path, name="ws", npf_options="", npf_grid="  icelltype\n    CONSTANT 1\n  k\n    CONSTANT 1.0\n",
        nam_options="", sto_options="", mxiter="", maw=None, transport=False) -> Path:
    ws = tmp / name
    ws.mkdir(parents=True)
    models = "  GWF6 m.nam m\n" + ("  GWT6 t.nam t\n" if transport else "")
    sol = "  IMS6 m.ims m\n" + ("  IMS6 t.ims t\n" if transport else "")
    (ws / "mfsim.nam").write_text(
        "BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN TIMING\n  TDIS6 sim.tdis\nEND TIMING\n\nBEGIN MODELS\n" + models +
        "END MODELS\n\nBEGIN EXCHANGES\nEND EXCHANGES\n\nBEGIN SOLUTIONGROUP 1\n" + mxiter + sol + "END SOLUTIONGROUP\n")
    (ws / "sim.tdis").write_text("BEGIN OPTIONS\n  TIME_UNITS days\nEND OPTIONS\nBEGIN DIMENSIONS\n  NPER 1\nEND DIMENSIONS\n")
    (ws / "m.ims").write_text("BEGIN OPTIONS\n  COMPLEXITY simple\nEND OPTIONS\n")
    pk = "  DIS6 m.dis\n  NPF6 m.npf\n  STO6 m.sto\n" + ("  MAW6 m.maw\n" if maw else "")
    (ws / "m.nam").write_text(f"BEGIN OPTIONS\n{nam_options}END OPTIONS\n\nBEGIN PACKAGES\n{pk}END PACKAGES\n")
    (ws / "m.dis").write_text("BEGIN OPTIONS\nEND OPTIONS\n")
    (ws / "m.npf").write_text(f"# comment\nBEGIN OPTIONS\n{npf_options}END OPTIONS\n\nBEGIN GRIDDATA\n{npf_grid}END GRIDDATA\n")
    (ws / "m.sto").write_text(f"BEGIN OPTIONS\n{sto_options}END OPTIONS\n")
    if maw:
        (ws / "m.maw").write_text("BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN PACKAGEDATA\n"
                                  f"  1 0.15 -100.0 9.14 {maw} 2\nEND PACKAGEDATA\n")
    if transport:
        (ws / "t.ims").write_text("BEGIN OPTIONS\nEND OPTIONS\n")
        (ws / "t.nam").write_text("BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN PACKAGES\n  DSP6 t.dsp\n  SSM6 t.ssm\nEND PACKAGES\n")
        (ws / "t.dsp").write_text("BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN GRIDDATA\n  alh\n    CONSTANT 10.\nEND GRIDDATA\n")
        (ws / "t.ssm").write_text("BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN SOURCES\n  WEL-1 AUX CONC\nEND SOURCES\n")
    return ws


def one(lines: list, word: str) -> str:
    hit = [l for l in lines if f": {word} is " in l or f"the {word} block" in l]
    assert len(hit) == 1, f"expected one note on {word}, got {len(hit)}: {lines}"
    return hit[0]


# ------------------------------------------------------------------------------ tests
def test_every_line_is_info(tmp):
    lines = sn.notes(sim(tmp, npf_options="  THICKSTRT\n"), table=table(tmp), max_lines=0)
    assert lines and all(l.startswith("[INFO] ") for l in lines), lines
    assert not any(tag in l for l in lines for tag in ("[FAIL]", "[WARN]"))


def test_present_option_uses_removal_evidence(tmp):
    l = one(sn.notes(sim(tmp, npf_options="  THICKSTRT\n"), table=table(tmp), max_lines=0), "THICKSTRT")
    assert "THICKSTRT is set. Removing it changed the results of 2 of 2 official example models that set it" in l, l
    assert "typical 20 %" in l and "largest 30 %" in l and "head range" in l, l
    assert "Official: official text of THICKSTRT." in l and "m.npf" in l and "gwf-npf" in l, l


def test_absent_option_uses_addition_evidence(tmp):
    l = one(sn.notes(sim(tmp), table=table(tmp), max_lines=0), "THICKSTRT")
    assert "THICKSTRT is not set (MF6 default). Setting it changed the results of 4 of 10 official" in l, l
    assert "typical 5 %" in l and "largest 50 %" in l, l


def test_auditor_rule_output_and_solver_options_are_left_out(tmp):
    ws = sim(tmp, npf_options="  SAVE_FLOWS\n", sto_options="  STORAGECOEFFICIENT\n", transport=True)
    text = "\n".join(sn.notes(ws, table=table(tmp), max_lines=0))
    for word in ("STORAGECOEFFICIENT", "SAVE_FLOWS", "COMPLEXITY", "SOURCES"):
        assert word not in text, f"{word} must not be noted:\n{text}"


def test_weak_and_never_silent_options_are_left_out(tmp):
    text = "\n".join(sn.notes(sim(tmp), table=table(tmp), max_lines=0))
    assert "PERCHED" not in text and "K22OVERK" not in text, text
    weak = "\n".join(sn.notes(sim(tmp, "ws2"), table=table(tmp), max_lines=0, min_effect=1e-6))
    assert "PERCHED is not set" in weak, weak


def test_rank_by_effect_and_cap(tmp):
    ws = sim(tmp, maw="SKIN", transport=True)
    full = sn.notes(ws, table=table(tmp), max_lines=0)
    scores = [d["score"] for d in sn.collect(ws, table(tmp))]
    assert scores == sorted(scores, reverse=True) and len(scores) >= 6, scores
    assert "MXITER" in full[0], full[0]                       # 0.3 x 20/40 is the strongest record
    capped = sn.notes(ws, table=table(tmp), max_lines=3)
    assert capped[:3] == full[:3] and len(capped) == 4, capped
    assert capped[3] == f"[INFO] silent-options: {len(full) - 3} weaker notes not shown (--all lists them)", capped[3]


def test_enum_names_the_other_choices(tmp):
    ws = sim(tmp, npf_options="  ALTERNATIVE_CELL_AVERAGING logarithmic\n")
    l = one(sn.notes(ws, table=table(tmp), max_lines=0), "ALTERNATIVE_CELL_AVERAGING")
    assert "is LOGARITHMIC." in l and "Another choice (AMT-HMK, the default)" in l and "10 of 11" in l, l
    l = one(sn.notes(sim(tmp, "ws2"), table=table(tmp), max_lines=0), "ALTERNATIVE_CELL_AVERAGING")
    assert "is not set (MF6 default)" in l and "(AMT-HMK, LOGARITHMIC)" in l and "17 of 20" in l, l


def test_record_and_its_sub_keyword(tmp):
    t = table(tmp)
    absent = "\n".join(sn.notes(sim(tmp, "a"), table=t, max_lines=0))
    assert "NEWTON is not set (MF6 default). Setting it changed the results of 30 of 60" in absent, absent
    assert "UNDER_RELAXATION" not in absent, absent           # no note on a sub-keyword of an absent record
    on = "\n".join(sn.notes(sim(tmp, "b", nam_options="  NEWTON\n"), table=t, max_lines=0))
    assert "NEWTON is set. Removing it changed the results of 10 of 20" in on, on
    assert "NEWTON UNDER_RELAXATION is not set" in on, on
    both = "\n".join(sn.notes(sim(tmp, "c", nam_options="  NEWTON UNDER_RELAXATION\n"), table=t, max_lines=0))
    assert "NEWTON is set." in both and "UNDER_RELAXATION is not set" not in both, both


def test_array_flag_array_block_and_column(tmp):
    grid = "  icelltype\n    CONSTANT 0\n  k\n    CONSTANT 1.0\n  k33\n    CONSTANT 0.1\n"
    ws = sim(tmp, npf_grid=grid, maw="SKIN", transport=True)
    lines = sn.notes(ws, table=table(tmp), max_lines=0)
    assert "K33 is CONSTANT 0.1. Leaving it out (MF6 default) changed the results of 5 of 10 official example " \
        "models that give it" in one(lines, "K33"), lines
    assert not any(": ICELLTYPE is " in l for l in lines), lines       # already 0 everywhere: nothing to switch
    assert "the GRIDDATA block is given. Removing it" in one(lines, "GRIDDATA"), lines
    c = one(lines, "CONDEQN")
    assert "CONDEQN is SKIN. Another choice (THIEM)" in c and "2 of 3" in c and "m.maw" in c, c
    lines = sn.notes(sim(tmp, "ws2"), table=table(tmp), max_lines=0)
    assert "ICELLTYPE is CONSTANT 1. Setting it to 0 everywhere" in one(lines, "ICELLTYPE"), lines
    assert "K33 is not given: MF6 uses its default. In 5 of 10 official example models that give it, leaving it " \
        "out changed the results" in one(lines, "K33"), lines
    assert not any("CONDEQN" in l for l in lines), lines               # no MAW package here


def test_value_in_another_block_of_the_simulation_name_file(tmp):
    t = table(tmp)
    l = one(sn.notes(sim(tmp, "a", transport=True), table=t, max_lines=0), "MXITER")
    assert "MXITER is not set (MF6 default). Setting it (to 2) changed the results of 20 of 40" in l, l
    assert "concentration range" in l, l
    assert "sim-nam mfsim.nam" in l and "largest 98 %" in l, l
    entries = ENTRIES + [entry("sim-nam", "SOLUTIONGROUP", "MXITER", "value", "remove", 1, 1, 0.4)]
    l = one(sn.notes(sim(tmp, "b", mxiter="  MXITER 5\n"), table=table(tmp, entries), max_lines=0), "MXITER")
    assert "MXITER is set to 5. Removing it" in l and "1 of 1" in l, l


def test_context_keeps_evidence_to_models_of_the_same_kind(tmp):
    e = [entry("gwf-dis", "OPTIONS", "XORIGIN", "value", "remove", 2, 8, 0.75),
         entry("sim-tdis", "OPTIONS", "TIME_UNITS", "enum", "set:YEARS", 3, 140, 0.05)]
    e[0]["context"] = ["exg-gwfgwf"]
    e[1]["context"] = ["gwf-uzf"]
    lines = sn.notes(sim(tmp, "single"), table=table(tmp, e), max_lines=0)
    assert not any("XORIGIN" in l or "TIME_UNITS" in l for l in lines), lines
    ws = sim(tmp, "two")
    (ws / "mfsim.nam").write_text((ws / "mfsim.nam").read_text().replace(
        "BEGIN EXCHANGES\n", "BEGIN EXCHANGES\n  GWF6-GWF6 a.exg m m2\n"))
    (ws / "a.exg").write_text("BEGIN OPTIONS\nEND OPTIONS\n")
    l = one(sn.notes(ws, table=table(tmp, e), max_lines=0), "XORIGIN")
    assert "XORIGIN is not set (MF6 default). In 2 of 8 official example models that set it, removing it" in l, l
    assert not any("TIME_UNITS" in x for x in sn.notes(ws, table=table(tmp, e), max_lines=0))
    m = [entry("sim-nam", "SOLUTIONGROUP", "MXITER", "value", "set:2x-default", 11, 146, 0.57)]
    m[0].update(context=["solutions>=2", "transport"], n_loud=134, n_identical=1)
    assert not any("MXITER" in x for x in sn.notes(sim(tmp, "flow-only"), table=table(tmp, m), max_lines=0))
    l = one(sn.notes(sim(tmp, "flow-transport", transport=True), table=table(tmp, m), max_lines=0), "MXITER")
    assert "changed the results of 11 of 12 official example models" in l and "refused it loudly in 134 more" in l, l


def test_large_effects_are_printed_as_multiples(tmp):
    e = [entry("gwf-npf", "OPTIONS", "K33OVERK", "keyword", "add", 3, 4, 14.7, 1228.0)]
    l = one(sn.notes(sim(tmp), table=table(tmp, e), max_lines=0), "K33OVERK")
    assert "typical 15x, largest over 100x of the head range" in l, l


def test_no_simulation_and_no_table(tmp):
    lines = sn.notes(tmp / "nothing", table=table(tmp))
    assert len(lines) == 1 and lines[0].startswith("[INFO] silent-options: no mfsim.nam"), lines
    assert sn.load_table(tmp / "missing.json") is None
    (tmp / "bad.json").write_text("{not json")
    assert sn.load_table(tmp / "bad.json") is None
    saved = sn.TABLE
    sn.TABLE = tmp / "missing.json"
    try:
        lines = sn.notes(sim(tmp))
    finally:
        sn.TABLE = saved
    assert len(lines) == 1 and lines[0].startswith("[INFO] silent-options: no evidence table"), lines
    none = ["[INFO] silent-options: none of the options known to change results silently applies here"]
    assert sn.notes(tmp / "ws", table={}) == none
    assert sn.notes(tmp / "ws", table=table(tmp, [ENTRIES[10]])) == none      # only an auditor-covered entry


def test_command_line_never_fails(tmp):
    root = tmp / "many"
    sim(root, "one", npf_options="  THICKSTRT\n")
    sim(root, "two")
    saved = sn.TABLE
    sn.TABLE = tmp / "table.json"
    table(tmp)
    try:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = sn.main([str(root), "--max", "2", "--json", str(tmp / "out.json")])
        out = buf.getvalue().splitlines()
        assert rc == 0 and out[0] == "== one" and "== two" in out, out
        assert all(l.startswith(("[INFO] ", "== ")) for l in out), out
        dumped = json.loads((tmp / "out.json").read_text())
        assert {d["sim"] for d in dumped} == {"one", "two"} and all("text" in d for d in dumped)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = sn.main([str(tmp / "empty-folder")])
        assert rc == 0 and buf.getvalue().startswith("[INFO] silent-options: no mfsim.nam"), buf.getvalue()
    finally:
        sn.TABLE = saved


def test_shipped_table(tmp):
    """The real silent_options.json (when it has been distilled): loads, and its notes obey the same rules."""
    if not sn.TABLE.exists():
        return
    raw = json.loads(sn.TABLE.read_text())["entries"]
    need = {"component", "block", "option", "kind", "direction", "n_tested", "n_silent", "effect_typical",
            "effect_max", "evidence", "description", "auditor_rule", "class", "lead"}
    assert raw and all(need <= set(e) for e in raw), "table entries lack fields"
    assert all(e["evidence"] and e["evidence"].get("simulation") for e in raw if e["n_silent"])
    covered = {(e["component"], e["option"]) for e in raw if e["auditor_rule"]}
    ws = sim(tmp, npf_options="  THICKSTRT\n", nam_options="  NEWTON\n", sto_options="  STORAGECOEFFICIENT\n",
             maw="SKIN", transport=True)
    lines = sn.notes(ws)
    assert 1 <= len(lines) <= 9 and all(l.startswith("[INFO] ") for l in lines), lines
    for d in sn.collect(ws):
        assert (d["component"], d["option"]) not in covered, d
        assert d["n_silent"] >= 1 and d["effect_typical"] >= 1e-3, d


# ------------------------------------------------------------------------------ runner
def main(argv=None) -> int:
    verbose = "-v" in (argv if argv is not None else sys.argv[1:])
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    bad = 0
    for name, fn in tests:
        with tempfile.TemporaryDirectory() as d:
            try:
                fn(Path(d))
                print(f"[PASS] {name}")
            except Exception:          # noqa: BLE001
                bad += 1
                print(f"[FAIL] {name}")
                print(traceback.format_exc() if verbose else traceback.format_exc().strip().splitlines()[-1])
    print(f"test_silent_notes: {len(tests) - bad} of {len(tests)} passed -> {'FAIL' if bad else 'PASS'}")
    return 1 if bad else 0


try:                                    # pytest: give every test its own folder
    import pytest

    @pytest.fixture
    def tmp(tmp_path):
        return tmp_path
except ImportError:
    pass

if __name__ == "__main__":
    sys.exit(main())
