"""Tests of the skill loader (v2.7): tools/skill.py, its alias tools/pitfalls.py, the tag file
tools/pitfall_checks.json and AGENTS.md (no MF6 run; a few seconds).

  loader     skill.py GWT MAW SSM: gwt-builder and maw-builder, each with its folder, its "how to build" table
             (SKILL.md section 1, a table row as "says -> implement as | notes", an escaped | kept) and every P-line
             once with a tag; SFR LAK MVR: three skills; MWE adds maw-builder; an unknown name is reported; the
             call is recorded in WS/.skills_loaded.json (args, skills, unknown), a second call appended, a
             read-only WS does not break the call
  alias      pitfalls.py prints exactly what render_pitfalls prints (the pre-v2.7 output: no tags, no "how to
             build"), keeps its names (_MAP, LINE_RE, render) and records its calls with via "pitfalls.py"
  tags       pitfall_checks.json: every P-line of every SKILL.md has exactly one entry (same skill, number, kind)
             and every entry names an existing pitfall; a "checked" / "opt-in" entry names a check that exists
             (an audit rule id of audit_defaults.py, a check script, or a finish-check item) and says how it was
             verified; an "advice only" entry names no check
  agents     AGENTS.md <= 3000 characters, step 2 is the skill.py call, every skill is listed

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_skill_loader.py
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_skill_loader.py
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import re
import shutil
import stat
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pitfalls as PF  # noqa: E402
import skill as SL  # noqa: E402

SKILLS = HERE.parent
REPO = SKILLS.parent
FAILS, CHECKS = [], [0]
FINISH_ITEMS = {"finish request trace", "finish physics", "finish placement", "finish provenance",
                "finish convergence", "finish species chain"}


def check(ok, what):
    CHECKS[0] += 1
    if not ok:
        FAILS.append(what)
        print(f"    FAILED: {what}")
    else:
        print(f"  ok   {what}")


def raw_plines(skill):
    return [l for l in (SKILLS / skill / "SKILL.md").read_text().splitlines() if re.match(r"^\s*-\s+\*\*P\d+", l)]


def run_main(mod, args, cwd):
    old = os.getcwd()
    os.chdir(cwd)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            rc = mod.main(args)
    finally:
        os.chdir(old)
    return rc, buf.getvalue()


def test_loader(root=None):
    ws = Path(tempfile.mkdtemp(prefix="skill_loader_"))
    try:
        rc, out = run_main(SL, ["--ws", str(ws), "GWT", "MAW", "SSM"], ws)
        heads = [l for l in out.splitlines() if l.startswith("== ")]
        check(rc == 0 and len(heads) == 2 and heads[0].startswith("== gwt-builder (GWT SSM): skills_v2/gwt-builder/")
              and heads[1].startswith("== maw-builder (MAW): skills_v2/maw-builder/"),
              f"loader: GWT MAW SSM -> gwt-builder + maw-builder with their folders: {heads}")
        check("How to build (SKILL.md section 1):" in out and "template: skills_v2/maw-builder/reference/maw_template.py"
              in out and '"multi-layer well" -> MAW, one connection per screened cell, THIEM |' in out,
              "loader: the how-to-build table, one row per line, with the template")
        check("h_cell − |Q|/(2πT)" in out, "loader: an escaped | inside a table cell is kept")
        for sk in ("gwt-builder", "maw-builder"):
            n_raw = len(raw_plines(sk))
            block = out.split(f"== {sk}")[1].split("\n== ")[0]
            pls = [l.strip() for l in block.splitlines() if re.match(r"^\s+P\d+ ", l)]
            check(len(pls) == n_raw and all(re.search(r"\[(checked: .+|opt-in: .+|advice only)\]$", l) for l in pls),
                  f"loader: {sk}: all {n_raw} P-lines, each with a tag ({len(pls)} printed)")
        check("[checked: audit ssm-missing]" in out and "[checked: audit dsp-ath2]" in out
              and "[advice only]" in out, "loader: tags shown (audit rules, advice only)")
        log = json.loads((ws / SL.LOG_FILE).read_text())
        c = log["calls"][-1]
        check(c["args"] == ["GWT", "MAW", "SSM"] and c["skills"] == ["gwt-builder", "maw-builder"] and c["via"] ==
              "skill.py" and log["skills"] == ["gwt-builder", "maw-builder"], f"loader: call recorded: {c}")
        rc, out = run_main(SL, ["--ws", str(ws), "SFR", "LAK", "MVR", "foo"], ws)
        heads = [l.split()[1] for l in out.splitlines() if l.startswith("== ")]
        log = json.loads((ws / SL.LOG_FILE).read_text())
        check(heads == ["sfr-builder", "lak-builder", "mvr-builder"] and "no skill for: foo" in out
              and len(log["calls"]) == 2 and log["calls"][1]["unknown"] == ["foo"]
              and log["skills"] == sorted({"gwt-builder", "maw-builder", "sfr-builder", "lak-builder", "mvr-builder"}),
              f"loader: SFR LAK MVR + an unknown name; the second call appended: {heads}")
        sk, _ = SL.skills_for(["MWE"])
        check([s for s, _ in sk] == ["gwe-adv-builder", "maw-builder"], f"loader: MWE -> gwe-adv + maw: {sk}")
        ro = ws / "ro"
        ro.mkdir()
        ro.chmod(stat.S_IRUSR | stat.S_IXUSR)
        try:
            rc, out = run_main(SL, ["--ws", str(ro), "GWF"], ws)
        finally:
            ro.chmod(stat.S_IRWXU)
        check(rc == 0 and "== gwf-builder" in out, "loader: a read-only WS does not break the call")
        rc, out = run_main(SL, ["--list"], ws)
        check(all(s in out for s in SL._MAP) and "SORPTION" in out, "loader: --list names every skill and its names")
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def test_alias(root=None):
    ws = Path(tempfile.mkdtemp(prefix="skill_alias_"))
    try:
        rc, out = run_main(PF, ["GWT", "MAW", "SSM"], ws)
        check(rc == 0 and out.rstrip("\n") == SL.render_pitfalls(["GWT", "MAW", "SSM"])
              and not re.search(r"\[(checked|opt-in|advice only)", out) and "How to build" not in out,
              "alias: pitfalls.py prints the pitfall-only text, no tags (as before v2.7)")
        check(PF.render(["GWF"], full=True) == SL.render_pitfalls(["GWF"], True) and PF._MAP is SL._MAP
              and PF.LINE_RE is SL.LINE_RE, "alias: render / _MAP / LINE_RE are skill.py's")
        rc, out = run_main(PF, ["--tags", "GWT"], ws)
        check("[checked: audit ssm-missing]" in out, "alias: --tags adds the tags")
        log = json.loads((ws / SL.LOG_FILE).read_text())
        check([c["via"] for c in log["calls"]] == ["pitfalls.py", "pitfalls.py"], "alias: its calls are recorded")
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def test_tags(root=None):
    d = json.loads(SL.CHECKS_FILE.read_text())
    rows = d["pitfalls"]
    have = {}
    for sk in sorted(p.parent.name for p in SKILLS.glob("*-builder/SKILL.md")):
        for n, kind, title, _ in SL.pitfall_lines(sk):
            have[(sk, n)] = kind
    keys = [(e["skill"], int(e["p"])) for e in rows]
    check(len(keys) == len(set(keys)), "tags: one entry per pitfall (no duplicates)")
    check(set(keys) == set(have), f"tags: every P-line has an entry and every entry an existing P-line: missing "
          f"{sorted(set(have) - set(keys))[:5]}, extra {sorted(set(keys) - set(have))[:5]}")
    check(all(e["kind"] == have.get((e["skill"], int(e["p"]))) for e in rows), "tags: kinds (Silent / Loud) agree")
    rules = set(re.findall(r"^  ([a-z][a-z0-9-]+)\s{2,}\S", (HERE / "audit_defaults.py").read_text(), re.M))
    scripts = {p.stem for p in SKILLS.glob("*/scripts/check_*.py")}
    bad = []
    for e in rows:
        t, c = e["tag"], e.get("check", "")
        if t not in ("checked", "checked (opt-in)", "advice only"):
            bad.append((e["skill"], e["p"], f"tag {t}"))
        elif t == "advice only":
            if c:
                bad.append((e["skill"], e["p"], "advice only with a check"))
        else:
            first = c.split()[0] if c else ""
            ok = (c.startswith("audit ") and c.split()[1] in rules) or first in scripts or \
                any(c.startswith(f) for f in FINISH_ITEMS)
            if not ok or not e.get("verified"):
                bad.append((e["skill"], e["p"], c))
    check(not bad, f"tags: every checked entry names an existing check and how it was verified: {bad[:6]}")
    n = {t: sum(e["tag"] == t for e in rows) for t in ("checked", "checked (opt-in)", "advice only")}
    print(f"       {len(rows)} pitfalls: {n}")


def test_agents(root=None):
    a = (REPO / "AGENTS.md").read_text()
    check(len(a) <= 3000, f"agents: AGENTS.md <= 3000 characters ({len(a)})")
    step2 = next((l for l in a.splitlines() if l.startswith("2. ")), "")
    check("skill.py" in step2 and "pitfall" in step2 and "advice only" in step2,
          f"agents: step 2 is the one skill.py call: {step2[:120]}")
    check(all(sk[:-len("-builder")] in a.split() or f" {sk[:-len('-builder')]} " in a
              for sk in (p.parent.name for p in SKILLS.glob("*-builder/SKILL.md"))), "agents: every skill listed")


TESTS = {"loader": test_loader, "alias": test_alias, "tags": test_tags, "agents": test_agents}

try:
    import pytest  # noqa: F401
except ImportError:                                      # pragma: no cover
    pytest = None
if pytest is not None:
    @pytest.fixture(autouse=True)
    def _checks_pass():
        n = len(FAILS)
        yield
        assert len(FAILS) == n, "; ".join(FAILS[n:])


def main() -> int:
    for name, fn in TESTS.items():
        print(f"[{name}]")
        fn()
    print(f"{CHECKS[0] - len(FAILS)}/{CHECKS[0]} checks passed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
