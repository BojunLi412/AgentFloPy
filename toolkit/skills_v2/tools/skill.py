"""The skill loader (v2.7): one call for the request's models, packages and topics prints the skills to use (with their
folder), each skill's "how to build" table (the first section of its SKILL.md, compact) and its pitfalls, one line
each, tagged with the check that catches it ([checked: audit dsp-ath2], [opt-in: check_ist --zeta] = only with that
option or log, [advice only] = no check: keep it in mind yourself; tools/pitfall_checks.json). The call is recorded in
WS/.skills_loaded.json (arguments, skills returned), so which skills a session loaded can be read from one place.

    python skills_v2/tools/skill.py --ws WS GWT MAW SSM      # gwt-builder + maw-builder
    python skills_v2/tools/skill.py --ws WS SFR LAK MVR      # sfr-builder + lak-builder + mvr-builder
    python skills_v2/tools/skill.py --full GWF               # pitfall lines with the tested numbers
    python skills_v2/tools/skill.py --list                   # every name each skill answers to
Names: model types (GWF GWT GWE PRT CHF OLF), package types (WEL MAW SFR LAK UZF SSM CND BUY CSUB HFB MVR IST TS ATS
TVK OBS ...), topics (sorption decay calibration api lgr disv seawater subsidence ...) or skill names (maw, maw-builder).
Evidence and the fix of a pitfall: that skill's details.md, section "### P<n>". tools/pitfalls.py is the older,
pitfall-only form of this call (same names; kept as an alias).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

SKILLS = Path(__file__).resolve().parents[1]
CHECKS_FILE = Path(__file__).resolve().parent / "pitfall_checks.json"
LOG_FILE = ".skills_loaded.json"

_MAP = {
    "gwf-builder": "GWF DIS NPF IC OC STO CHD WEL RCH RIV GHB DRN EVT IMS TDIS FLOW HEAD DRAWDOWN UNCONFINED "
                   "CONFINED THEIS THIEM",
    "gwt-builder": "GWT SSM ADV DSP MST CNC FMI SOLUTE CONCENTRATION PLUME TRANSPORT",
    "gwe-builder": "GWE EST CND CTP ESL HEAT TEMPERATURE ATES",
    "prt-builder": "PRT PRP MIP EMS PARTICLE PARTICLES PATHLINE PATHLINES CAPTURE TRAVEL",
    "maw-builder": "MAW MWT",
    "sfr-builder": "SFR SFT STREAM STREAMS DEPLETION",
    "lak-builder": "LAK LKT LAKE LAKES",
    "uzf-builder": "UZF UZT VADOSE UNSATURATED",
    "disv-builder": "DISV GRIDGEN TRIANGLE VORONOI QUADTREE GRIDINTERSECT XT3D",
    "disu-builder": "DISU GNC",
    "buy-builder": "BUY VSC DENSITY VISCOSITY SEAWATER SALTWATER",
    "csub-builder": "CSUB SUBSIDENCE COMPACTION",
    "hfb-builder": "HFB BARRIER FAULT",
    "mvr-builder": "MVR MVT MVE MOVER",
    "gwe-adv-builder": "SFE LKE MWE UZE",
    "ist-builder": "IST SRC IMMOBILE DUAL-DOMAIN",
    "exchange-builder": "GWFGWF GWTGWT GWEGWE GWF-GWF GWT-GWT GWE-GWE LGR EXCHANGE SPLIT MF6SPLITTER",
    "timeseries-builder": "TS TAS ATS SPC SPCA TIMESERIES TIME-SERIES",
    "props-builder": "TVK TVS RCHA EVTA CHDG WELG RIVG GHBG DRNG OBS",
    "reactive-builder": "SORPTION DECAY KD FREUNDLICH LANGMUIR HALF-LIFE REACTIVE",
    "iterate-builder": "ITERATE CALIBRATION CALIBRATE OPTIMIZE OPTIMISE BISECTION SENSITIVITY QMAX",
    "api-builder": "API MODFLOWAPI XMIPY LIBMF6 BMI",
    "recipes-builder": "RECIPE RECIPES",
    "chf-builder": "CHF DISV1D DFW FLW CXS ZDG CDB CHANNEL",
    "olf-builder": "OLF DIS2D DISV2D PCP OVERLAND",
}
# package -> also the skills it needs in combination (MWE: heat in a MAW -> maw-builder too)
_ALSO = {"MWE": ["maw-builder"], "SFE": ["sfr-builder"], "LKE": ["lak-builder"], "UZE": ["uzf-builder"],
         "MWT": [], "MVT": ["gwt-builder"], "MVE": ["gwe-builder"]}
NAME2SKILL = {}
for _sk, _names in _MAP.items():
    for _n in _names.split():
        NAME2SKILL.setdefault(_n, _sk)

LINE_RE = re.compile(r"^\s*-\s+\*\*P(\d+)\s+(Silent|Loud)\b\.?\s*(.*?)\*\*\s*(.*)$")
MAX_HOW = 1500                     # characters of a skill's "how to build" table, compact


def skills_for(names):
    """[(skill, [names])] in the order first named; unknown names in a second list."""
    out, unknown = {}, []
    for raw in names:
        n = raw.strip().upper()
        low = raw.strip().lower()
        if (SKILLS / low / "SKILL.md").exists():
            sk = low
        elif (SKILLS / f"{low}-builder" / "SKILL.md").exists():
            sk = f"{low}-builder"
        else:
            sk = NAME2SKILL.get(n) or NAME2SKILL.get(n.rstrip("6"))
        if sk is None:
            unknown.append(raw)
            continue
        out.setdefault(sk, []).append(raw)
        for extra in _ALSO.get(n, []):
            out.setdefault(extra, []).append(raw)
    return list(out.items()), unknown


def _clean(s):
    s = s.replace("`", "").replace("**", "").strip()
    return re.sub(r"\s*\(details\.md P\d+\)\.?\s*$", "", s)


def pitfall_lines(skill):
    """[(n, kind, title, rest)] of a skill's SKILL.md."""
    out = []
    for line in (SKILLS / skill / "SKILL.md").read_text().splitlines():
        m = LINE_RE.match(line)
        if m:
            out.append((int(m.group(1)), m.group(2), _clean(m.group(3)), _clean(m.group(4))))
    return out


_TAGS = None


def tags():
    """{(skill, P): entry} of tools/pitfall_checks.json ({} if it cannot be read)."""
    global _TAGS
    if _TAGS is None:
        try:
            d = json.loads(CHECKS_FILE.read_text())
            _TAGS = {(e["skill"], int(e["p"])): e for e in d.get("pitfalls", [])}
        except (OSError, ValueError, KeyError, TypeError):
            _TAGS = {}
    return _TAGS


def tag_text(skill, n):
    e = tags().get((skill, n))
    if not e:
        return "[not tagged]"
    if e.get("tag") == "checked":
        return f"[checked: {e.get('check')}]"
    if e.get("tag") == "checked (opt-in)":
        return f"[opt-in: {e.get('check')}]"
    return "[advice only]"


def how_to_build(skill, limit=MAX_HOW):
    """The first section of SKILL.md ("## 1. ..."), compact: the table as one line per row ("the user says ->
    implement as | notes"), cut at `limit` characters; plus the template line of the skill's introduction."""
    text = (SKILLS / skill / "SKILL.md").read_text()
    body = re.sub(r"\A---.*?---\s*", "", text, flags=re.S)
    intro = body.split("\n## ", 1)[0]
    tpl = re.search(r"(?:Start from|Template)\s+`?(reference/[^\s`]+)`?", intro)
    m = re.search(r"^## 1\..*?$(.*?)(?=^## )", body, re.S | re.M)
    out = [f"template: skills_v2/{skill}/{tpl.group(1)}"] if tpl else []
    for line in (m.group(1) if m else "").splitlines():
        s = line.strip()
        if not s or re.match(r"^\|?\s*-{2,}", s) or re.match(r"^\|\s*The (user|request)", s, re.I):
            continue
        if s.startswith("|"):
            cells = [c.strip().replace("\x00", "|") for c in s.replace("\\|", "\x00").strip("|").split("|")]
            cells = [c.replace("`", "").replace("**", "") for c in cells if c]
            if not cells:
                continue
            s = f"{cells[0]} -> {cells[1]}" if len(cells) > 1 else cells[0]
            if len(cells) > 2:
                s += f" | {cells[2]}"
        else:
            s = s.replace("`", "").replace("**", "")
        out.append(s)
    txt, used = [], 0
    for s in out:
        if used + len(s) > limit:
            txt.append(f"... (more: skills_v2/{skill}/SKILL.md section 1)")
            break
        txt.append(s)
        used += len(s) + 3
    return txt


def render_pitfalls(names, full=False, tagged=False):
    """The pitfall part (as tools/pitfalls.py has always printed it; tagged: with the check tag on each line)."""
    sk, unknown = skills_for(names)
    lines = []
    for skill, why in sk:
        lines.append(f"== {skill} ({' '.join(why)})")
        lines += _pitfall_block(skill, full, tagged)
    if sk:
        lines.append("Evidence and fix: skills_v2/<skill>/details.md, section ### P<n>.")
    if unknown:
        lines.append(f"no skill for: {' '.join(unknown)} (python skills_v2/tools/skill.py --list). "
                     "Build it carefully, say no tested skill exists, check the budgets.")
    return "\n".join(lines)


def _pitfall_block(skill, full, tagged):
    out = []
    pl = pitfall_lines(skill)
    for kind, head in (("Silent", "Silent (runs, wrong answer):"), ("Loud", "Loud (MF6 stops):")):
        sel = [p for p in pl if p[1] == kind]
        if sel:
            out.append(head)
        for n, _, title, rest in sel:
            out.append(f"P{n} {title.rstrip('.')}" + (f". {rest}" if full and rest else "")
                       + (f" {tag_text(skill, n)}" if tagged else ""))
    return out


def render(names, full=False):
    """The loader's text: per skill its folder, how to build it and its tagged pitfalls."""
    sk, unknown = skills_for(names)
    lines = []
    for skill, why in sk:
        d = SKILLS / skill
        files = [p.name for p in (d / "reference").glob("*.py")][:3] if (d / "reference").is_dir() else []
        checks = [p.name for p in (d / "scripts").glob("check_*.py")] if (d / "scripts").is_dir() else []
        lines.append(f"== {skill} ({' '.join(why)}): skills_v2/{skill}/ (SKILL.md, details.md"
                     + "".join(f", reference/{f}" for f in files) + "".join(f", scripts/{c}" for c in checks) + ")")
        how = how_to_build(skill)
        if how:
            lines.append("How to build (SKILL.md section 1):")
            lines += [f"  {s}" for s in how]
        pl = _pitfall_block(skill, full, True)
        n_chk = sum(1 for n, *_ in pitfall_lines(skill) if tag_text(skill, n).startswith("[checked"))
        lines.append(f"Pitfalls ({n_chk} of {len(pitfall_lines(skill))} caught by a check; [advice only]: no check "
                     "catches it, keep it in mind):")
        lines += [f"  {s}" for s in pl]
    if sk:
        lines.append("Evidence and fix of a pitfall: skills_v2/<skill>/details.md, section ### P<n>. "
                     "[checked: X] = a FAIL / WARN of X (check_all, its audit, or the finish check); "
                     "[opt-in: X --opt] = only when you run X with that option (or on that log).")
    if unknown:
        lines.append(f"no skill for: {' '.join(unknown)} (python skills_v2/tools/skill.py --list). "
                     "Build it carefully, say no tested skill exists, check the budgets.")
    return "\n".join(lines)


def record(ws, names, via="skill.py"):
    """Append this call to WS/.skills_loaded.json: {"calls": [{"time", "via", "args", "skills", "unknown"}]}.
    Never raises (a read-only WS only loses the record)."""
    try:
        sk, unknown = skills_for(names)
        f = Path(ws) / LOG_FILE
        try:
            d = json.loads(f.read_text())
            if not isinstance(d, dict) or not isinstance(d.get("calls"), list):
                d = {"calls": []}
        except (OSError, ValueError):
            d = {"calls": []}
        d["calls"].append({"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "via": via, "args": list(names),
                           "skills": [s for s, _ in sk], "unknown": unknown})
        d["skills"] = sorted({s for c in d["calls"] for s in c.get("skills", [])})
        tmp = f.with_suffix(f".{os.getpid()}.tmp")
        tmp.write_text(json.dumps(d, indent=1))
        os.replace(tmp, f)
        return f
    except Exception:  # noqa: BLE001   (recording must never break the call)
        return None


def list_names():
    return "\n".join(f"{sk:19s} {names}" for sk, names in _MAP.items())


ABLATE_ENV = "AGENT_FLOPY_ABLATE"        # ablation study of v2.7.1 (Agent-FloPy-bench/docs/ABLATION_PLAN.md)
NO_GUIDANCE = "No skill guidance is available in this configuration."


def guidance_removed() -> bool:
    """The ablation arm "no skill text": $AGENT_FLOPY_ABLATE holds "skilltext" (the harness also hides SKILL.md,
    details.md and reference/). Unset, as in every normal use: False."""
    return "skilltext" in {n.strip() for n in os.environ.get(ABLATE_ENV, "").split(",")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("names", nargs="*", help="models / packages / topics, e.g. GWT MAW SSM")
    ap.add_argument("--ws", type=Path, help="the task's working directory (the call is recorded there; default: the "
                                            "current directory)")
    ap.add_argument("--full", action="store_true", help="pitfall lines with the tested numbers")
    ap.add_argument("--list", action="store_true", help="list the names known for each skill")
    a = ap.parse_args(argv)
    if guidance_removed():
        print(NO_GUIDANCE)
        record(a.ws or Path.cwd(), a.names)
        return 0
    if a.list or not a.names:
        print(list_names())
        return 0
    print(render(a.names, a.full))
    record(a.ws or Path.cwd(), a.names)
    return 0


if __name__ == "__main__":
    sys.exit(main())
