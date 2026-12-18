"""Print the known pitfalls of the skills that cover some MF6 models / packages: one line each, read live from the
"- **P<n> Silent|Loud. ...**" lines of skills_v2/<skill>/SKILL.md. Evidence and the fix: that skill's details.md,
section "### P<n>".

v2.7: an alias of the pitfall part of tools/skill.py (the skill loader: skills, how to build, and the pitfalls
tagged with the check that catches each); the output is unchanged (--tags adds the tags) and the call is recorded in
WS/.skills_loaded.json as skill.py records its own.

    python skills_v2/tools/pitfalls.py GWF WEL            # gwf-builder
    python skills_v2/tools/pitfalls.py GWT MAW SSM        # gwt-builder + maw-builder
    python skills_v2/tools/pitfalls.py --full PRT         # whole lines, with the tested numbers
    python skills_v2/tools/pitfalls.py --list             # every name it knows
Names: model types (GWF GWT GWE PRT CHF OLF), package types (WEL MAW SFR LAK UZF SSM CND BUY CSUB HFB MVR IST
TS ATS TVK OBS ...), topics (sorption decay calibration api lgr disv ...) or skill names (maw, maw-builder).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from skill import (_ALSO, _MAP, LINE_RE, NAME2SKILL, NO_GUIDANCE, SKILLS, _clean, guidance_removed,  # noqa: E402,F401
                   list_names, pitfall_lines, record, render_pitfalls, skills_for)


def render(names, full=False, tagged=False):
    return render_pitfalls(names, full, tagged)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("names", nargs="*", help="models / packages / topics, e.g. GWT MAW SSM")
    ap.add_argument("--full", action="store_true", help="whole lines including the tested numbers")
    ap.add_argument("--tags", action="store_true", help="the check that catches each pitfall (as skill.py)")
    ap.add_argument("--ws", type=Path, help="where the call is recorded (default: the current directory)")
    ap.add_argument("--list", action="store_true", help="list the names known for each skill")
    a = ap.parse_args(argv)
    if guidance_removed():                 # ablation arm "no skill text" (skill.py)
        print(NO_GUIDANCE)
        record(a.ws or Path.cwd(), a.names, via="pitfalls.py")
        return 0
    if a.list or not a.names:
        print(list_names())
        return 0
    print(render(a.names, a.full, a.tags))
    record(a.ws or Path.cwd(), a.names, via="pitfalls.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
