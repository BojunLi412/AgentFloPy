"""Enforce the two-layer skill format (skills_v2/FORMAT.md). Exit code 1 on any violation.

    python skills_v2/tools/check_skill_format.py [SKILL_DIR ...]      # default: every skills_v2/*/ with a SKILL.md

Checks per skill:
  - SKILL.md has front matter with name and description
  - every "### P<n>" section in details.md has a "P<n>" pitfall line in SKILL.md, and vice versa
    (a pitfall must never exist only in details.md)
  - every pitfall line in SKILL.md is marked Silent or Loud
  - SKILL.md stays short (warning above 90 lines, violation above 120)
Skills without details.md are reported as "old format" (a violation once conversion is done: use --strict).
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LINE_RE = re.compile(r"^\s*-\s+\*\*P(\d+)\b(.*)$")
SECTION_RE = re.compile(r"^#{2,4}\s+P(\d+)\b", re.M)


def check(skill: Path, strict: bool) -> tuple[list[str], list[str]]:
    errors, warnings = [], []
    sk = skill / "SKILL.md"
    text = sk.read_text()
    if not re.match(r"^---\n(.*\n)*?name:.*\n(.*\n)*?description:.*\n(.*\n)*?---", text):
        errors.append("SKILL.md front matter needs name and description")
    det = skill / "details.md"
    if not det.exists():
        (errors if strict else warnings).append("old format: no details.md")
        return errors, warnings
    lines = text.splitlines()
    n = len(lines)
    if n > 120:
        errors.append(f"SKILL.md has {n} lines (limit 120, target 90)")
    elif n > 90:
        warnings.append(f"SKILL.md has {n} lines (target 90)")
    in_skill = {}
    for ln in lines:
        m = LINE_RE.match(ln)
        if m:
            in_skill[int(m.group(1))] = m.group(2)
    in_details = {int(x) for x in SECTION_RE.findall(det.read_text())}
    for p in sorted(in_details - set(in_skill)):
        errors.append(f"P{p} is only in details.md: add a one-line entry to SKILL.md")
    for p in sorted(set(in_skill) - in_details):
        errors.append(f"P{p} is in SKILL.md but has no '### P{p}' evidence section in details.md")
    for p, rest in sorted(in_skill.items()):
        if not re.search(r"\b(Silent|Loud)\b", rest[:40]):
            errors.append(f"P{p} line is not marked Silent or Loud")
    return errors, warnings


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("skills", nargs="*", type=Path)
    ap.add_argument("--strict", action="store_true", help="old-format skills count as violations")
    a = ap.parse_args()
    skills = a.skills or sorted(p.parent for p in ROOT.glob("*/SKILL.md"))
    bad = 0
    for s in skills:
        errs, warns = check(s, a.strict)
        status = "FAIL" if errs else "PASS"
        print(f"[{status}] {s.name}" + (f"  ({'; '.join(warns)})" if warns else ""))
        for e in errs:
            print(f"    - {e}")
        bad += bool(errs)
    print(f"{len(skills)} skills, {bad} with violations")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
