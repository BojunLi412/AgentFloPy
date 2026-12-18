# Skill format (two layers)

Every skill folder `skills_v2/<name>/` has:

```
SKILL.md            short and always read: routing, every pitfall as one line, workflow
details.md          full evidence for each pitfall; read when a pitfall applies or a check fails
reference/*.py      verified template(s) with --mode, --ws, --exe and PITFALL comments
scripts/check_*.py  deterministic checks, run through tools/check_all.py
scripts/selftest.py runs every template mode and its check, including negative controls
```

## SKILL.md (target: at most about 90 lines)

1. Front matter: `name` and `description`. The description says when to load the skill.
2. `## 1. Choose` — the "The user says -> Implement as" table.
3. `## 2. Pitfalls` — **every** pitfall from details.md as **one line**, keeping its number:
   `- **P3 Silent. rtp above the cell top is not rejected.** Use the channel bottom, not a DEM value: +157 % leakage (details.md P3).`
   Mark each line **Silent** (runs, wrong answer) or **Loud** (MF6 stops).
   Silent pitfalls come first. A pitfall must never exist only in details.md.
4. `## 3. Workflow` — restate, template to copy (with the mode that fits), then:
   - check: `python skills_v2/tools/check_all.py WS` (plus the analytical options it lists);
   - read results: the `skills_v2/tools/mf6_read.py` functions for this skill's outputs;
   - what to report.
5. `## 4. Hand-offs` — which other skills to load for combined problems.

## details.md

One section per pitfall, `### P<n> ...`, with the tested numbers, the setup they came from,
and how to detect it. It also holds longer notes: grid generators, sign-convention tables,
and solver settings.

## Rules

- Keep every tested number. Moving text between files must not drop evidence.
- `tools/check_skill_format.py` enforces the format: every `### P<n>` in details.md has a
  `P<n>` line in SKILL.md and vice versa, and SKILL.md stays within its size limit.
- Pitfall numbers are stable. Never renumber existing pitfalls; append new ones.
