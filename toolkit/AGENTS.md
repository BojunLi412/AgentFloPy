# Agent-FloPy: MODFLOW 6 models with FloPy

Python `/opt/agentflopy/envs/flopy/bin/python` (flopy 3.11, PYTHONNOUSERSITE=1), MF6 6.8.1 `.bin/mf6`; never
pip install. Paths are relative to this repo; tools: `python skills_v2/tools/<tool>.py`. Model units: m and d.
WS = the working directory the request names (where answer.json goes), not the model folder.

## Skills
`skills_v2/<skill>/`: gwf gwt gwe prt maw sfr lak uzf disv disu buy csub hfb mvr gwe-adv ist exchange timeseries props reactive iterate api recipes chf olf (`-builder`). `skill.py` picks them from MF6 model / package names and topics (calibration, sorption, LGR, API, seawater...; `--list`).

## Workflow
1. List the MF6 models and packages (GWT/GWE/PRT need a GWF model). Ask only if the answer would change the model (source mode, missing boundary, confinement); else state the assumption.
2. Run `skill.py --ws WS GWF MAW SSM ...` (the request's models, packages, topics): it names the skills, how to build, and their pitfalls ([checked: ...] by a check, or [advice only]: yours to watch). details.md: only for a pitfall that applies.
3. Convert every input to m and d: `units.py "350 gpm" m3/d` (also S->Ss, F, W/m/K, NO3-N; 1 yr = 365.25 d unless `--year 365`).
4. Build GWF/GWT/GWE/PRT/MAW with `build.py` (run it: functions, example); other packages: copy the skill's `reference/` template.
5. Run, then `check_all.py WS` (+ default auditor); fix every FAIL.
6. Read answers with `answer.py` (head/conc/temp, drawdown, time_to, pumped C/T, budget, capture, travel times); never parse binary output. Save with `write_answer(WS, {...})`: it refuses a value no reading gives (other reads: `note_provenance` first) and writes a WS/placement.json template to fill.
7. Many runs (largest rate, fitting): `search.py` (best value to answer.json). Write a provisional answer.json as soon as a full answer exists, then refine; never end without one.
8. Before answering, `finish_gate.py WS --keys K1 K2 ...` must pass (Bash timeout 600000). It needs answers with provenance and WS/placement.json, one entry per feature the request places; it compares the answers with an independent estimate. Fix each FAIL; a flagged item: fix it, or give its key and a one-line reason in WS/trace.json. Full report: WS/.finish_gate_report.txt.
9. Report numbers with units, checks, assumptions and limits.

More (schemas too): `docs/agent_guide.md`. Never use the legacy `src/agent/` or `skills/`.
