# The toolkit of AgentFloPy

Version 2.7.1, as the sessions of the study saw it. It contains the switches of the ablation study; they change
nothing when they are not set.

| Path | Content |
|---|---|
| `AGENTS.md` | The instruction file that the LLM reads at the start of a session: the workflow in nine steps (`CLAUDE.md` includes it) |
| `skills_v2/<name>-builder/` | The 25 skills. `SKILL.md` and `details.md` hold the rules, `reference/` a verified FloPy template, `scripts/` a check script |
| `skills_v2/tools/` | The deterministic tools and the final check |
| `skills_v2/FORMAT.md` | The format of a skill |
| `docs/agent_guide.md` | The long form of `AGENTS.md`, with the data formats |
| `scripts/get_mf6_develop.sh` | Installs the MODFLOW 6 development build for the channel flow and overland flow skills |
| `requirements.lock` | The pinned Python packages |
| `claude_settings.example.json` | Settings of Claude Code that run the final check as a Stop hook |

## Tools

All tools are called as `python skills_v2/tools/<tool>.py`, from this folder.

| Tool | Purpose |
|---|---|
| `skill.py` | Selects the skills for the model types, packages, and topics of a request, with their rules |
| `units.py` | Converts units, for example `units.py "350 gpm" m3/d` |
| `build.py` | Builder functions for flow, transport, heat transport, particle tracking, and multi-aquifer well models |
| `check_all.py` | The model checks of every skill for all simulations of a working directory |
| `audit_defaults.py` | Audit of options that were left at a default value that changes the result |
| `answer.py` | Reads heads, concentrations, temperatures, budgets, capture fractions, and travel times from the output, and records the source of each value |
| `search.py` | Runs a model repeatedly to find a value, for example the largest pumping rate that satisfies a limit |
| `finish_gate.py` | The final check (see below) |

## The final check

`finish_gate.py WS --keys K1 K2 ...` examines the working directory `WS` and the answer in `WS/answer.json`. Run
`python skills_v2/tools/finish_gate.py --help` for its options. In the study it ran as a Stop hook of Claude Code, so
that a session could not end before the check had run; a session was blocked at most twice. The hook is in
`claude_settings.example.json`. For the exact settings of the study, including the working directory of each problem
and the LLM of the independent estimate, see `gate_settings`, `pin_gate_ws`, and `v27_settings` in
`../benchmark/harness/run_claude.py`.

## Switches of the ablation study

The conditions of the ablation study set the environment variables `FINISH_GATE_ABLATE` (parts removed from the final
check) and `AGENT_FLOPY_ABLATE` (the text of the skills hidden). Without these variables the toolkit behaves as
version 2.7.1. The conditions are defined in `../benchmark/harness/run_claude.py`.

## Tests

The tools have tests next to them (`skills_v2/tools/test_*.py`), and each skill has a check script and, for the newer
skills, a self-test in `skills_v2/<name>-builder/scripts/`. They need `mf6` 6.8.1.

```bash
PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python -m pytest skills_v2/tools -q
```
