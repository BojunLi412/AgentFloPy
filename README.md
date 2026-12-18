# AgentFloPy

AgentFloPy is an LLM agent that builds, runs, and checks MODFLOW 6 groundwater models through FloPy from natural
language problem descriptions. This repository holds the material of the paper

> Li, B., Liu, Y., Song, W., Bi, T., He, Y., Luo, J. AgentFloPy: an LLM agent for building groundwater models from
> natural language problem descriptions. Manuscript, 2026.

| Folder | Content |
|---|---|
| [`toolkit/`](toolkit/) | The toolkit of the agent, version 2.7.1 as evaluated: 25 modeling skills, deterministic tools, and the mandatory final check |
| [`benchmark/`](benchmark/) | The benchmark: 328 groundwater modeling problems with their requests, input files, reference values, and reference scripts; the harness that ran and graded the experiments |
| [`benchmark/results/`](benchmark/results/) | One row for each of the 7,255 runs of the study, with every reported value and its error |
| [`benchmark/paper/`](benchmark/paper/) | The data and the scripts of the figures of the paper |

## How the agent works

A request in natural language is processed in one session of a coding agent runtime (Claude Code in the paper) that
works in a sandbox with Python, FloPy, and MODFLOW 6. The LLM writes the FloPy script itself. The toolkit supplies
what the LLM does not reliably know:

- **Skills** (`toolkit/skills_v2/<name>-builder/`): modeling knowledge for one model type, package, or workflow. Each
  rule was reproduced by model runs, and each skill has a verified template and a check script.
- **Tools** (`toolkit/skills_v2/tools/`): deterministic programs for steps with one correct result, such as unit
  conversion, the audit of default values, and the reading of results from the MODFLOW 6 output.
- **Final check** (`toolkit/skills_v2/tools/finish_gate.py`): eight checks of the finished model and its answer. In
  the paper it runs as a Stop hook of the runtime, so a session cannot end before the check has run.

`toolkit/AGENTS.md` is the instruction file that the LLM reads at the start of a session.

## Requirements

- Python 3.12 with the packages of `toolkit/requirements.lock` (FloPy 3.11.0)
- MODFLOW 6.8.1 (`mf6` and `libmf6`), for example installed with FloPy's `get-modflow`
- For the channel flow and overland flow problems only: the MODFLOW 6 development build 6.9.0.dev0
  (`toolkit/scripts/get_mf6_develop.sh`)
- For the agent: a coding agent runtime. The paper used Claude Code 2.1.296.

## Paths

The study ran on one cluster, and many scripts, requests, and records name absolute paths. In this repository these
paths are rewritten to the single prefix `/opt/agentflopy`. To run a script unchanged, create this layout (symbolic
links are sufficient):

| Path | Content |
|---|---|
| `/opt/agentflopy/envs/flopy` | the Python environment, with `mf6` 6.8.1 and `libmf6.so` in `bin/` |
| `/opt/agentflopy/envs/mf6-develop` | the MODFLOW 6 development build (`mf6`, `libmf6.so`) |
| `/opt/agentflopy/mf6.8.1_linux` | the MODFLOW 6.8.1 distribution (`doc/`, `dfns/`) |
| `/opt/agentflopy/Agent-FloPy` | `toolkit/` of this repository |
| `/opt/agentflopy/Agent-FloPy-bench` | `benchmark/` of this repository |
| `/opt/agentflopy/published_models` | the five published models, downloaded from the USGS data releases (see `benchmark/README.md`) |
| `/opt/agentflopy/<set>_runs` | run folders that the harness writes |

## Quick start

```bash
python3.12 -m venv /opt/agentflopy/envs/flopy
/opt/agentflopy/envs/flopy/bin/pip install -r toolkit/requirements.lock
/opt/agentflopy/envs/flopy/bin/get-modflow --repo modflow6 --release-id 6.8.1 /opt/agentflopy/envs/flopy/bin

# the skill selector: which skills and rules apply to a model with these parts
cd toolkit
/opt/agentflopy/envs/flopy/bin/python skills_v2/tools/skill.py GWF GWT MAW SSM

# the index of the benchmark and the results of the paper
head ../benchmark/problems.csv
```

To use the agent, start the coding agent runtime in `toolkit/`, so that it reads `AGENTS.md`, and describe the
groundwater problem. `toolkit/claude_settings.example.json` shows the hook that enforces the final check.

## Use of the benchmark for training

The problems and their reference solutions are published so that the results can be checked and other agents can be
compared. Please do not include the files under `benchmark/` in the training data of language models: a model
that has seen the reference values can no longer be tested with them. The notice and its identifier are in
[`benchmark/README.md`](benchmark/README.md).

## License

MIT License; see [`LICENSE`](LICENSE). The five published models of the U.S. Geological Survey are not part of this
repository and keep the terms of their data releases.

## Citation

See [`CITATION.cff`](CITATION.cff).
