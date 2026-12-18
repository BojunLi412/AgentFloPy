"""Where everything is.

Every task set has a short name, used by --bench and in the name of its run folder, and a folder under tasks/:

    short name   folder under tasks/     run folder (next to the repository)   content
    bench3       development_133         bench3_runs     133 development tasks (easy, medium, hard)
    expert       heldout_expert_24       expert_runs      24 held-out expert-tier tasks
    bench4       heldout_general_60      bench4_runs      60 held-out tasks
    bench5       coverage_94             bench5_runs      94 tasks: 80 held-out + 14 development
    frontier     pilot_frontier_8        frontier_runs     8 pilot tasks (development)
    research     pilot_research_3        research_runs     3 score-graded pilot tasks (development)
    real         published_models        real_runs       tasks on published USGS models; the truth is USGS's (tier P)

The short names are the order in which the sets were built; they are kept because the run folders and the
condition names of all existing runs use them.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]      # the repository (Agent-FloPy-bench)
B = ROOT.parent                                   # the run folders (<short name>_runs) live here
HARNESS = ROOT / "harness"
SETS = {"bench3": "development_133", "expert": "heldout_expert_24", "bench4": "heldout_general_60",
        "bench5": "coverage_94", "frontier": "pilot_frontier_8", "research": "pilot_research_3",
        "real": "published_models"}


def set_dir(name: str) -> Path:
    """Folder of a task set: tasks.jsonl, prompts/, inputs/, key/, ref/."""
    return ROOT / "tasks" / SETS[name]


def runs_dir(name: str) -> Path:
    return B / f"{name}_runs"
