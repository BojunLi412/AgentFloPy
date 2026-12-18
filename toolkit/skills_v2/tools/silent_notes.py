"""Notes on the options of a simulation that are known to change MF6 results without any message.

Usage:
  python skills_v2/tools/silent_notes.py WS [--max 8] [--min-effect 0.001] [--all] [--json OUT]
  from silent_notes import notes;  lines = notes("ws")          # list[str], every line starts with [INFO]

WS is a simulation folder (mfsim.nam) or a folder holding several (searched 3 levels deep). Only the input files
are read; nothing is run. The exit code is always 0 and every line is [INFO]: these are reminders, not errors.

The evidence is silent_options.json, made by discover_silent.py: every option of every official MF6 6.8.1
example was changed alone, the model was run again, and the change of the saved heads / concentrations /
temperatures was measured. An option is listed here when, in that sweep, switching it gave a normal
termination, no new warning, and different results. For each option the note says whether it is set in THIS
simulation, in how many official models switching it changed the results, how much (as a fraction of the
range of the variable), and the official description. Nothing says the setting here is wrong: the note tells
which choices MF6 will never question.

What is left out: options audit_defaults.py already has a rule for (the table marks them), output-only and
solver options, options whose typical effect is below --min-effect, and everything below the --max strongest
lines (rank = typical effect x share of the models that ran with the change and changed; half weight for an optional array or
block that is not given, which is most often intended). An option whose evidence comes only from
models that also had a less common package (the table's "context", e.g. UZF, a GWF-GWF exchange, a transport
model in the same simulation) is noted only when this simulation has that package too.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

TABLE = Path(__file__).resolve().parent / "silent_options.json"
NCD = {"DIS6": 3, "DISV6": 2, "DISU6": 1}
WHAT = {"HEAD": "head", "CONCENTRATION": "concentration", "TEMPERATURE": "temperature", "STAGE": "stage",
        "PARTICLE-END": "particle end point"}


# ------------------------------------------------------------------------------ MF6 text input
def _toks(line: str) -> list:
    s = line.strip()
    if not s or s.startswith(("#", "!", "//")):
        return []
    return s.replace(",", " ").split()


def _blocks(lines: list) -> list:
    """[(NAME, [token rows])] of the BEGIN ... END blocks of an input file."""
    out, cur = [], None
    for l in lines:
        t = _toks(l)
        if not t:
            continue
        u = t[0].upper()
        if u == "BEGIN" and len(t) > 1 and cur is None:
            cur = (t[1].upper(), [])
        elif u == "END" and cur is not None and len(t) > 1 and t[1].upper() == cur[0]:
            out.append(cur)
            cur = None
        elif cur is not None:
            cur[1].append(t)
    return out


def _read(path: Path) -> list:
    try:
        return Path(path).read_text(errors="replace").splitlines()
    except OSError:
        return []


def components(simdir: Path) -> list:
    """[(component as in the table, e.g. 'gwf-npf', file)] of a simulation, from its name files."""
    simdir = Path(simdir)
    out, seen = [], set()

    def add(comp, file):
        if file not in seen and (simdir / file).is_file():
            seen.add(file)
            out.append((comp, file))

    add("sim-nam", "mfsim.nam")
    for name, rows in _blocks(_read(simdir / "mfsim.nam")):
        for r in rows:
            u = r[0].upper()
            if len(r) < 2:
                continue
            if name == "TIMING" and u == "TDIS6":
                add("sim-tdis", r[1])
            elif name == "MODELS":
                pre = u.rstrip("6").lower()
                add(f"{pre}-nam", r[1])
                for bn, prow in _blocks(_read(simdir / r[1])):
                    if bn == "PACKAGES":
                        for x in prow:
                            if len(x) > 1:
                                add(f"{pre}-{x[0].upper().rstrip('6').lower()}", x[1])
            elif name == "EXCHANGES":
                add("exg-" + u.replace("6", "").replace("-", "").lower(), r[1])
            elif name == "SOLUTIONGROUP" and u in ("IMS6", "EMS6", "PTS6"):
                add("sln-" + u.rstrip("6").lower(), r[1])
    return out


def features(comps: list) -> set:
    """Components plus the structural features the table's "context" uses (as discover_silent.sim_features)."""
    out = {c for c, _ in comps}
    if sum(1 for c, _ in comps if c.endswith("-nam") and c != "sim-nam") >= 2:
        out.add("models>=2")
    if sum(1 for c, _ in comps if c.startswith("sln-")) >= 2:
        out.add("solutions>=2")
    if out & {"gwt-nam", "gwe-nam"}:
        out.add("transport")
    return out


def find_sims(root: Path, depth: int = 3) -> list:
    out = []

    def walk(d: Path, level: int):
        if (d / "mfsim.nam").is_file():
            out.append(d)
        if level >= depth:
            return
        try:
            subs = sorted(p for p in d.iterdir() if p.is_dir() and not p.name.startswith((".", "__")))
        except OSError:
            return
        for s in subs:
            walk(s, level + 1)

    walk(Path(root), 0)
    return out


# ------------------------------------------------------------------------------ the table
def load_table(path: Path | None = None) -> dict | None:
    """{(component, BLOCK, OPTION): [entries]} of the options worth a note (silent in >= 1 model, not output /
    solver settings, no auditor rule). None: the table file is missing or unreadable."""
    try:
        entries = json.loads(Path(path or TABLE).read_text())["entries"]
    except (OSError, ValueError, KeyError, TypeError):
        return None
    out = {}
    for e in entries:
        if e.get("class") != "physics" or e.get("auditor_rule") or e.get("kind") == "row" or not e.get("n_silent"):
            continue
        out.setdefault((e["component"], e["block"].upper(), e["option"]), []).append(e)
    return out


def _state(kind: str, lead: list, block: str, blocks: list, words: set):
    """(is the option present in this file, its value as written) for one table option."""
    rows = [r for name, rs in blocks if name == block for r in rs]
    if kind == "block":
        return any(name == block for name, _ in blocks), ""
    if kind in ("array", "flag-array"):
        names = [b for b, _ in blocks]
        if "GRIDDATA" not in names:
            return False, ""
        rs = next(rs for b, rs in blocks if b == "GRIDDATA")
        for k, r in enumerate(rs):
            if r[0].upper() == lead[0]:
                if len(r) > 1 and r[1].upper() == "LAYERED":
                    return True, "given by layer"
                nxt = rs[k + 1] if k + 1 < len(rs) else []
                return True, (" ".join(nxt[:2]) if nxt and nxt[0].upper() == "CONSTANT" else "array")
        return False, ""
    if kind == "column":
        found = sorted({t.upper() for r in rows for t in r if t.upper() in words})
        return bool(found), "/".join(found)
    for r in rows:
        up = [t.upper() for t in r]
        if up[:1] == lead[:1] and all(x in up for x in lead[1:]):
            return True, " ".join(r[len(lead):]) if len(lead) == 1 else " ".join(r)
    return False, ""


def _pct(x: float) -> str:
    """An effect as a share of the variable's range; beyond 10 times the range as a multiple."""
    if x >= 100:
        return "over 100x"
    if x >= 10:
        return f"{x:.0f}x"
    return f"{100 * x:.0f} %" if x >= 0.1 else f"{100 * x:.2g} %"


def _short(desc: str, n: int = 170) -> str:
    desc = " ".join(desc.split())
    if len(desc) <= n:
        return desc
    cut = desc[:n]
    k = cut.rfind(". ")
    return cut[:k + 1] if k > n // 2 else cut.rsplit(" ", 1)[0] + " ..."


def _pool(es: list) -> dict:
    """Several directions of one option as one piece of evidence (the direction with the strongest record
    gives the typical effect and the example)."""
    def ran(e):                                         # runs MF6 accepted (the loud ones say so themselves)
        return max(e["n_tested"] - e.get("n_loud", 0), 1)

    best = max(es, key=lambda e: e["effect_typical"] * e["n_silent"] / ran(e))
    return {"k": sum(e["n_silent"] for e in es), "n": sum(ran(e) for e in es),
            "loud": sum(e.get("n_loud", 0) for e in es),
            "typ": best["effect_typical"], "max": max(e["effect_max"] for e in es), "best": best}


def collect(sim_dir, table: dict | None = None, min_effect: float = 1e-3) -> list:
    """Every applicable note of one simulation as dicts (score, file, option, present, text), strongest first."""
    sim_dir = Path(sim_dir)
    table = (load_table() or {}) if table is None else table
    by_comp = {}
    for (comp, block, option), es in table.items():
        by_comp.setdefault(comp, []).append((block, option, es))
    comps = components(sim_dir)
    have = features(comps)
    found = {}
    for comp, file in comps:
        if comp not in by_comp:
            continue
        blocks = _blocks(_read(sim_dir / file))
        for block, option, es in by_comp[comp]:
            kinds = {e["kind"] for e in es}
            kind = next((k for k in ("enum", "column", "flag-array") if k in kinds), es[0]["kind"])
            lead = [x.upper() for x in es[0].get("lead") or [option]]
            words = {e["direction"][4:] for e in es if e["direction"].startswith("set:")}
            words |= {w for e in es for w in ((e.get("evidence") or {}).get("from") or "").upper().split("/")
                      if kind == "column"}
            present, value = _state(kind, lead, block, blocks, words)
            if kind == "column" and not present:
                continue                                    # the package has no such list here
            if kind == "record" and len(lead) > 1 and not present:
                base, _ = _state("keyword", lead[:1], block, blocks, set())
                if not base:
                    continue                                # a sub-keyword of a record that is not there
            # the directions that describe switching the option from its state HERE
            if kind in ("keyword", "record", "block"):
                pick = [e for e in es if e["direction"] == ("remove" if present else "add")] or es
            elif kind == "array":
                pick = es
            elif kind == "flag-array":
                pick = [e for e in es if "CONSTANT " + e["direction"][4:] != value.upper()]
            elif kind in ("enum", "column"):
                now = value.upper().split()[0] if value else ""
                pick = [e for e in es if e["direction"] != f"set:{now}" and (present or e["direction"] != "remove")]
            else:                                           # value
                pick = [e for e in es if (e["direction"] == "remove") == present] or es
            # evidence counts only where it was found with the same kind of model: an option that changed results
            # only in models that also had, say, UZF or a GWF-GWF exchange is not noted for a model without it
            pick = [e for e in pick if e["n_silent"] and set(e.get("context") or []) <= have]
            if not pick:
                continue
            p = _pool(pick)
            score = p["typ"] * p["k"] / max(p["n"], 1)
            if kind in ("array", "block") and not present:
                score *= 0.5                                # a missing optional array is most often intended
            if p["typ"] < min_effect:
                continue
            ev = p["best"].get("evidence") or {}
            what = WHAT.get((ev.get("variable") or "").upper(), "result")
            d = p["best"]["direction"]
            kn = f"{p['k']} of {p['n']}"
            if kind == "block":
                text = (f"the {option} block is given. Removing it changed the results of {kn} official example models"
                        if present else f"the {option} block is not given (MF6 defaults). In {kn} official example "
                        "models that have it, removing it changed the results")
            elif kind == "array":
                text = (f"{option} is {value if value != 'array' else 'given as an array'}. Leaving it out (MF6 default) "
                        f"changed the results of {kn} official example models that give it" if present else
                        f"{option} is not given: MF6 uses its default. In {kn} official example models that give it, "
                        "leaving it out changed the results")
            elif kind == "flag-array":
                text = (f"{option} is {value if present and value != 'array' else 'given as an array'}. Setting it to "
                        f"{d[4:]} everywhere changed the results of {kn} official example models")
            elif kind in ("enum", "column"):
                alts = sorted({e["direction"][4:] for e in pick if e["direction"].startswith("set:")})
                alts += ["the default"] if any(e["direction"] == "remove" for e in pick) else []
                text = ((f"{option} is {value.upper()}" if present else f"{option} is not set (MF6 default)")
                        + f". Another choice{' (' + ', '.join(alts[:6]) + ')' if alts else ''} changed the results of "
                        f"{kn} official example model runs")
            else:
                now = f"{option} is set{' to ' + value if value and kind == 'value' else ''}" if present \
                    else f"{option} is not set (MF6 default)"
                to = f" (to {ev['to']})" if kind == "value" and ev.get("to") not in (None, "", "absent", "present") else ""
                if present and d == "remove":
                    text = f"{now}. Removing it changed the results of {kn} official example models that set it"
                elif present:
                    text = f"{now}. Adding it changed the results of {kn} official example models that lacked it"
                elif d == "remove":
                    text = (f"{now}. In {kn} official example models that set it, removing it changed the results")
                else:
                    text = f"{now}. Setting it{to} changed the results of {kn} official example models"
            text += (f", with no MF6 message (typical {_pct(p['typ'])}, largest {_pct(p['max'])} of the {what} range"
                     + (f"; e.g. {ev['simulation']}" if ev.get("simulation") else "")
                     + (f"; MF6 refused it loudly in {p['loud']} more" if p["loud"] else "") + ")."
                     + (f" Official: {_short(p['best'].get('description', ''))}" if p["best"].get("description") else ""))
            key = (comp, block, option, present, value)
            if key in found:
                found[key]["files"].append(file)
            else:
                found[key] = {"score": score, "component": comp, "files": [file], "block": block, "option": option,
                              "present": present, "value": value, "n_silent": p["k"], "n_tested": p["n"],
                              "effect_typical": p["typ"], "effect_max": p["max"], "text": text.strip()}
    return sorted(found.values(), key=lambda d: (-d["score"], d["component"], d["option"]))


def notes(sim_dir, max_lines: int = 8, min_effect: float = 1e-3, table: dict | None = None) -> list:
    """[INFO] lines for one simulation folder: the strongest max_lines notes, then one line counting the rest."""
    sim_dir = Path(sim_dir)
    if not (sim_dir / "mfsim.nam").is_file():
        return [f"[INFO] silent-options: no mfsim.nam in {sim_dir}, nothing to note"]
    table = load_table() if table is None else table
    if table is None:
        return ["[INFO] silent-options: no evidence table (silent_options.json); run discover_silent.py distill"]
    items = collect(sim_dir, table, min_effect)
    out = []
    for d in items[:max_lines] if max_lines else items:
        files = d["files"][0] + (f" (+{len(d['files']) - 1} more)" if len(d["files"]) > 1 else "")
        out.append(f"[INFO] silent-option {d['component']} {files}: {d['text']}")
    if max_lines and len(items) > max_lines:
        out.append(f"[INFO] silent-options: {len(items) - max_lines} weaker notes not shown (--all lists them)")
    if not items:
        out.append("[INFO] silent-options: none of the options known to change results silently applies here")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--max", type=int, default=8, help="lines per simulation (default 8)")
    ap.add_argument("--min-effect", type=float, default=1e-3,
                    help="smallest typical effect noted, as a fraction of the variable's range (default 0.001)")
    ap.add_argument("--all", action="store_true", help="no cap on the number of lines")
    ap.add_argument("--json", type=Path, help="also write the notes as JSON")
    a = ap.parse_args(argv)
    root = a.ws.resolve()
    sims = find_sims(root)
    table = load_table()
    if not sims:
        print(f"[INFO] silent-options: no mfsim.nam in {root} (3 levels)")
        return 0
    dump = []
    for s in sims:
        if len(sims) > 1:
            print(f"== {s.relative_to(root) if s != root else '.'}")
        for line in notes(s, 0 if a.all else a.max, a.min_effect, table):
            print(line)
        if a.json:
            dump += [dict(d, sim=str(s.relative_to(root)) if s != root else ".") for d in collect(s, table, a.min_effect)]
    if a.json:
        a.json.write_text(json.dumps(dump, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
