"""Automatic discovery of silent, result-changing MODFLOW 6 options by differential testing of the simulator.

Take an official example that runs. Change ONE option of ONE input file, run again, and compare:
  loud       the run fails, times out, or MF6 prints a warning the baseline did not print
  no effect  the run ends normally and every saved dependent variable is unchanged (or within solver noise)
  SILENT     the run ends with "Normal termination", no new warning, and the results differ
Done for every package file of every example and every option its definition file (dfn) allows, this gives an
evidence table of the options a modeller must get right and will not be told about. No language model is used.

Usage (python = the flopy environment; MF6 6.8.1):
  python skills_v2/tools/discover_silent.py sweep   [--jobs 12] [--only REGEX] [--work DIR] [--list]
  python skills_v2/tools/discover_silent.py distill [--results F] [--table skills_v2/tools/silent_options.json]
  python skills_v2/tools/discover_silent.py report  [--results F] [--out scratch/silent_eval/SUMMARY.txt]
Without a sub-command (the form used under srun) it runs `sweep` with the defaults.

sweep    results are appended to scratch/silent_eval/results.jsonl (one JSON line per baseline / variant), so a
         run that is killed (pre-empted queue) continues where it stopped. Work is done on copies in a scratch
         folder (default: the node's temp folder) that is removed at the end; the distribution is only read.
distill  results.jsonl -> silent_options.json: one entry per (component, block, option, direction).
report   the plain-text summary.

What is varied (all derived from the dfn files, nothing is listed by hand):
  keyword      an optional keyword of a keyword block (OPTIONS, and e.g. STO PERIOD, IMS NONLINEAR/LINEAR, the
               SOLUTIONGROUP of mfsim.nam): added when absent, removed when present
  value        an optional valued option that is present: removed (back to the MF6 default); absent numeric
               options with a documented default d: added as 2 x d; with values named in the description
               ("should be set to", "is set to", "a constant of"): added with those
  enum         a string option with a `valid` list: every other valid value (and string options whose
               description names the choices: TIME_UNITS, LENGTH_UNITS, IMS methods)
  record       keyword records (NEWTON [UNDER_RELAXATION], XT3D [RHS], VARIABLECV [DEWATERED], ...): the record
               and each optional sub-keyword, added / removed
  array        an optional GRIDDATA array that is present: removed (default); an integer flag array with a
               default_value (ICELLTYPE, ICONVERT): set to that default
  block        a block whose variables are all optional in the dfn: removed
  column       a list column whose allowed words the description names as `WORD--...` (MAW CONDEQN, LAK
               CLAKTYPE / COUTTYPE, CSUB CDELAY): every other allowed word, in all rows
  row          a row of a list of free length in a package file (SSM SOURCES / FILEINPUT, FMI PACKAGEDATA):
               removed
  probe        not an option: the solver tolerances x 0.1 and CG -> BICGSTAB, to measure each model's solver
               noise; an effect counts as a change only above max(--thr, --noise-mult x that noise)
Not varied: output control (OC) and FILEOUT records, file names, OBS, grid packages' arrays, list data (stress
rates, cell lists), sub-files (TS, TAS, TVK, ATS ...), string options without a `valid` list, numeric options
without a documented default, dev_ options.
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import mmap
import os
import re
import shutil
import signal
import socket
import struct
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DIST = Path(os.environ.get("MF6_DIST", "/opt/agentflopy/mf6.8.1_linux"))
MF6 = os.environ.get("MF6_EXE", "/opt/agentflopy/envs/flopy/bin/mf6")
EVAL = REPO / "scratch" / "silent_eval"
TABLE = HERE / "silent_options.json"
NORMAL = "Normal termination of simulation"
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?"
GRID_FT = ("dis", "disv", "disu", "dis2d", "disv1d", "disv2d")
NCD = {"DIS6": 3, "DISV6": 2, "DISU6": 1}
THR = 1e-5            # smallest relative effect reported as a change
NOISE_MULT = 10.0     # ... and it must exceed this many times the model's solver noise

# Options the hand-written auditor (audit_defaults.py) already has a rule for: (component, OPTION) -> rule id.
AUDITOR = {
    ("gwt-dsp", "ATH2"): "dsp-ath2", ("gwe-cnd", "ATH2"): "dsp-ath2", ("gwt-dsp", "ATV"): "dsp-ath2",
    ("gwe-cnd", "ATV"): "dsp-ath2",
    ("gwf-sto", "ICONVERT"): "sto-iconvert",
    ("gwf-sto", "STEADY-STATE"): "sto-transient", ("gwf-sto", "TRANSIENT"): "sto-transient",
    ("gwf-sto", "PERIOD"): "sto-transient",
    ("gwf-sto", "STORAGECOEFFICIENT"): "sto-ss",
    ("gwt-ssm", "SOURCES"): "ssm-missing", ("gwe-ssm", "SOURCES"): "ssm-missing",
    ("gwt-ssm", "FILEINPUT"): "ssm-missing", ("gwe-ssm", "FILEINPUT"): "ssm-missing",
    ("gwf-lak", "TIME_CONVERSION"): "lak-sfr-units", ("gwf-lak", "LENGTH_CONVERSION"): "lak-sfr-units",
    ("gwf-sfr", "TIME_CONVERSION"): "lak-sfr-units", ("gwf-sfr", "LENGTH_CONVERSION"): "lak-sfr-units",
    ("gwf-sfr", "UNIT_CONVERSION"): "lak-sfr-units",
    ("gwt-mst", "SORPTION"): "mst-keywords", ("gwt-mst", "FIRST_ORDER_DECAY"): "mst-keywords",
    ("gwt-mst", "ZERO_ORDER_DECAY"): "mst-keywords", ("gwt-mst", "DISTCOEF"): "mst-keywords",
    ("gwt-mst", "BULK_DENSITY"): "mst-keywords", ("gwt-mst", "SP2"): "mst-keywords",
    ("gwt-mst", "DECAY"): "mst-keywords", ("gwt-mst", "DECAY_SORBED"): "mst-decay-sorbed",
    ("gwt-ist", "SORPTION"): "mst-keywords", ("gwt-ist", "FIRST_ORDER_DECAY"): "mst-keywords",
    ("gwt-ist", "ZERO_ORDER_DECAY"): "mst-keywords", ("gwt-ist", "DISTCOEF"): "mst-keywords",
    ("gwt-ist", "BULK_DENSITY"): "mst-keywords", ("gwt-ist", "SP2"): "mst-keywords",
    ("gwt-ist", "DECAY"): "mst-keywords", ("gwt-ist", "DECAY_SORBED"): "mst-decay-sorbed",
    ("gwt-ist", "CIM"): "ist-cim",
    ("gwf-csub", "HEAD_BASED"): "csub-pcs0", ("gwf-csub", "INITIAL_PRECONSOLIDATION_HEAD"): "csub-pcs0",
    ("gwf-csub", "SPECIFIED_INITIAL_INTERBED_STATE"): "csub-pcs0",
    ("gwf-csub", "SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS"): "csub-pcs0",
    ("gwf-maw", "CONDEQN"): "maw-skin",
    ("gwf-wel", "AUTO_FLOW_REDUCE"): "wel-afr",
}


# ================================================================================================
# definition files
# ================================================================================================
@dataclass
class Var:
    name: str
    block: str
    kind: str                 # keyword string integer double record recarray keystring other
    members: list
    valid: list
    optional: bool | None
    in_record: bool
    tagged: bool | None
    shape: str
    default: str | None
    desc: str
    block_var: bool
    array: bool
    preserve_case: bool


def clean_tex(s: str) -> str:
    s = re.sub(r"\$\s*([0-9.]+)\s*\\times\s*10\^\{?\s*(-?\d+)\s*\}?\s*\$", lambda m: f"{m.group(1)}e{m.group(2)}", s)
    s = s.replace("\\_", "_").replace("``", '"').replace("''", '"').replace("~", " ")
    s = re.sub(r"\\(?:citep?|citet|ref|label)\{[^}]*\}", "", s)
    s = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", s)
    s = s.replace("$", "").replace("\\", "")
    return re.sub(r"\s+", " ", s).strip()


class Dfn:
    def __init__(self, stem: str, variables: list):
        self.stem = stem
        self.vars = variables

    def blocks(self) -> list:
        out = []
        for v in self.vars:
            if v.block not in out:
                out.append(v.block)
        return out

    def top(self, block: str) -> list:
        return [v for v in self.vars if v.block == block and not v.in_record and not v.block_var]

    def member(self, block: str, name: str):
        hit = [v for v in self.vars if v.block == block and v.name == name]
        rec = [v for v in hit if v.in_record]
        return (rec or hit or [None])[0]

    def repeating(self, block: str) -> bool:
        return any(v.block == block and v.block_var for v in self.vars)

    def find(self, block: str, name: str):
        hit = [v for v in self.vars if v.block == block and v.name.upper() == name.upper()]
        return hit[0] if hit else None


def _stanzas(path: Path) -> list:
    out, cur = [], None
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("#"):
            continue
        if not line.strip():
            if cur:
                out.append(cur)
            cur = None
            continue
        k, _, v = line.partition(" ")
        cur = cur or {}
        cur[k] = v.strip()
    if cur:
        out.append(cur)
    return out


def load_dfns(dfn_dir: Path | None = None) -> dict:
    dfn_dir = Path(dfn_dir or DIST / "dfns")
    common = {s["name"]: s.get("description", "") for s in _stanzas(dfn_dir / "common.dfn") if "name" in s}
    out = {}
    for f in sorted(dfn_dir.glob("*.dfn")):
        if f.name == "common.dfn":
            continue
        vs = []
        for s in _stanzas(f):
            if "name" not in s or "block" not in s:
                continue
            t = s.get("type", "").split()
            kind = {"keyword": "keyword", "string": "string", "integer": "integer", "double": "double",
                    "record": "record", "recarray": "recarray", "keystring": "keystring"}.get(t[0] if t else "", "other")
            members = t[1:] if kind in ("record", "recarray", "keystring") else []
            desc = s.get("description", "")
            if desc.startswith("REPLACE "):
                m = re.match(r"REPLACE\s+(\S+)\s*(\{.*\})?", desc)
                desc = common.get(m.group(1), "") if m else ""
                if m and m.group(2):
                    try:
                        for a, b in ast.literal_eval(m.group(2)).items():
                            desc = desc.replace(a, b)
                    except (ValueError, SyntaxError):
                        pass
            opt = {"true": True, "false": False}.get(s.get("optional", "").lower())
            tag = {"true": True, "false": False}.get(s.get("tagged", "").lower())
            vs.append(Var(s["name"], s["block"], kind, members, s.get("valid", "").split(), opt,
                          s.get("in_record", "").lower() == "true", tag, s.get("shape", ""), s.get("default_value"),
                          clean_tex(desc), s.get("block_variable", "").lower() == "true",
                          s.get("reader", "") == "readarray", s.get("preserve_case", "").lower() == "true"))
        out[f.stem] = Dfn(f.stem, vs)
    return out


def _fnum(s):
    try:
        return float(str(s).lower().replace("d", "e"))
    except ValueError:
        return None


def documented_default(v: Var):
    """The MF6 default of a numeric option: the dfn default_value, else what the description states."""
    if v.default is not None and _fnum(v.default) is not None:
        return _fnum(v.default)
    word = {"zero": 0.0, "one third": 1.0 / 3.0}
    val = rf"({NUM}|zero|one third)"
    for pat in (rf"[Bb]y default,? [A-Z_0-9 ]*?\bis (?:equal to )?{val}",
                rf"default value (?:of |is |for [A-Z_0-9]+ is ){val}",
                rf"is set to {val} if not specified"):
        m = re.search(pat, v.desc)
        if m:
            g = m.group(1).rstrip(".")
            return word[g] if g in word else _fnum(g)
    return None


def described_values(v: Var) -> list:
    """Values the official description names for an option that has no stated default (never 0 or 1)."""
    d = re.sub(r"(?<=\d),(?=\d{3}\b)", "", v.desc)
    vals = []
    for m in re.finditer(rf"(?:should be set to|[Aa] constant of|{v.name.upper()} is set to)\s+((?:{NUM}(?:, and |, | and )?)+)", d):
        for x in re.findall(NUM, m.group(1)):
            f = _fnum(x.rstrip("."))
            if f is not None and f not in (0.0, 1.0) and f not in vals:
                vals.append(f)
    return vals[:1] + vals[-1:] if len(vals) > 1 else vals


def described_words(v: Var) -> list:
    """Allowed words of a list column that the description names as `WORD--explanation`."""
    return list(dict.fromkeys(re.findall(r"\b([A-Z][A-Z0-9_]+)\s?--", v.desc)))


def described_choices(v: Var) -> list:
    """Choices of a string option without a `valid` list that its description names: a quoted list
    ('may be "feet", "meters", or "centimeters"') or `WORD - explanation` items (IMS)."""
    m = re.search(r'(?:may be|can be|must be|are|is)\s+((?:"[A-Za-z_\-]+"(?:, or |, and |, | or | and )?){2,})', v.desc)
    if m:
        return [x.upper() for x in re.findall(r'"([A-Za-z_\-]+)"', m.group(1))]
    w = list(dict.fromkeys(re.findall(r"(?:^|\. )([A-Z][A-Z0-9_]+) - ", v.desc)))
    return w if len(w) > 1 else []


def one_line(desc: str, n: int = 240) -> str:
    desc = desc.strip()
    if len(desc) <= n:
        return desc
    cut = desc[:n]
    k = max(cut.rfind(". "), cut.rfind("; "))
    return (cut[:k + 1] if k > n // 2 else cut.rsplit(" ", 1)[0] + " ...").strip()


# ================================================================================================
# MF6 text input
# ================================================================================================
def toks(line: str) -> list:
    s = line.strip()
    if not s or s.startswith(("#", "!", "//")):
        return []
    return s.replace(",", " ").split()


@dataclass
class Blk:
    name: str
    header: list
    i0: int
    i1: int


def find_blocks(lines: list) -> list:
    out, cur = [], None
    for i, l in enumerate(lines):
        t = toks(l)
        if len(t) < 2:
            continue
        u = t[0].upper()
        if u == "BEGIN" and cur is None:
            cur = Blk(t[1].upper(), t[2:], i, -1)
        elif u == "END" and cur is not None and t[1].upper() == cur.name:
            cur.i1 = i
            out.append(cur)
            cur = None
    return out


def read_lines(path: Path) -> list:
    return Path(path).read_text(errors="replace").splitlines()


def sim_components(simdir: Path) -> list:
    """[{comp (dfn stem), file (relative), model, ncd}] of one simulation folder, from its name files."""
    out, seen = [], set()

    def add(comp, file, model="", ncd=0):
        if file not in seen and (simdir / file).is_file():
            seen.add(file)
            out.append({"comp": comp, "file": file, "model": model, "ncd": ncd})

    lines = read_lines(simdir / "mfsim.nam")
    add("sim-nam", "mfsim.nam")
    for b in find_blocks(lines):
        rows = [r for r in (toks(l) for l in lines[b.i0 + 1:b.i1]) if r]
        for r in rows:
            u = r[0].upper()
            if b.name == "TIMING" and u == "TDIS6" and len(r) > 1:
                add("sim-tdis", r[1])
            elif b.name == "MODELS" and len(r) > 1:
                pre = u.rstrip("6").lower()
                mname = r[2] if len(r) > 2 else Path(r[1]).stem
                try:
                    ml = read_lines(simdir / r[1])
                except OSError:
                    continue
                prows = []
                for mb in find_blocks(ml):
                    if mb.name == "PACKAGES":
                        prows = [x for x in (toks(l) for l in ml[mb.i0 + 1:mb.i1]) if len(x) > 1]
                ncd = next((NCD[x[0].upper()] for x in prows if x[0].upper() in NCD), 0)
                add(f"{pre}-nam", r[1], mname, ncd)
                for x in prows:
                    add(f"{pre}-{x[0].upper().rstrip('6').lower()}", x[1], mname, ncd)
            elif b.name == "EXCHANGES" and len(r) > 1:
                add("exg-" + u.replace("6", "").replace("-", "").lower(), r[1])
            elif b.name == "SOLUTIONGROUP" and len(r) > 1 and u in ("IMS6", "EMS6", "PTS6"):
                add("sln-" + u.rstrip("6").lower(), r[1])
    return out


# ================================================================================================
# variants: one option of one file changed
# ================================================================================================
def _lead(dfn: Dfn, v: Var) -> list:
    """The upper-case tokens an input line of variable v starts with."""
    if v.kind != "record":
        return [v.name.upper()]
    pre = []
    for mn in v.members:
        m = dfn.member(v.block, mn)
        if m is not None and m.kind == "keyword" and m.optional is not True:
            pre.append(mn.upper())
        else:
            break
    return pre or [v.members[0].upper()]


def _cls(comp: str, name: str) -> str:
    if comp.startswith("sln-"):
        return "solver"
    if re.match(r"(print_|save_|export_)", name) or name.endswith("print_option") or name in ("nogrb", "boundnames"):
        return "output"
    return "physics"


def _fmt(x: float, integer: bool) -> str:
    return str(int(round(x))) if integer else repr(float(x))


def enumerate_file(comp: str, dfn: Dfn, lines: list, ncd: int = 0) -> list:
    """Every one-option variant of one input file: dicts {block, option, kind, op, value, from, cls, lead, edits};
    edits = [(i0, i1, new lines)] replaces lines[i0:i1]."""
    out = []
    ft = comp.split("-", 1)[1]
    if ft == "oc":
        return out
    blks = find_blocks(lines)

    def add(block, option, kind, op, value, frm, edits, cls, lead):
        out.append({"block": block.upper(), "option": option, "kind": kind, "op": op, "value": value, "from": frm,
                    "cls": cls, "lead": lead, "edits": edits})

    # ---------------------------------------------------------------- keyword / value / enum / record
    for bname in dfn.blocks():
        tops = [v for v in dfn.top(bname) if v.kind in ("keyword", "string", "integer", "double", "record")
                and not v.array]
        if not tops:
            continue
        inst = [b for b in blks if b.name == bname.upper()]
        rep = dfn.repeating(bname)
        if not inst and bname != "options":
            continue
        blk = inst[0] if inst else None
        leads = {id(v): _lead(dfn, v) for v in tops}
        present = defaultdict(list)
        if blk is not None:
            for i in range(blk.i0 + 1, blk.i1):
                t = [x.upper() for x in toks(lines[i])]
                best = None
                for v in tops:
                    p = leads[id(v)]
                    if t[:len(p)] == p and (best is None or len(p) > len(leads[id(best)])):
                        best = v
                if best is not None:
                    present[id(best)].append(i)
        for v in tops:
            if v.name.startswith("dev_"):
                continue
            mem = [dfn.member(bname, m) for m in v.members] if v.kind == "record" else []
            if v.kind == "record" and (None in mem or any(m.name == "fileout" for m in mem)):
                continue
            ld = leads[id(v)]
            if ld[0] == "OBS6" or (v.kind == "string" and v.preserve_case):
                continue
            name = " ".join(ld) if v.kind == "record" else v.name.upper()
            cls = _cls(comp, v.name)
            allkw = v.kind == "record" and all(m.kind == "keyword" for m in mem)
            subs = [m for m in mem if m.kind == "keyword" and m.optional is True] if allkw else []
            idx = present.get(id(v), [])
            optional = v.optional is True or (v.optional is None and bname == "options")
            if idx:
                t = toks(lines[idx[0]])
                cur = " ".join(t)
                kind = "keyword" if v.kind == "keyword" else "record" if v.kind == "record" else "value"
                if optional:
                    add(bname, name, kind, "remove", "", cur, [(i, i + 1, []) for i in idx], cls, ld)
                choices = v.valid or (described_choices(v) if v.kind == "string" else [])
                if v.kind == "string" and choices:
                    now = t[1].upper() if len(t) > 1 else ""
                    for alt in choices:
                        if alt.upper() != now:
                            add(bname, name, "enum", f"set:{alt.upper()}", alt.upper(), cur,
                                [(idx[0], idx[0] + 1, [f"  {name} {alt.upper()}"])], cls, ld)
                for m in subs:
                    up = [x.upper() for x in t]
                    sub = m.name.upper()
                    if sub in up:
                        new = " ".join(x for x in t if x.upper() != sub)
                        add(bname, f"{name} {sub}", "record", "remove", "", cur, [(idx[0], idx[0] + 1, ["  " + new])],
                            cls, ld + [sub])
                    else:
                        add(bname, f"{name} {sub}", "record", "add", "", cur,
                            [(idx[0], idx[0] + 1, [f"  {cur} {sub}"])], cls, ld + [sub])
                continue
            # ---- absent
            new = []
            if v.kind == "keyword":
                if not rep:
                    new.append(("keyword", "add", "", name))
            elif v.kind == "string" and (v.valid or described_choices(v)):
                new += [("enum", f"set:{a.upper()}", a.upper(), f"{name} {a.upper()}")
                        for a in (v.valid or described_choices(v))]
            elif v.kind in ("integer", "double") and not v.shape.strip("() "):
                d = documented_default(v)
                integer = v.kind == "integer"
                if d is not None and d != 0:
                    val = _fmt(2 * d, integer)
                    new.append(("value", "set:2x-default", val, f"{name} {val}"))
                elif d is None:
                    for x in described_values(v):
                        val = _fmt(x, integer)
                        new.append(("value", f"set:{val}", val, f"{name} {val}"))
            elif v.kind == "record" and not rep:
                req = [m for m in mem if m.optional is not True]
                if req and all(m.kind == "keyword" for m in req):
                    new.append(("record", "add", "", " ".join(m.name.upper() for m in req)))
            for kind, op, value, text in new:
                if blk is not None:
                    ed = [(blk.i0 + 1, blk.i0 + 1, ["  " + text])]
                else:
                    first = min((b.i0 for b in blks), default=0)
                    ed = [(first, first, ["BEGIN OPTIONS", "  " + text, "END OPTIONS", ""])]
                add(bname, name, kind, op, value, "absent", ed, cls, ld)

    if ft in GRID_FT:
        return out
    # ---------------------------------------------------------------- arrays (GRIDDATA)
    arrs = {v.name.lower(): v for v in dfn.top("griddata") if v.array}
    for blk in [b for b in blks if b.name == "GRIDDATA"] if arrs else []:
        starts = [i for i in range(blk.i0 + 1, blk.i1) if (toks(lines[i]) or [""])[0].lower() in arrs]
        for k, i in enumerate(starts):
            j = starts[k + 1] if k + 1 < len(starts) else blk.i1
            v = arrs[toks(lines[i])[0].lower()]
            name = v.name.upper()
            if v.optional is True:
                add("griddata", name, "array", "remove", "", "present", [(i, j, [])], "physics", [name])
            d = _fnum(v.default) if v.default is not None else None
            if v.kind == "integer" and d is not None:
                body = [toks(l) for l in lines[i + 1:j]]
                body = [t for t in body if t]
                const = [t for t in body if t[0].upper() == "CONSTANT"]
                same = bool(body) and len(const) == len(body) and all(len(t) > 1 and _fnum(t[1]) == d for t in const)
                if not same and all(t[0].upper() in ("INTERNAL", "CONSTANT") or _fnum(t[0]) is not None for t in body):
                    vals = [_fnum(x) for t in body if t[0].upper() not in ("INTERNAL", "CONSTANT") for x in t]
                    vals += [_fnum(t[1]) for t in const if len(t) > 1]
                    same = bool(vals) and all(x == d for x in vals)
                if not same:
                    val = _fmt(d, True)
                    add("griddata", name, "flag-array", f"set:{val}", val, "array",
                        [(i, j, [f"  {v.name}", f"    CONSTANT {val}"])], "physics", [name])
    # ---------------------------------------------------------------- blocks that are optional as a whole
    for bname in dfn.blocks():
        if bname in ("options", "dimensions"):
            continue
        tops = dfn.top(bname)
        inst = [b for b in blks if b.name == bname.upper()]
        if tops and inst and all(v.optional is True for v in tops):
            add(bname, bname.upper(), "block", "remove", "", f"{len(inst)} block(s)",
                [(b.i0, b.i1 + 1, []) for b in inst], "physics", [bname.upper()])
    # ---------------------------------------------------------------- rows of lists of free length (SSM SOURCES ...)
    if ft != "nam":
        for rec in dfn.vars:
            if rec.kind != "recarray" or rec.in_record or rec.shape.strip() or rec.block in ("period", "perioddata"):
                continue
            inst = [b for b in blks if b.name == rec.block.upper()]
            if len(inst) != 1:
                continue
            rows = [(i, toks(lines[i])) for i in range(inst[0].i0 + 1, inst[0].i1)]
            rows = [(i, t) for i, t in rows if t]
            if not 1 <= len(rows) <= 8 or any(t[0].upper().startswith("OPEN/CLOSE") for _, t in rows):
                continue
            for i, t in rows:
                add(rec.block, f"{rec.block.upper()} row", "row", "remove", t[0].upper(), " ".join(t), [(i, i + 1, [])],
                    "physics", [rec.block.upper()])
    # ---------------------------------------------------------------- list columns with named choices
    for v in dfn.vars:
        if not v.in_record or v.kind != "string" or v.valid:
            continue
        words = described_words(v)
        if len(words) < 2:
            continue
        rec = next((r for r in dfn.top(v.block) if r.kind == "recarray" and v.name in r.members), None)
        inst = [b for b in blks if b.name == v.block.upper()]
        if rec is None or len(inst) != 1:
            continue
        col = 0
        for m in rec.members:
            if m == v.name:
                break
            col += ncd if m == "cellid" else 1
        if "cellid" in rec.members[:rec.members.index(v.name)] and not ncd:
            continue
        b = inst[0]
        rows = [(i, toks(lines[i])) for i in range(b.i0 + 1, b.i1)]
        rows = [(i, t) for i, t in rows if t]
        if not rows or any(t[0].upper().startswith("OPEN/CLOSE") or len(t) <= col for _, t in rows):
            continue
        now = sorted({t[col].upper() for _, t in rows})
        if not set(now) <= set(words):
            continue
        for alt in words:
            if now == [alt]:
                continue
            ed = [(i, i + 1, ["  " + " ".join(t[:col] + [alt] + t[col + 1:])]) for i, t in rows if t[col].upper() != alt]
            add(v.block, v.name.upper(), "column", f"set:{alt}", alt, "/".join(now), ed, "physics", [v.name.upper()])
    return out


def option_labels(dfn: Dfn) -> list:
    """[(BLOCK, label)] of the keyword-block variables of a dfn that enumerate_file can vary in principle."""
    out = []
    for bname in dfn.blocks():
        for v in dfn.top(bname):
            if v.kind not in ("keyword", "string", "integer", "double", "record") or v.array or v.name.startswith("dev_"):
                continue
            mem = [dfn.member(bname, m) for m in v.members] if v.kind == "record" else []
            if v.kind == "record" and (None in mem or any(m.name == "fileout" for m in mem)):
                continue
            ld = _lead(dfn, v)
            if ld[0] == "OBS6" or (v.kind == "string" and v.preserve_case):
                continue
            if not (v.optional is True or (v.optional is None and bname == "options") or v.valid):
                continue
            out.append((bname.upper(), " ".join(ld) if v.kind == "record" else v.name.upper()))
    return out


def solver_probes(comps: list, simdir: Path) -> list:
    """Two whole-simulation solver changes that should not change a converged answer (they measure its noise):
    every closure criterion x 0.1 (the IMS default of the COMPLEXITY in effect where a file gives none), and
    CG -> BICGSTAB."""
    tight, accel = {}, {}
    dflt = {"SIMPLE": 1e-3, "MODERATE": 1e-2, "COMPLEX": 1e-1}
    for c in comps:
        if c["comp"] != "sln-ims":
            continue
        lines = read_lines(simdir / c["file"])
        blks = {b.name: b for b in find_blocks(lines)}
        e1, e2, seen, cx = [], [], set(), "SIMPLE"
        for i, l in enumerate(lines):
            t = toks(l)
            if len(t) < 2:
                continue
            u = t[0].upper()
            x = _fnum(t[1])
            if u == "COMPLEXITY" and t[1].upper() in dflt:
                cx = t[1].upper()
            if u in ("OUTER_DVCLOSE", "OUTER_HCLOSE", "INNER_DVCLOSE", "INNER_HCLOSE", "INNER_RCLOSE") and x:
                e1.append((i, i + 1, ["  " + " ".join([t[0], repr(0.1 * x)] + t[2:])]))
                seen.add(u.replace("HCLOSE", "DVCLOSE"))
            if u == "LINEAR_ACCELERATION" and t[1].upper() == "CG":
                e2.append((i, i + 1, ["  LINEAR_ACCELERATION BICGSTAB"]))
        for blk, names in (("NONLINEAR", ("OUTER_DVCLOSE",)), ("LINEAR", ("INNER_DVCLOSE", "INNER_RCLOSE"))):
            new = [f"  {n} {repr(0.1 * (0.1 if n == 'INNER_RCLOSE' else dflt[cx]))}" for n in names if n not in seen]
            if not new:
                continue
            if blk in blks:
                e1.append((blks[blk].i0 + 1, blks[blk].i0 + 1, new))
            else:
                e1.append((len(lines), len(lines), ["", f"BEGIN {blk}"] + new + [f"END {blk}"]))
        if e1:
            tight[c["file"]] = e1
        if e2:
            accel[c["file"]] = e2
    out = []
    for name, ed in (("TOLERANCE_X0.1", tight), ("CG_TO_BICGSTAB", accel)):
        if ed:
            out.append({"comp": "probe", "file": "*", "block": "SOLVER", "option": name, "kind": "probe", "op": "set",
                        "value": "", "from": "", "cls": "probe", "lead": [], "multi": ed})
    return out


def apply_edits(lines: list, edits: list) -> list:
    lines = list(lines)
    for i0, i1, new in sorted(edits, key=lambda e: (e[0], e[1]), reverse=True):
        lines[i0:i1] = new
    return lines


def vkey(v: dict) -> str:
    return "|".join([v["example"], v["sim"], v["file"], v["block"], v["option"], v["op"],
                     v["value"] if v["kind"] == "row" else ""])


# ================================================================================================
# running MF6 and reading what it saved
# ================================================================================================
_PROC = None


def run_mf6(cwd: Path, timeout: float, exe: str = MF6) -> dict:
    """One MF6 run: {status ok/fail/timeout, sec, err, warn_out, warn_lst}."""
    global _PROC
    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    try:
        _PROC = subprocess.Popen([exe], cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
        out, _ = _PROC.communicate(timeout=timeout)
        out = out.decode(errors="replace")
    except subprocess.TimeoutExpired:
        _PROC.kill()
        _PROC.communicate()
        _PROC = None
        return {"status": "timeout", "sec": time.time() - t0, "err": f"no end after {timeout:.0f} s", "warn_out": [],
                "warn_lst": []}
    except OSError as e:
        _PROC = None
        return {"status": "fail", "sec": 0.0, "err": f"cannot run mf6: {e}", "warn_out": [], "warn_lst": []}
    _PROC = None
    sec = time.time() - t0
    ok = NORMAL in out
    sim_lst = ""
    try:
        with open(cwd / "mfsim.lst", errors="replace") as f:
            sim_lst = f.read()
    except OSError:
        pass
    w_out = set(_warnings(out)) | set(_warnings(sim_lst))
    w_lst = set()
    for f in cwd.glob("*.lst"):
        if f.name != "mfsim.lst":
            w_lst |= set(_lst_warnings(f))
    err = ""
    if not ok:
        m = re.search(r"ERROR REPORT:\s*(.*?)(?:\n\s*\n\s*\n|\Z)", out + "\n" + sim_lst, re.S)
        err = re.sub(r"\s+", " ", m.group(1))[:300] if m else re.sub(r"\s+", " ", out[-300:])
    return {"status": "ok" if ok else "fail", "sec": sec, "err": err, "warn_out": sorted(w_out),
            "warn_lst": sorted(w_lst - w_out)}


def _norm(s: str) -> str:
    return re.sub(r"\d+(\.\d+)?([eE][-+]?\d+)?", "#", re.sub(r"\s+", " ", s)).strip().upper()[:200]


def _warnings(text: str) -> list:
    """Normalised warnings of an MF6 screen output / mfsim.lst (WARNING REPORT items, convergence failures)."""
    out = []
    for m in re.finditer(r"WARNING REPORT:\s*\n(.*?)(?=\n\s*(?:ERROR REPORT:|UNIT ERROR REPORT:|Normal termination|Stopping)|\Z)",
                         text, re.S):
        for item in re.split(r"\n\s*\d+\.\s", "\n" + m.group(1)):
            if item.strip():
                out.append(_norm(item))
    for m in re.finditer(r"[^\n]*convergence failure[^\n]*", text, re.I):
        out.append(_norm(m.group(0)))
    return out


def _lst_warnings(path: Path) -> list:
    """Normalised lines of a model listing file that carry a warning (MF6 writes 'WARNING' or 'Warning.')."""
    out = []
    try:
        if os.path.getsize(path) == 0:
            return out
        with open(path, "rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mm:
            for word in (b"WARNING", b"Warning"):
                k = mm.find(word)
                while k >= 0 and len(out) < 200:
                    a = mm.rfind(b"\n", 0, k) + 1
                    b = mm.find(b"\n", k)
                    b = len(mm) if b < 0 else b
                    out.append(_norm(mm[a:b].decode(errors="replace")))
                    k = mm.find(word, b)
    except (OSError, ValueError):
        pass
    return out


def find_outputs(simdir: Path, comps: list) -> dict:
    """{"dep": [files in head-file format], "bud": [...], "trk": [track csv]} named by FILEOUT records."""
    dep, bud, trk = [], [], []
    for c in comps:
        try:
            lines = read_lines(simdir / c["file"])
        except OSError:
            continue
        for l in lines:
            t = toks(l)
            up = [x.upper() for x in t]
            if "FILEOUT" not in up or up.index("FILEOUT") + 1 >= len(t) or up.index("FILEOUT") == 0:
                continue
            k = up.index("FILEOUT")
            kw, fn = up[k - 1], t[k + 1].strip("'\"")
            if kw == "BUDGET":
                bud.append(fn)
            elif kw == "TRACKCSV":
                trk.append(fn)
            elif "CSV" not in kw and kw not in ("TRACK", "PACKAGE_CONVERGENCE", "NETCDF_MESH2D", "NETCDF_STRUCTURED"):
                dep.append(fn)
    return {"dep": sorted(set(dep)), "bud": sorted(set(bud)), "trk": sorted(set(trk))}


def read_dep(path: Path, want=None, cap: float = 2.0e7):
    """A head-format binary file (heads, concentrations, temperatures, stages, compaction ...), sampled at up to
    40 time levels: {"text", "keys" [(kper, kstp, ilay)], "data" (records x cells)}; None if it is not one.
    want: the (kper, kstp) levels to read (the baseline's), else evenly spaced ones."""
    try:
        size = os.path.getsize(path)
        if size < 60:
            return None
        with open(path, "rb") as f:
            h = f.read(52)
        text = h[24:40]
        ncol, nrow, _ = struct.unpack("<3i", h[40:52])
        n = ncol * nrow
        if n <= 0 or not re.fullmatch(rb"[ A-Z0-9_\-]{16}", text) or not text.strip():
            return None
        dt = np.dtype([("kstp", "<i4"), ("kper", "<i4"), ("pertim", "<f8"), ("totim", "<f8"), ("text", "S16"),
                       ("ncol", "<i4"), ("nrow", "<i4"), ("ilay", "<i4"), ("data", "<f8", (n,))])
        nrec = size // dt.itemsize
        if nrec < 1:
            return None
        mm = np.memmap(path, dtype=dt, mode="r", shape=(nrec,))
        if not (np.all(mm["ncol"] == ncol) and np.all(mm["nrow"] == nrow)):
            return None
        lev = np.stack([mm["kper"], mm["kstp"]], axis=1)
        uniq = list(dict.fromkeys(map(tuple, lev.tolist())))
        if want is None:
            per = max(1, nrec // max(len(uniq), 1))
            nt = int(min(40, max(2, cap // max(per * n, 1)), len(uniq)))
            pick = sorted({int(round(x)) for x in np.linspace(0, len(uniq) - 1, nt)})
            want = [uniq[i] for i in pick]
        ws = set(want)
        sel = np.array([i for i, k in enumerate(map(tuple, lev.tolist())) if k in ws], dtype=int)
        if sel.size == 0:
            sel = np.array([i for i, k in enumerate(map(tuple, lev.tolist())) if k == uniq[-1]], dtype=int)
        keys = [(int(mm["kper"][i]), int(mm["kstp"][i]), int(mm["ilay"][i])) for i in sel]
        data = np.array(mm["data"][sel], dtype=float)
        del mm
        return {"text": text.decode().strip(), "keys": keys, "data": data, "levels": want, "nlev": len(uniq),
                "last": uniq[-1]}
    except (OSError, ValueError, struct.error):
        return None


def cbc_totals(path: Path):
    """IN / OUT totals by budget term of the last saved time step of an MF6 binary budget file."""
    try:
        size = os.path.getsize(path)
        recs, pos = [], 0
        with open(path, "rb") as f:
            while pos + 36 <= size:
                f.seek(pos)
                h = f.read(36)
                kstp, kper = struct.unpack("<2i", h[:8])
                text = h[8:24].decode(errors="replace").strip()
                n1, n2, n3 = struct.unpack("<3i", h[24:36])
                pos += 36
                if n3 >= 0:
                    recs.append((kper, kstp, text, 1, pos, n1 * n2 * n3, "", 1))
                    pos += 8 * n1 * n2 * n3
                    continue
                imeth = struct.unpack("<i", f.read(4))[0]
                pos += 28
                if imeth == 1:
                    nd = n1 * n2 * abs(n3)
                    recs.append((kper, kstp, text, 1, pos, nd, "", 1))
                    pos += 8 * nd
                elif imeth == 6:
                    f.seek(pos)
                    names = f.read(64)
                    pkg = names[48:64].decode(errors="replace").strip()
                    ndat = struct.unpack("<i", f.read(4))[0]
                    pos += 68 + 16 * (ndat - 1)
                    f.seek(pos)
                    nlist = struct.unpack("<i", f.read(4))[0]
                    pos += 4
                    recs.append((kper, kstp, text, 6, pos, nlist, pkg, ndat))
                    pos += nlist * (8 + 8 * ndat)
                else:
                    return None
            if not recs:
                return None
            last = recs[-1][:2]
            out = defaultdict(float)
            for kper, kstp, text, imeth, p, n, pkg, ndat in recs:
                if (kper, kstp) != last or text.startswith(("FLOW-JA-FACE", "DATA-")) or n <= 0:
                    continue
                f.seek(p)
                if imeth == 1:
                    q = np.fromfile(f, "<f8", count=n)
                else:
                    a = np.fromfile(f, np.dtype([("i", "<i4"), ("j", "<i4"), ("q", "<f8", (ndat,))]), count=n)
                    q = a["q"][:, 0]
                key = text + (":" + pkg if pkg else "")
                out[key + ":IN"] += float(q[q > 0].sum())
                out[key + ":OUT"] += float(-q[q < 0].sum())
        return dict(out)
    except (OSError, ValueError, struct.error):
        return None


_BUD = re.compile(rf"^\s*(\S[^=]*?)\s*=\s*({NUM})\s+\S[^=]*?\s*=\s*({NUM})(?:\s+(\S+))?\s*$")


def lst_budget(path: Path):
    """Cumulative IN / OUT by term of the last 'BUDGET FOR ENTIRE MODEL' table of a model listing file."""
    try:
        size = os.path.getsize(path)
        with open(path, "rb") as f:
            if size > 4_000_000:
                f.seek(size - 4_000_000)
            text = f.read().decode(errors="replace")
    except OSError:
        return None
    k = text.rfind("BUDGET FOR ENTIRE MODEL")
    if k < 0:
        return None
    seg = text[k:k + 30000]
    e = seg.find("PERCENT DISCREPANCY")
    seg = seg[:e] if e > 0 else seg
    out, sect = {}, None
    for line in seg.splitlines():
        s = line.strip()
        if s.startswith("IN:"):
            sect = "IN"
        elif s.startswith("OUT:"):
            sect = "OUT"
        m = _BUD.match(line)
        if m and sect and not m.group(1).startswith(("TOTAL", "IN - OUT")):
            out[f"{m.group(1).strip()}:{m.group(4) or ''}:{sect}"] = float(m.group(2))
    return out or None


def track_ends(path: Path):
    """Last record of every particle of a PRT track CSV: {"key", "end" (t x y z istatus), "ext", "tmax"}."""
    try:
        with open(path) as f:
            cols = {n.strip(): i for i, n in enumerate(f.readline().strip().split(","))}
        need = ["imdl", "iprp", "irpt", "trelease", "t", "x", "y", "z", "istatus"]
        a = np.loadtxt(path, delimiter=",", skiprows=1, usecols=[cols[n] for n in need], ndmin=2)
        if a.size == 0:
            return None
        order = np.lexsort((np.arange(len(a)), a[:, 3], a[:, 2], a[:, 1], a[:, 0]))
        s = a[order]
        last = np.r_[np.any(s[1:, :4] != s[:-1, :4], axis=1), True]
        ext = [float(a[:, c].max() - a[:, c].min()) or 1.0 for c in (5, 6, 7)]
        return {"key": s[last, :4], "end": s[last, 4:], "ext": ext, "tmax": float(a[:, 4].max()) or 1.0}
    except (OSError, ValueError, KeyError):
        return None


def digest(simdir: Path, outs: dict, base: dict | None = None) -> dict:
    """What one run saved: dependent variables, budgets, particle end points. base: the baseline digest (the
    variant is read at the same time levels)."""
    d = {"dep": {}, "bud": {}, "trk": {}}
    for fn in outs["dep"]:
        want = base["dep"][fn]["levels"] if base and fn in base["dep"] else None
        r = read_dep(simdir / fn, want)
        if r is not None:
            d["dep"][fn] = r
    for fn in outs["bud"]:
        r = cbc_totals(simdir / fn)
        if r:
            d["bud"]["cbc:" + fn] = r
    for f in sorted(simdir.glob("*.lst")):
        if f.name != "mfsim.lst":
            r = lst_budget(f)
            if r:
                d["bud"]["lst:" + f.name] = r
    for fn in outs["trk"]:
        r = track_ends(simdir / fn)
        if r is not None:
            d["trk"][fn] = r
    return d


def scale_of(text: str, rng: float, amax: float, vmax: float = 0.0) -> float:
    """The scale an effect is measured against. Heads and stages have an arbitrary datum, so their scale is the
    range of the baseline (over the sampled times and all cells). Other variables (concentration, temperature,
    water content, compaction ...) also use the range, unless the baseline is uniform to within 0.1 % of its
    size: then the size itself (a 1e-10 range of a constant water content is not a scale). A baseline that is
    zero everywhere is measured against the variant."""
    datum = text.upper() in ("HEAD", "STAGE")
    if rng > (1e-9 if datum else 1e-3) * amax and rng > 0:
        return rng
    return amax or vmax or 1.0


def compare(b: dict, v: dict) -> dict:
    """Effect of a variant relative to the baseline, per saved variable: max |difference| / range of the baseline
    variable (over the sampled time levels and all cells), its RMS, and the main budget terms / total inflow."""
    eff, n_same, missing = [], 0, []
    for fn, bb in b["dep"].items():
        vv = v["dep"].get(fn)
        if vv is None:
            missing.append(fn)
            continue
        x, y, td = bb["data"], vv["data"], False
        if bb["keys"] != vv["keys"] or x.shape != y.shape:
            td = True
            if x.shape[1:] != y.shape[1:]:
                missing.append(fn)
                continue
            common = [k for k in bb["keys"] if k in set(vv["keys"])]
            if common:
                x = x[[bb["keys"].index(k) for k in common]]
                y = y[[vv["keys"].index(k) for k in common]]
            else:                                           # other time stepping: the last saved level of each
                nb = sum(1 for k in bb["keys"] if k[:2] == bb["keys"][-1][:2])
                nv = sum(1 for k in vv["keys"] if k[:2] == vv["keys"][-1][:2])
                if nb != nv:
                    missing.append(fn)
                    continue
                x, y = x[-nb:], y[-nv:]
        okb = np.isfinite(x) & (np.abs(x) < 1e29)
        okv = np.isfinite(y) & (np.abs(y) < 1e29)
        ok = okb & okv
        mask = int(np.count_nonzero(okb != okv))
        if not ok.any():
            if mask:
                eff.append({"k": f"{fn}:{bb['text']}", "rel": 0.0, "rms": 0.0, "abs": 0.0, "scale": 1.0, "last": 0.0,
                            "mask": mask, "maskf": mask / okb.size, "td": td})
            else:
                n_same += 1
            continue
        xb = x[okb]
        lo, hi = float(xb.min()), float(xb.max())
        amax = max(abs(lo), abs(hi))
        vmax = float(np.abs(y[okv]).max()) if okv.any() else 0.0
        scale = scale_of(bb["text"], hi - lo, amax, vmax)
        dlt = np.abs(x[ok] - y[ok])
        dmax = float(dlt.max())
        if dmax == 0.0 and mask == 0 and not td:
            n_same += 1
            continue
        nlast = sum(1 for k in bb["keys"] if k[:2] == bb["keys"][-1][:2])
        okl = ok[-nlast:]
        dl = float(np.abs(x[-nlast:][okl] - y[-nlast:][okl]).max()) if okl.any() else 0.0
        eff.append({"k": f"{fn}:{bb['text']}", "rel": dmax / scale, "abs": dmax, "scale": scale,
                    "rms": float(np.sqrt(np.mean(dlt ** 2))), "last": dl, "rng": hi - lo, "amax": amax, "vmax": vmax,
                    "mask": mask, "maskf": mask / okb.size, "td": td})      # abs, rms, last: in the variable's units
    for fn, bb in b["trk"].items():
        vv = v["trk"].get(fn)
        if vv is None:
            missing.append(fn)
            continue
        if bb["key"].shape != vv["key"].shape or not np.array_equal(bb["key"], vv["key"]):
            eff.append({"k": f"{fn}:PARTICLE-END", "rel": 1.0, "rms": 1.0, "abs": 0.0, "scale": 1.0, "mask": 0,
                        "maskf": 0.0, "td": True, "note": f"particles {len(bb['key'])} -> {len(vv['key'])}"})
            continue
        dx = np.abs(bb["end"][:, 1:4] - vv["end"][:, 1:4]) / np.array(bb["ext"])
        dt = np.abs(bb["end"][:, 0] - vv["end"][:, 0]) / bb["tmax"]
        nst = int(np.count_nonzero(bb["end"][:, 4] != vv["end"][:, 4]))
        rel = float(max(dx.max(), dt.max()))
        if rel == 0.0 and nst == 0:
            n_same += 1
            continue
        eff.append({"k": f"{fn}:PARTICLE-END", "rel": rel, "rms": float(np.sqrt(np.mean(dx ** 2))), "abs": rel,
                    "scale": 1.0, "mask": nst, "maskf": nst / len(dt), "td": False})
    bud = None
    for fn, bb in b["bud"].items():
        vv = v["bud"].get(fn)
        if not vv:
            continue
        den = max(sum(x for k, x in bb.items() if k.endswith(":IN")), sum(x for k, x in bb.items() if k.endswith(":OUT")))
        if den <= 0:
            continue
        for k, x in bb.items():
            if k in vv:
                r = abs(vv[k] - x) / den
                if bud is None or r > bud["rel"]:
                    bud = {"rel": r, "term": f"{fn}:{k}", "base": x, "var": vv[k]}
    return {"eff": eff, "same": n_same, "missing": missing, "bud": bud}


# ================================================================================================
# the sweep
# ================================================================================================
def example_order(dist: Path) -> dict:
    """{example: [simulation folders relative to the example, in the order of the official runall.sh]}."""
    out, cur = {}, None
    for l in (dist / "examples" / "runall.sh").read_text().splitlines():
        l = l.strip()
        if l.startswith("cd ex"):
            cur = l[3:].strip()
        elif l.endswith("bin/mf6") and cur:
            ex, _, sub = cur.partition("/")
            out.setdefault(ex, []).append(sub or ".")
            cur = None
    return out


def sim_deps(exdir: Path, sims: list) -> dict:
    """{sim: [sims of the same example whose files it reads through ../ paths]}."""
    deps = {}
    for s in sims:
        need = set()
        try:
            comps = sim_components(exdir / s)
        except OSError:
            comps = []
        for c in comps:
            try:
                text = (exdir / s / c["file"]).read_text(errors="replace")
            except OSError:
                continue
            for m in re.finditer(r"\.\./(\S+)", text):
                p = os.path.normpath(os.path.join(s, "..", m.group(1).strip("'\"")))
                for o in sims:
                    if o != s and o != "." and (p == o or p.startswith(o + "/")):
                        need.add(o)
        deps[s] = sorted(need, key=sims.index)
    return deps


def _files(root: Path) -> list:
    return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file())


DEPKW = {"gwf": "HEAD", "gwt": "CONCENTRATION", "gwe": "TEMPERATURE"}


def instrument(simdir: Path) -> list:
    """Make every flow / transport model save its dependent variable. Many examples only print a budget and
    write observations; without a saved head there is nothing to compare. Output control only, applied to the
    baseline copy before it runs, so the baseline and every variant carry the same change. Returns what was added."""
    done = []
    lines = read_lines(simdir / "mfsim.nam")
    nstp = 0
    for c in sim_components(simdir):
        if c["comp"] == "sim-tdis":
            tl = read_lines(simdir / c["file"])
            for b in find_blocks(tl):
                if b.name == "PERIODDATA":
                    nstp = sum(int(_fnum(t[1]) or 1) for t in (toks(l) for l in tl[b.i0 + 1:b.i1]) if len(t) > 1)
    how = "ALL" if nstp <= 400 else "LAST"
    for b in find_blocks(lines):
        if b.name != "MODELS":
            continue
        for r in (toks(l) for l in lines[b.i0 + 1:b.i1]):
            kw = DEPKW.get(r[0].upper().rstrip("6").lower()) if len(r) > 1 else None
            if kw is None:
                continue
            nam = simdir / r[1]
            ml = read_lines(nam)
            pk = next((x for x in find_blocks(ml) if x.name == "PACKAGES"), None)
            if pk is None:
                continue
            oc = next((t[1] for t in (toks(l) for l in ml[pk.i0 + 1:pk.i1]) if len(t) > 1 and t[0].upper() == "OC6"), None)
            out = f"{Path(r[1]).stem}.silent.{kw.lower()[:4]}"
            if oc is None:
                ocf = f"{Path(r[1]).stem}.silent.oc"
                (simdir / ocf).write_text(f"BEGIN OPTIONS\n  {kw} FILEOUT {out}\nEND OPTIONS\n\nBEGIN PERIOD 1\n"
                                          f"  SAVE {kw} {how}\nEND PERIOD\n")
                nam.write_text("\n".join(apply_edits(ml, [(pk.i1, pk.i1, [f"  OC6 {ocf}"])])) + "\n")
                done.append(f"{r[1]}: OC package with SAVE {kw} {how}")
                continue
            ol = read_lines(simdir / oc)
            blks = find_blocks(ol)
            up = [[x.upper() for x in toks(l)] for l in ol]
            per = [x for x in blks if x.name == "PERIOD"]
            has_file = any(t[:2] == [kw, "FILEOUT"] for t in up)
            has_save = any(t[:2] == ["SAVE", kw] for x in per for t in up[x.i0 + 1:x.i1])
            if has_file and has_save:
                continue
            ed = []
            if not has_file:
                op = next((x for x in blks if x.name == "OPTIONS"), None)
                if op is not None:
                    ed.append((op.i0 + 1, op.i0 + 1, [f"  {kw} FILEOUT {out}"]))
                else:
                    first = min((x.i0 for x in blks), default=0)
                    ed.append((first, first, ["BEGIN OPTIONS", f"  {kw} FILEOUT {out}", "END OPTIONS", ""]))
            if not has_save:
                for x in per:
                    ed.append((x.i0 + 1, x.i0 + 1, [f"  SAVE {kw} {how}"]))
                if not per:
                    ed.append((len(ol), len(ol), ["", "BEGIN PERIOD 1", f"  SAVE {kw} {how}", "END PERIOD"]))
            (simdir / oc).write_text("\n".join(apply_edits(ol, ed)) + "\n")
            done.append(f"{oc}: " + ", ".join((["FILEOUT"] if not has_file else []) + ([f"SAVE {kw} {how}"] if not has_save else [])))
    return done



def do_baseline(job: dict) -> dict:
    """Copy one example out of the distribution and run its simulations in the official order."""
    ex, sims, work = job["example"], job["sims"], Path(job["work"])
    dst = work / "base" / ex
    if dst.exists():
        shutil.rmtree(dst, ignore_errors=True)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(Path(job["dist"]) / "examples" / ex, dst)
    added = {}
    for s in sims:
        try:
            added[s] = instrument(dst / s)
        except (OSError, ValueError, IndexError) as e:
            added[s] = [f"not instrumented: {e}"]
    inputs = _files(dst)
    recs, failed = [], False
    for s in sims:
        if failed:
            recs.append({"sim": s, "status": "not-run", "sec": 0.0, "err": "an earlier simulation of the example failed"})
            continue
        r = run_mf6(dst / s, job["cap"], job["mf6"])
        recs.append({"sim": s, **r, "saved_added": added.get(s, [])})
        failed = r["status"] != "ok"
    for p in dst.rglob("*"):                                # the baseline output is never written again
        if p.is_file() and str(p.relative_to(dst)) not in set(inputs):
            try:
                p.chmod(0o444)
            except OSError:
                pass
    (dst / ".inputs.json").write_text(json.dumps(inputs))
    return {"type": "baseline", "example": ex, "sims": recs}


_CFG, _BASE = {}, {}


def _winit(cfg: dict):
    global _CFG
    _CFG = cfg

    def bye(*_):
        if _PROC is not None:
            try:
                _PROC.kill()
            except OSError:
                pass
        os._exit(1)

    signal.signal(signal.SIGTERM, bye)


def _base(ex: str, sim: str) -> dict:
    """The baseline of one simulation (cached in the worker): components, saved files, digest."""
    key = (ex, sim)
    if key not in _BASE:
        if len(_BASE) >= 4:
            _BASE.pop(next(iter(_BASE)))
        d = Path(_CFG["work"]) / "base" / ex / sim
        comps = sim_components(d)
        outs = find_outputs(d, comps)
        _BASE[key] = {"comps": comps, "outs": outs, "dig": digest(d, outs)}
    return _BASE[key]


def _link_sim(ex: str, sim: str, sims: list, inputs: list, root: Path):
    base = Path(_CFG["work"]) / "base" / ex
    other = [s for s in sims if s not in (".", sim)]
    for rel in inputs:
        if sim == ".":
            if any(rel.startswith(o + "/") for o in other):
                continue
        elif not rel.startswith(sim + "/"):
            continue
        dst = root / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(base / rel, dst)


_COUNT = 0


def do_variant(v: dict) -> dict:
    """Run one variant (the changed simulation and the simulations of the example that read its output)."""
    global _COUNT
    _COUNT += 1
    ex, sim, sims = v["example"], v["sim"], v["sims"]
    base = Path(_CFG["work"]) / "base" / ex
    root = Path(_CFG["work"]) / "var" / f"{os.getpid()}_{_COUNT}"
    res = {k: v[k] for k in ("example", "sim", "file", "comp", "block", "option", "kind", "op", "value", "from", "cls",
                             "lead")}
    res["type"] = "variant"
    t_all = 0.0
    try:
        inputs = json.loads((base / ".inputs.json").read_text())
        rerun = v["rerun"]
        root.mkdir(parents=True)
        for s in sims:
            if s in rerun:
                _link_sim(ex, s, sims, inputs, root)
            elif s != ".":
                (root / s).parent.mkdir(parents=True, exist_ok=True)
                if not (root / s).exists():
                    os.symlink(base / s, root / s)
        files = v["multi"] if "multi" in v else {v["file"]: v["edits"]}
        for fn, ed in files.items():
            p = root / sim / fn
            new = apply_edits(read_lines(base / sim / fn), [tuple(e) for e in ed])
            if p.is_symlink() or p.exists():
                p.unlink()
            p.write_text("\n".join(new) + "\n")
        cls, err, eff, nsame, missing, bud, w_new, wl_new = "ok", "", [], 0, [], None, [], []
        for s in rerun:
            b = _base(ex, s)
            r = run_mf6(root / s, max(30.0, 3.0 * v["tbase"][s] + 15.0), _CFG["mf6"])
            t_all += r["sec"]
            if r["status"] != "ok":
                cls, err = ("timeout" if r["status"] == "timeout" else "loud_fail"), f"{s}: {r['err']}"
                break
            w_new += sorted(set(r["warn_out"]) - set(v["wbase"][s][0]))
            wl_new += sorted(set(r["warn_lst"]) - set(v["wbase"][s][1]) - set(v["wbase"][s][0]))
            c = compare(b["dig"], digest(root / s, b["outs"], b["dig"]))
            pre = "" if s == "." else s + "/"
            for e in c["eff"]:
                e["k"] = pre + e["k"]
            eff += c["eff"]
            nsame += c["same"]
            missing += [pre + m for m in c["missing"]]
            if c["bud"] and (bud is None or c["bud"]["rel"] > bud["rel"]):
                bud = dict(c["bud"], term=pre + c["bud"]["term"])
        if cls == "ok":
            cls = "loud_warn" if w_new else "lst_warn" if wl_new else "ok"
        eff.sort(key=lambda e: -max(e["rel"], e["maskf"]))
        res.update({"class": cls, "err": err, "warn": (w_new + wl_new)[:3], "eff": eff[:6], "n_changed": len(eff),
                    "n_same": nsame, "missing": missing[:4], "bud": bud, "sec": round(t_all, 2)})
    except Exception as e:          # noqa: BLE001  one broken variant never stops the sweep
        res.update({"class": "error", "err": f"{type(e).__name__}: {e}"[:300], "sec": round(t_all, 2)})
    finally:
        shutil.rmtree(root, ignore_errors=True)
    return res


def do_chunk(chunk: list) -> list:
    return [do_variant(v) for v in chunk]


def load_results(path: Path) -> tuple:
    """(baselines {example: record}, variants {key: record}) of a results file; the last line of a key wins."""
    bases, var = {}, {}
    if not Path(path).exists():
        return bases, var
    with open(path) as f:
        for line in f:
            try:
                r = json.loads(line)
            except ValueError:
                continue                                    # a line cut by a kill
            if r.get("type") == "baseline":
                bases.setdefault(r["example"], r)           # the first timing is the one the plan uses
            elif r.get("type") == "variant":
                var[vkey(r)] = r
    return bases, var


def plan(order: dict, dfns: dict, src: Path, tsec: dict, a) -> tuple:
    """All variants to run: (variants, skipped [(example/sim, reason)], coverage counters)."""
    allv, skipped = [], []
    for ex, sims in order.items():
        exdir = src / ex
        deps = sim_deps(exdir, sims)
        users = {s: [o for o in sims if s in deps.get(o, [])] for s in sims}
        for s in sims:
            t = tsec.get((ex, s))
            if t is None:
                skipped.append((f"{ex}/{s}", "no baseline (the example did not run to a normal end)"))
                continue
            closure, todo = [s], list(users[s])
            while todo and len(closure) < 1 + a.max_dependents:
                o = todo.pop(0)
                if o not in closure and tsec.get((ex, o)) is not None:
                    closure.append(o)
                    todo += users[o]
            closure.sort(key=sims.index)
            cost = sum(tsec[(ex, o)] for o in closure)
            if cost > a.max_sec:
                skipped.append((f"{ex}/{s}", f"baseline {cost:.0f} s with the simulations that read it (> {a.max_sec:.0f} s)"))
                continue
            try:
                comps = sim_components(exdir / s)
            except OSError as e:
                skipped.append((f"{ex}/{s}", f"name file unreadable: {e}"))
                continue
            vs = []
            for c in comps:
                dfn = dfns.get(c["comp"])
                if dfn is None:
                    continue
                for v in enumerate_file(c["comp"], dfn, read_lines(exdir / s / c["file"]), c["ncd"]):
                    v.update({"comp": c["comp"], "file": c["file"]})
                    vs.append(v)
            vs += solver_probes(comps, exdir / s)
            for v in vs:
                v.update({"example": ex, "sim": s, "sims": sims, "rerun": closure, "cost": cost})
            allv += vs
    # ---- caps: 3 simulations per example and option; output-only and solver options in a few examples only
    kept, per_ex = [], defaultdict(int)
    for v in allv:
        k = (v["example"], v["comp"], v["block"], v["option"], v["op"])
        per_ex[k] += 1
        if per_ex[k] <= a.per_example or v["cls"] == "probe":
            kept.append(v)
    cap = {"output": a.cap_output, "solver": a.cap_solver}
    cost_ex = defaultdict(float)
    for (ex, _), t in tsec.items():
        cost_ex[ex] += t
    by_opt = defaultdict(set)
    for v in kept:
        if v["cls"] in cap:
            by_opt[(v["comp"], v["block"], v["option"], v["op"])].add(v["example"])
    allow = {k: set(sorted(exs, key=lambda e: (round(cost_ex[e], 0), e))[:cap_n])
             for k, exs in by_opt.items() for cap_n in [cap["output" if not k[0].startswith("sln-") else "solver"]]}
    final = [v for v in kept if v["cls"] not in cap or
             v["example"] in allow[(v["comp"], v["block"], v["option"], v["op"])]]
    return final, skipped


def sweep(a) -> int:
    dist = Path(a.dist)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    dfns = load_dfns(dist / "dfns")
    order = example_order(dist)
    if a.only:
        order = {e: s for e, s in order.items() if re.search(a.only, e)}
    if a.list:
        tsec = {(e, s): 1.0 for e, ss in order.items() for s in ss}
        vs, _ = plan(order, dfns, dist / "examples", tsec, a)
        cnt = defaultdict(int)
        for v in vs:
            cnt[(v["comp"], v["kind"], v["cls"])] += 1
        for k in sorted(cnt):
            print(f"{k[0]:14s} {k[1]:11s} {k[2]:8s} {cnt[k]:6d}")
        print(f"{len(vs)} variants in {len({(v['example'], v['sim']) for v in vs})} simulations of {len(order)} examples")
        return 0
    wroot = Path(a.work or tempfile.gettempdir())
    if shutil.disk_usage(wroot).free < 30e9:               # baselines and 12 variant copies need room
        print(f"less than 30 GB free in {wroot}: working in {EVAL / 'work'} instead", flush=True)
        wroot = EVAL / "work"
        wroot.mkdir(parents=True, exist_ok=True)
    work = wroot / f"discover_silent_{os.getuid()}_{os.getpid()}"
    assert dist.resolve() not in work.resolve().parents and work.resolve() != dist.resolve(), "work inside the distribution"
    work.mkdir(parents=True, exist_ok=True)
    from multiprocessing import Pool
    cfg = {"work": str(work), "mf6": a.mf6}
    pool = Pool(a.jobs, initializer=_winit, initargs=(cfg,))

    def stop(*_):
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, stop)
    t0 = time.time()
    rc = 0
    try:
        old_b, done = load_results(out)
        for f in a.seen or []:                              # results of another sweep of the same plan
            b2, d2 = load_results(Path(f))
            done.update(d2)
            for k, v in b2.items():
                old_b.setdefault(k, v)
        with open(out, "a") as fh:
            fh.write(json.dumps({"type": "meta", "time": time.strftime("%Y-%m-%d %H:%M:%S"), "host": socket.gethostname(),
                                 "jobs": a.jobs, "mf6": a.mf6, "dist": str(dist), "argv": sys.argv[1:]}) + "\n")
            fh.flush()
            jobs = [{"example": e, "sims": s, "work": str(work), "dist": str(dist), "mf6": a.mf6, "cap": a.base_cap}
                    for e, s in order.items()]
            bases = {}
            for k, r in enumerate(pool.imap_unordered(do_baseline, jobs), 1):
                bases[r["example"]] = r
                fh.write(json.dumps(r) + "\n")
                fh.flush()
                bad = [f"{x['sim']}: {x['status']}" for x in r["sims"] if x["status"] != "ok"]
                print(f"[baseline {k}/{len(jobs)}] {r['example']} {sum(x['sec'] for x in r['sims']):.1f} s"
                      + (f"  NOT OK {bad}" if bad else ""), flush=True)
            tsec, tnow, wbase = {}, {}, {}
            for ex, r in bases.items():
                first = {x["sim"]: x for x in old_b.get(ex, r)["sims"]}
                for x in r["sims"]:
                    if x["status"] == "ok":
                        tsec[(ex, x["sim"])] = first.get(x["sim"], x).get("sec") or x["sec"]     # the plan
                        tnow[(ex, x["sim"])] = x["sec"]                                          # the time limits
                        wbase[(ex, x["sim"])] = (x["warn_out"], x["warn_lst"])
            vs, skipped = plan(order, dfns, work / "base", tsec, a)
            if a.classes:
                vs = [v for v in vs if v["cls"] in a.classes.split(",")]
            for name, why in skipped:
                fh.write(json.dumps({"type": "skip", "sim": name, "reason": why}) + "\n")
            todo = [v for v in vs if vkey(v) not in done]
            for v in todo:
                v["tbase"] = {s: tnow[(v["example"], s)] for s in v["rerun"]}
                v["wbase"] = {s: wbase[(v["example"], s)] for s in v["rerun"]}
            print(f"{len(vs)} variants planned, {len(vs) - len(todo)} already in {out.name}, {len(todo)} to run; "
                  f"{len(skipped)} simulations skipped", flush=True)
            chunks, cur, ccost = [], [], 0.0
            for v in sorted(todo, key=lambda v: (v["example"], v["sim"])):
                if cur and (cur[0]["example"], cur[0]["sim"]) != (v["example"], v["sim"]) or ccost > 40 or len(cur) >= 8:
                    chunks.append(cur)
                    cur, ccost = [], 0.0
                cur.append(v)
                ccost += v["cost"]
            if cur:
                chunks.append(cur)
            chunks.sort(key=lambda c: -sum(v["cost"] for v in c))
            n = 0
            for res in pool.imap_unordered(do_chunk, chunks):
                for r in res:
                    fh.write(json.dumps(r) + "\n")
                n += len(res)
                fh.flush()
                if n % 200 < len(res):
                    print(f"[{time.time() - t0:7.0f} s] {n}/{len(todo)} variants", flush=True)
            fh.write(json.dumps({"type": "end", "time": time.strftime("%Y-%m-%d %H:%M:%S"),
                                 "wall": round(time.time() - t0, 1), "ran": n}) + "\n")
        pool.close()
        pool.join()
        print(f"sweep complete: {n} variants in {time.time() - t0:.0f} s -> {out}", flush=True)
    except KeyboardInterrupt:
        print("interrupted: results so far are kept, run again to continue", flush=True)
        pool.terminate()
        pool.join()
        rc = 130
    finally:
        if not a.keep_work:
            shutil.rmtree(work, ignore_errors=True)
    return rc


# ================================================================================================
# distill: results -> table
# ================================================================================================
def effect_of(r: dict) -> tuple:
    """(relative effect, variable, detail) of a variant that ended normally: the largest change of a saved
    dependent variable (a changed wet/dry or active pattern counts with its cell fraction); the budget change
    when the model saves no dependent variable."""
    best = (0.0, "", None)
    for e in r.get("eff") or []:
        if "amax" in e and e.get("abs") is not None:
            e["scale"] = scale_of(_var_name(e["k"]), e["rng"], e["amax"], e.get("vmax", 0.0))
            e["rel"] = e["abs"] / e["scale"]
        x = max(e["rel"], e.get("maskf", 0.0))
        if x > best[0]:
            best = (x, e["k"], e)
    if not (r.get("eff") or r.get("n_same")) and r.get("bud"):
        best = (r["bud"]["rel"], r["bud"]["term"], None)
    return best


def classify(variants: dict, thr: float = THR, mult: float = NOISE_MULT) -> dict:
    """Adds 'verdict' (loud / quiet-warning / identical / noise / silent / error), 'effect', 'noise' to each."""
    noise = defaultdict(float)
    for r in variants.values():
        if r.get("cls") == "probe" and r.get("class") in ("ok", "lst_warn", "loud_warn"):
            k = (r["example"], r["sim"])
            noise[k] = max(noise[k], effect_of(r)[0])
    for r in variants.values():
        c = r.get("class")
        r["noise"] = noise.get((r["example"], r["sim"]), 0.0)
        r["effect"], r["effect_var"], _ = effect_of(r) if c in ("ok", "lst_warn", "loud_warn") else (0.0, "", None)
        if c in ("loud_fail", "timeout", "loud_warn"):
            r["verdict"] = "loud"
        elif c == "error":
            r["verdict"] = "error"
        elif r["effect"] == 0.0:
            r["verdict"] = "quiet-warning" if c == "lst_warn" else "identical"
        elif r["effect"] <= max(thr, mult * r["noise"]):
            r["verdict"] = "quiet-warning" if c == "lst_warn" else "noise"
        else:
            r["verdict"] = "quiet-warning" if c == "lst_warn" else "silent"
    return variants


def sim_features(simdir: Path) -> set:
    """The components of a simulation plus three structural features (silent_notes.py computes the same):
    'models>=2', 'solutions>=2', 'transport' (a GWT or GWE model)."""
    comps = sim_components(simdir)
    out = {c["comp"] for c in comps}
    if sum(1 for c in comps if c["comp"].endswith("-nam") and c["comp"] != "sim-nam") >= 2:
        out.add("models>=2")
    if sum(1 for c in comps if c["comp"].startswith("sln-")) >= 2:
        out.add("solutions>=2")
    if any(c["comp"] in ("gwt-nam", "gwe-nam") for c in comps):
        out.add("transport")
    return out


def _g(x: float) -> str:
    return f"{x:.2g}" if x < 100 else ">100"


def _var_name(k: str) -> str:
    return k.rsplit(":", 1)[-1] if ":" in k else k


def distill(a) -> int:
    dfns = load_dfns(Path(a.dist) / "dfns")
    bases, variants = load_results(Path(a.results))
    classify(variants, a.thr, a.noise_mult)
    groups = defaultdict(list)
    for r in variants.values():
        if r.get("cls") != "probe":
            groups[(r["comp"], r["block"], r["option"], r["op"])].append(r)
    # the components of every swept simulation: an option that changed results only in models that also had
    # some less common package (UZF, a GWF-GWF exchange, a second solution ...) says so in "context"
    comps_of, ex_dir = {}, Path(a.dist) / "examples"
    for ex, sim in {(r["example"], r["sim"]) for r in variants.values()}:
        try:
            comps_of[(ex, sim)] = sim_features(ex_dir / ex / sim)
        except OSError:
            comps_of[(ex, sim)] = set()
    share = defaultdict(int)
    for cs in comps_of.values():
        for c in cs:
            share[c] += 1
    common = {c for c, n in share.items() if n > 0.5 * len(comps_of)}
    entries = []
    for (comp, block, option, op), rs in sorted(groups.items()):
        dfn = dfns.get(comp)
        name = option.split()[-1] if rs[0]["kind"] == "record" else option
        var = dfn.find(block.lower(), name) if dfn else None
        desc = var.desc if var else ""
        if dfn and rs[0]["kind"] == "block":
            desc = "optional block; it holds " + ", ".join(v.name.upper() for v in dfn.top(block.lower()))
        elif dfn and rs[0]["kind"] == "row":
            rec = next((v for v in dfn.top(block.lower()) if v.kind == "recarray"), None)
            desc = rec.desc if rec else ""
        sil = sorted((r for r in rs if r["verdict"] == "silent"), key=lambda r: -r["effect"])
        effs = [r["effect"] for r in sil]
        ev = None
        if sil:
            b = sil[0]
            e = (b.get("eff") or [{}])[0]
            ev = {"simulation": f"{b['example']}/{b['sim']}".replace("/.", ""), "file": b["file"], "from": b["from"],
                  "to": b["value"] or ("absent" if op == "remove" else "present"),
                  "effect": round(b["effect"], 6), "variable": _var_name(b["effect_var"]),
                  "max_abs_difference": e.get("abs"), "scale": e.get("scale"), "cells_changed_state": e.get("mask", 0)}
        n = defaultdict(int)
        for r in rs:
            n[r["verdict"]] += 1
        ctx = set.intersection(*[comps_of.get((r["example"], r["sim"]), set()) for r in sil]) if sil else set()
        ctx = sorted(ctx - common - {comp})
        if sil and any(c.startswith(("gwt-", "gwe-")) for c in ctx):         # a transport model, whatever its packages
            ctx = sorted({c for c in ctx if not c.startswith(("gwt-", "gwe-"))} |
                         {c.split("-")[0] + "-nam" for c in ctx if c.startswith(("gwt-", "gwe-"))})
        entries.append({
            "component": comp, "block": block, "option": option, "kind": rs[0]["kind"], "direction": op,
            "lead": rs[0].get("lead") or [option], "class": rs[0]["cls"],
            "n_tested": len(rs), "n_examples": len({r["example"] for r in rs}),
            "n_loud": n["loud"], "n_quiet_warning": n["quiet-warning"], "n_identical": n["identical"],
            "n_noise": n["noise"], "n_silent": n["silent"], "n_silent_examples": len({r["example"] for r in sil}),
            "effect_typical": round(float(np.median(effs)), 6) if effs else 0.0,
            "effect_max": round(max(effs), 6) if effs else 0.0,
            "budget_max": round(max((r["bud"]["rel"] for r in sil if r.get("bud")), default=0.0), 6),
            "evidence": ev, "context": ctx, "description": desc,
            "auditor_rule": AUDITOR.get((comp, option.split()[0])),
        })
    meta = {"mf6": "6.8.1", "made": time.strftime("%Y-%m-%d"), "source": "skills_v2/tools/discover_silent.py",
            "threshold": a.thr, "noise_multiplier": a.noise_mult,
            "effect": "largest |difference| of a saved dependent variable / range of that variable in the baseline",
            "examples": len(bases), "variants": len(variants)}
    Path(a.table).write_text(json.dumps({"meta": meta, "entries": entries}, indent=1) + "\n")
    print(f"{len(entries)} entries ({sum(1 for e in entries if e['n_silent'])} with a silent change) -> {a.table}")
    return 0


# ================================================================================================
# report
# ================================================================================================
def report(a) -> int:
    bases, variants = load_results(Path(a.results))
    classify(variants, a.thr, a.noise_mult)
    table = json.loads(Path(a.table).read_text())["entries"]
    skips, metas, ends = {}, [], []
    with open(a.results) as f:
        for line in f:
            try:
                r = json.loads(line)
            except ValueError:
                continue
            if r.get("type") == "skip":
                skips[r["sim"]] = r["reason"]
            elif r.get("type") == "meta":
                metas.append(r)
            elif r.get("type") == "end":
                ends.append(r)
    vs = [r for r in variants.values() if r.get("cls") != "probe"]
    probes = [r for r in variants.values() if r.get("cls") == "probe"]
    nsim = sum(len(b["sims"]) for b in bases.values())
    ok_sims = {(e, x["sim"]) for e, b in bases.items() for x in b["sims"] if x["status"] == "ok"}
    tested = {(r["example"], r["sim"]) for r in vs}
    L = []
    w = L.append
    w("Automatic discovery of silent, result-changing MF6 options (skills_v2/tools/discover_silent.py)")
    w(f"MF6 6.8.1, official examples of the distribution; written {time.strftime('%Y-%m-%d %H:%M')}")
    w("")
    w("1. Scale")
    nskip = sum(1 for why in skips.values() if "no baseline" not in why)
    w(f"  examples {len(bases)}, simulations {nsim}: {len(ok_sims)} with a normal baseline, {nskip} too slow to sweep, "
      f"{len(tested)} received variants (at most {a.per_example} runs per option and example, so near-identical")
    w("  copies inside one example, e.g. the 31 simulations of ex-gwt-adv-schemes, are mostly left out)")
    w(f"  input files varied {len({(r['example'], r['sim'], r['file']) for r in vs})}; "
      f"components (dfn) {len({r['comp'] for r in vs})}; options {len({(r['comp'], r['block'], r['option']) for r in vs})}; "
      f"table entries (component, option, direction) {len(table)}")
    cpu = sum(r.get("sec", 0.0) for r in variants.values()) + sum(x.get("sec", 0.0) for b in bases.values() for x in b["sims"])
    w(f"  variant runs {len(vs)} + {len(probes)} solver probes; MF6 time {cpu / 3600:.1f} core-hours "
      f"(wall {sum(e.get('wall', 0) for e in ends) / 3600:.1f} h in {len(metas)} start(s))")
    kinds = defaultdict(int)
    for r in vs:
        kinds[r["kind"]] += 1
    w("  by kind of change: " + ", ".join(f"{k} {n}" for k, n in sorted(kinds.items(), key=lambda x: -x[1])))
    w("")
    w("2. Outcomes (variant runs)")
    cnt = defaultdict(int)
    for r in vs:
        cnt[r["verdict"]] += 1
    sub = defaultdict(int)
    for r in vs:
        sub[r.get("class")] += 1
    w(f"  loud            {cnt['loud']:6d}   (run failed {sub['loud_fail']}, timed out {sub['timeout']}, new warning on screen / mfsim.lst {sub['loud_warn']})")
    w(f"  quiet warning   {cnt['quiet-warning']:6d}   (normal end, a new WARNING only inside a model listing file)")
    w(f"  no effect       {cnt['identical'] + cnt['noise']:6d}   (bit-identical {cnt['identical']}, within solver noise {cnt['noise']})")
    w(f"  SILENT change   {cnt['silent']:6d}   (normal end, no new warning, effect > max({a.thr:g}, {a.noise_mult:g} x solver noise))")
    if cnt["error"]:
        w(f"  harness error   {cnt['error']:6d}")
    se = [r["effect"] for r in vs if r["verdict"] == "silent"]
    if se:
        edges = [(1.0, "> 100 %"), (0.1, "10-100 %"), (0.01, "1-10 %"), (1e-3, "0.1-1 %"), (0.0, "< 0.1 %")]
        parts, hi = [], float("inf")
        for lo, name in edges:
            parts.append(f"{name}: {sum(1 for x in se if lo < x <= hi)}")
            hi = lo
        w("  size of the silent changes (share of the variable's range): " + ", ".join(parts))
    inst = sum(1 for b in bases.values() for x in b["sims"] if x.get("saved_added"))
    w(f"  {inst} simulations save no head / concentration / temperature of their own: the baseline copy got a SAVE")
    w("  record for it (output control only, identical in baseline and variants)")
    nz = [r["noise"] for r in {(r["example"], r["sim"]): r for r in vs}.values()]
    if nz:
        w(f"  solver noise of the swept models (tolerances x 0.1, CG -> BICGSTAB): median {np.median(nz):.1e}, "
          f"90 % below {np.quantile(nz, 0.9):.1e}, max {max(nz):.1e} of the variable's range")
    w("")
    sil = [e for e in table if e["n_silent"] and e["class"] == "physics"]
    sil.sort(key=lambda e: -(e["effect_typical"] * e["n_silent_examples"] ** 0.5))
    w(f"3. Silent options: {len(sil)} table entries (of {len(table)}) changed results silently in at least one model")
    w("   effect = largest change of a saved head / concentration / temperature / stage, as a fraction of that")
    w("   variable's range in the baseline (its size where the baseline is uniform); 'typ' = median over the models it changed, k/n = models changed / tested")
    w("")
    w(f"   {'component':10s} {'option':34s} {'direction':16s} {'k/n':>7s} {'typ':>8s} {'max':>8s}  auditor rule / evidence")
    for e in sil[:a.top]:
        ev = e["evidence"] or {}
        w(f"   {e['component']:10s} {e['option'][:34]:34s} {e['direction'][:16]:16s} {str(e['n_silent']) + '/' + str(e['n_tested']):>7s} "
          f"{_g(e['effect_typical']):>8s} {_g(e['effect_max']):>8s}  {e['auditor_rule'] or '-':14s} {ev.get('simulation', '')}"
          + (f"  [only with {', '.join(e['context'][:3])}]" if e.get("context") else ""))
    w("")
    unc = [e for e in sil if not e["auditor_rule"]]
    w(f"4. Not covered by audit_defaults.py: {len(unc)} of the {len(sil)} silent entries have no auditor rule")
    for e in unc[:a.top]:
        w(f"   {e['component']:10s} {e['option'][:34]:34s} {e['direction'][:16]:16s} {str(e['n_silent']) + '/' + str(e['n_tested']):>7s} "
          f"typ {_g(e['effect_typical'])} max {_g(e['effect_max'])}: {one_line(e['description'], 150)}")
    w("")
    w("5. Options that are loud (MF6 says so), top by count")
    loud = sorted((e for e in table if e["n_loud"]), key=lambda e: -e["n_loud"])
    w("   " + "; ".join(f"{e['component']} {e['option']} {e['direction']} {e['n_loud']}/{e['n_tested']}" for e in loud[:14]))
    qw = sorted((e for e in table if e["n_quiet_warning"]), key=lambda e: -e["n_quiet_warning"])
    if qw:
        w("   quiet warnings (listing file only): " + "; ".join(
            f"{e['component']} {e['option']} {e['direction']} {e['n_quiet_warning']}/{e['n_tested']}" for e in qw[:10]))
    w("")
    w("6. Simulations not swept")
    for e, b in sorted(bases.items()):
        for x in b["sims"]:
            if x["status"] != "ok":
                w(f"   {e}/{x['sim']}: baseline {x['status']} ({x.get('err', '')[:90]})")
    for s, why in sorted(skips.items()):
        if "no baseline" not in why:
            w(f"   {s}: {why}")
    w("")
    w("7. Coverage of the definition files")
    dfns = load_dfns(Path(a.dist) / "dfns")
    swept = {r["comp"] for r in vs}
    tested = {(r["comp"], r["block"], r["option"]) for r in vs}
    cand = [(c, b, o) for c in sorted(swept) if c in dfns for b, o in option_labels(dfns[c])]
    miss = [x for x in cand if x not in tested]
    w(f"   keyword-block options of the {len(swept)} swept components: {len(cand)}; varied in at least one model: "
      f"{len(cand) - len(miss)}; never varied: {len(miss)}")
    w("   never varied (the option needs a value or a name the sweep cannot invent and no example sets it):")
    by = defaultdict(list)
    for c, b, o in miss:
        by[c].append(o if b == "OPTIONS" else f"{b}:{o}")
    for c in sorted(by):
        w(f"     {c}: " + ", ".join(by[c]))
    fam = ("gwf", "gwt", "gwe", "prt", "exg", "sim", "sln")
    none = [d for d in sorted(dfns) if d.split("-")[0] in fam and d not in swept and not d.endswith("-oc")]
    w(f"   components with a dfn but no swept example file ({len(none)}): " + ", ".join(none))
    never = sorted((e for e in table if e["class"] == "physics" and not e["n_silent"] and not e["n_quiet_warning"]
                    and e["n_identical"] + e["n_noise"] >= 3 and e["n_loud"] == 0), key=lambda e: -e["n_tested"])
    w(f"   options that ran normally and changed nothing in any model ({len(never)} entries; they may still matter in")
    w("   models the examples do not contain): " + "; ".join(
        f"{e['component']} {e['option']} {e['direction']} 0/{e['n_tested']}" for e in never[:24]))
    w("")
    w("8. The auditor's rules in the sweep (table entries of the options each rule is about)")
    rules = ["dsp-ath2", "sto-iconvert", "sto-transient", "sto-ss", "ssm-missing", "ssm-ledger", "prt-iflowface",
             "lak-sfr-units", "mst-keywords", "mst-decay-sorbed", "mst-kd-units", "ist-cim", "buy-species",
             "csub-pcs0", "oc-saves", "maw-skin", "wel-afr"]

    def row(e):
        return (f"     {e['component']:9s} {e['option'][:30]:30s} {e['direction'][:15]:15s} silent {e['n_silent']}/{e['n_tested']}"
                f" loud {e['n_loud']} quiet-warn {e['n_quiet_warning']} no-effect {e['n_identical'] + e['n_noise']}"
                + (f"  typ {_g(e['effect_typical'])} max {_g(e['effect_max'])}" if e["n_silent"] else ""))

    related = {"prt-iflowface": ("AUXILIARY", ("gwf-riv", "gwf-rch", "gwf-ghb", "gwf-drn", "gwf-evt")),
               "buy-species": ("AUXILIARY", ("gwf-ghb", "gwf-riv", "gwf-drn"))}
    for k, rule in enumerate(rules, 1):
        es = [e for e in table if e["auditor_rule"] == rule]
        rel = [e for e in table if rule in related and e["option"] == related[rule][0]
               and e["component"] in related[rule][1]]
        w(f"   {k:2d}. {rule}" + ("" if es or rel else ": no table entry (not an option the sweep can vary)"))
        for e in es:
            w(row(e))
        for e in rel:
            w(row(e) + "   (related: the auxiliary column is then not read)")
    w("   three recent cases:")
    for comp, opt in (("gwf-drn", "AUXDEPTHNAME"), ("gwf-maw", "CONDEQN"), ("sim-nam", "MXITER")):
        for e in table:
            if e["component"] == comp and e["option"] == opt:
                w(row(e))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    for name in ("case_checks.txt", "SUMMARY_notes.txt"):
        extra = Path(a.out).with_name(name)
        if extra.exists():
            L += ["", extra.read_text().rstrip()]
    Path(a.out).write_text("\n".join(L) + "\n")
    print("\n".join(L))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", nargs="?", default="sweep", choices=("sweep", "distill", "report"))
    ap.add_argument("--dist", default=str(DIST), help="MF6 distribution (dfns/, examples/); only read")
    ap.add_argument("--mf6", default=MF6)
    ap.add_argument("--results", "--out-results", dest="results", default=str(EVAL / "results.jsonl"))
    ap.add_argument("--table", default=str(TABLE))
    ap.add_argument("--out", default=None, help="sweep: results file; report: summary file")
    ap.add_argument("--work", default=None, help="scratch folder for the copies (default: the temp folder)")
    ap.add_argument("--keep-work", action="store_true")
    ap.add_argument("--jobs", type=int, default=min(12, len(os.sched_getaffinity(0))))
    ap.add_argument("--only", default=None, help="regular expression on the example name")
    ap.add_argument("--list", action="store_true", help="sweep: count the variants, run nothing")
    ap.add_argument("--seen", action="append", help="sweep: another results file whose variants are not run again")
    ap.add_argument("--classes", default=None, help="sweep: only these classes, e.g. physics,probe (default: all)")
    ap.add_argument("--base-cap", type=float, default=600.0, help="time limit of a baseline run, s")
    ap.add_argument("--max-sec", type=float, default=150.0, help="sweep only simulations whose baseline is shorter")
    ap.add_argument("--max-dependents", type=int, default=4)
    ap.add_argument("--per-example", type=int, default=3, help="variants of one option per example")
    ap.add_argument("--cap-output", type=int, default=4, help="examples per print_/save_ option (controls)")
    ap.add_argument("--cap-solver", type=int, default=12, help="examples per IMS option")
    ap.add_argument("--thr", type=float, default=THR)
    ap.add_argument("--noise-mult", type=float, default=NOISE_MULT)
    ap.add_argument("--top", type=int, default=40)
    a = ap.parse_args(argv)
    if a.cmd == "sweep":
        a.out = a.out or a.results
        return sweep(a)
    if a.cmd == "distill":
        return distill(a)
    a.out = a.out or str(EVAL / "SUMMARY.txt")
    return report(a)


if __name__ == "__main__":
    sys.exit(main())
