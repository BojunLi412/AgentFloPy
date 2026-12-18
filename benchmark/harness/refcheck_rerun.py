"""Reference check, part 1: re-run every reference model on a copy and compare the result with the stored key.

    python harness/refcheck_rerun.py --mirror DIR [--sets bench3,expert,bench4,bench5,frontier] [--ids A,B]
                                     [--jobs 8] [--timeout 5400] [--force] [--no-bwrap]
    python harness/refcheck_rerun.py --mirror DIR --stage toolkit [--toolkit REPO] [--budget-s 300] ...
    python harness/refcheck_rerun.py --mirror DIR --stage summary --out docs/reviews/refcheck_<date>/rerun.json

Nothing in the repository is changed. DIR gets a mirror of the repository layout (it must lie under one of the run
folders, which the solver sandboxes hide: the mirror holds the reference scripts and answers): links for
everything except tasks/<set>/ref/<id> and tasks/<set>/inputs, which are copied (without earlier MF6 output, trap and
verification runs, and without the stored answer.json). Absolute paths to the repository inside the copied scripts are
pointed at the mirror. The reference script named in the key (ref/<id>/model.py) is then run in its copied folder,
inside a sandbox in which only the mirror is writable (bwrap; --no-bwrap runs it plainly).

stage rerun    per task DIR/_results/<set>/<id>.json:
    status      REPRODUCED   every key equal to the stored key (relative difference <= 1e-6)
                WITHIN_TOL   every key inside the task's tolerance of the key, but not equal
                DIFFERS      a key outside the tolerance
                NO_ANSWER / CRASH / TIMEOUT   the script wrote no answer.json
    max_tol_frac   largest |new - key| in units of the tolerance
    health      of the MF6 runs the script just made: listings found, how many ended normally, time steps that did not
                converge, largest |percent discrepancy| of a model budget table
stage toolkit  runs the agent toolkit's own checks on the fresh reference run (check_all, physics, converge), as
               the finish check does on a solver's run; output in DIR/_toolkit/<set>/<id>/
stage summary  one table without answer values (ids, status, fractions of the tolerance, counts)

The printed lines hold no answer values, so the developer can run this on held-out sets.
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402

ENV_BIN = "/opt/agentflopy/envs/flopy/bin"
PY = f"{ENV_BIN}/python"
MF6_DEVELOP = "/opt/agentflopy/envs/mf6-develop/mf6"
TOOLKIT = P.B / "bench3_runs" / "_repos" / "v2.7.1"
ROOT_SPELLINGS = [str(P.ROOT), "/opt/agentflopy/Agent-FloPy-bench"]
OUT_EXT = {".hds", ".cbc", ".ucn", ".bud", ".lst", ".trk", ".grb", ".pyc"}
SKIP_DIR = re.compile(r"^(traps?|verify.*|ws_verify.*|v_ref|evidence|__pycache__)$", re.I)
TEXT_EXT = {".py", ".sh", ".json", ".txt", ".cfg", ".toml", ".yaml", ".yml"}
SETS = ["bench3", "expert", "bench4", "bench5", "frontier"]


def link_tree(mirror: Path) -> None:
    """Links for everything of the repository except tasks/<set>/ref and tasks/<set>/inputs."""
    mirror.mkdir(parents=True, exist_ok=True)
    for p in P.ROOT.iterdir():
        if p.name in ("tasks", ".git"):
            continue
        d = mirror / p.name
        if not d.exists() and not d.is_symlink():
            d.symlink_to(p)
    for s in SETS:
        src, dst = P.set_dir(s), mirror / "tasks" / P.SETS[s]
        (dst / "ref").mkdir(parents=True, exist_ok=True)
        for p in src.iterdir():
            d = dst / p.name
            if p.name == "ref" or d.exists() or d.is_symlink():
                continue
            if p.name == "inputs":
                shutil.copytree(p, d, symlinks=True)
            else:
                d.symlink_to(p)


def copy_ref(src: Path, dst: Path, mirror: Path) -> None:
    if dst.exists():
        shutil.rmtree(dst)
    for root, dirs, files in os.walk(src):
        rel = Path(root).relative_to(src)
        dirs[:] = [d for d in dirs if not (SKIP_DIR.match(d) and len(rel.parts) == 0) and d != "__pycache__"]
        (dst / rel).mkdir(parents=True, exist_ok=True)
        for f in files:
            p = Path(root) / f
            if p.is_symlink() or p.suffix.lower() in OUT_EXT:
                continue
            try:
                size = p.stat().st_size
            except OSError:
                continue
            if size > 50e6:
                continue
            q = dst / rel / f
            if p.suffix.lower() in TEXT_EXT and size < 5e6:
                t = p.read_text(errors="surrogateescape")
                for spelling in ROOT_SPELLINGS:
                    t = t.replace(spelling, str(mirror))
                q.write_text(t, errors="surrogateescape")
                shutil.copystat(p, q)
            else:
                shutil.copy2(p, q)
    a = dst / "answer.json"
    if a.exists():
        a.rename(dst / "answer.stored.json")


# Work folders that reference scripts name outright (outside their own folder). In the sandbox each task gets its
# own empty copy mounted there; the real folders are never written.
EXT_DIRS = ["/opt/agentflopy/scratch/bench4_flow_runs", "/opt/agentflopy/scratch/bench4_rt_runs",
            str(P.ROOT / "tasks" / "coverage_94" / "drafts" / "special_sites" / "scratch")]


def roots(mirror: Path, s: str, tid: str) -> list:
    """[(folder on the host, the same folder as the sandboxed script sees it)]: the copied reference folder, the
    task's own /tmp, and the task's own copy of every scratch folder a builder hard-coded (the real ones stay
    untouched and read-only)."""
    ws = mirror / "tasks" / P.SETS[s] / "ref" / tid
    out = [(ws, ws), (mirror / "_tmp" / s / tid, Path("/tmp"))]
    out += [(mirror / "_ext" / s / tid / Path(e).name, Path(e)) for e in EXT_DIRS]
    return out


def sandbox(mirror: Path, cwd: Path, use_bwrap: bool, s: str, tid: str) -> list:
    if not use_bwrap:
        return []
    a = ["bwrap", "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc", "--bind", str(mirror), str(mirror)]
    # the copied reference folder also stands at the path of the real one: a script that finds its folder through a
    # shared module of the builder group (resolved to the real repository) then still writes into the copy
    a += ["--bind", str(mirror / "tasks" / P.SETS[s] / "ref" / tid), str(P.set_dir(s) / "ref" / tid)]
    for host, inside in roots(mirror, s, tid)[1:]:
        host.mkdir(parents=True, exist_ok=True)
        try:                      # bwrap 0.6.3 fails to mount on a scratch (Lustre) folder nobody looked at for a
            os.stat(inside)       # few minutes ("Can't create file ...: Read-only file system"); a look first cures it
            os.listdir(inside)[:1]
        except OSError:
            pass
        a += ["--bind", str(host), str(inside)]
    return a + ["--chdir", str(cwd), "--die-with-parent"]


def fresh_sims(mirror: Path, s: str, tid: str, t0: float) -> list:
    """[(mfsim.lst on the host, simulation folder as seen in the sandbox)] of the runs made since t0, oldest first."""
    out = []
    for host, inside in roots(mirror, s, tid):
        for p in host.rglob("mfsim.lst") if host.is_dir() else []:
            try:
                if p.stat().st_mtime >= t0:
                    out.append((p, inside / p.parent.relative_to(host)))
            except OSError:
                pass
    return sorted(out, key=lambda x: x[0].stat().st_mtime)


SITECUSTOMIZE = '''import collections
import os
import shutil
import tempfile

_made, _kept = set(), collections.deque()
_mkdtemp, _rmtree = tempfile.mkdtemp, shutil.rmtree


def _later(p):
    _kept.append(p)
    while len(_kept) > 6:
        old = _kept.popleft()
        _made.discard(old)
        _rmtree(old, ignore_errors=True)


def mkdtemp(*a, **k):
    d = _mkdtemp(*a, **k)
    _made.add(os.path.realpath(d))
    return d


def rmtree(path, *a, **k):
    try:
        p = os.path.realpath(os.fspath(path))
    except TypeError:
        return _rmtree(path, *a, **k)
    if p in _made:
        return _later(p)
    return _rmtree(path, *a, **k)


def _cleanup(self_or_cls, name=None, *a, **k):
    name = name if isinstance(name, str) else getattr(self_or_cls, "name", None)
    if name:
        _later(os.path.realpath(name))


tempfile.mkdtemp = mkdtemp
shutil.rmtree = rmtree
if os.environ.get("REFCHECK_KEEP_ALL"):       # --keep-all: no folder is deleted at all (scripts that clean up their
    shutil.rmtree = lambda *a, **k: None      # own work folder by name); use only where the key still reproduces
tempfile.TemporaryDirectory.cleanup = _cleanup
tempfile.TemporaryDirectory._cleanup = classmethod(_cleanup)
'''


def run_env(mirror: Path) -> dict:
    e = {k: v for k, v in os.environ.items() if k in ("HOME", "USER", "LANG", "LC_ALL", "TERM", "LD_LIBRARY_PATH")}
    cfg = mirror / "_mplconfig"
    cfg.mkdir(exist_ok=True)
    e.update(PATH=f"{ENV_BIN}:/usr/bin:/bin", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg",
             MPLCONFIGDIR=str(cfg), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
             MF6_DEVELOP=MF6_DEVELOP, MF6_EXE=f"{ENV_BIN}/mf6")
    # Temporary work folders (tempfile.mkdtemp / TemporaryDirectory, in the task's own /tmp or wherever the script
    # makes them) are not deleted at once: the last six a process asks to delete are kept, so that the MF6 listings
    # of scripts that work in one can be looked at afterwards. Nothing else about the script changes.
    site = mirror / "_site"
    site.mkdir(exist_ok=True)
    (site / "sitecustomize.py").write_text(SITECUSTOMIZE)
    e["PYTHONPATH"] = str(site)
    if os.environ.get("REFCHECK_KEEP_ALL"):
        e["REFCHECK_KEEP_ALL"] = "1"
    return e


def tol_frac(new, ref, tol) -> float | None:
    """|new - ref| in units of the tolerance; 0 for null answered by null; None when not comparable."""
    if ref is None:
        return 0.0 if new is None else math.inf
    if not isinstance(new, (int, float)) or isinstance(new, bool) or not math.isfinite(new):
        return None
    kind, t = tol
    e = abs(new - ref) / abs(ref) if kind == "rel" and ref != 0 else abs(new - ref)
    return e / float(t)


def rel_diff(new, ref) -> float | None:
    if ref is None:
        return 0.0 if new is None else math.inf
    if not isinstance(new, (int, float)) or isinstance(new, bool) or not math.isfinite(new):
        return None
    return abs(new - ref) / max(abs(ref), abs(new), 1e-300) if new != ref else 0.0


def compare(rec: dict, key_answer: dict, new: dict) -> dict:
    out = {}
    for k in rec["keys"]:
        ref = key_answer.get(k)
        out[k] = {"present": k in new, "tol_frac": tol_frac(new.get(k), ref, rec["tol"][k]) if k in new else None,
                  "rel_diff": rel_diff(new.get(k), ref) if k in new else None}
    return out


DISC = re.compile(r"PERCENT DISCREPANCY\s*=\s*([-+0-9.eE]+)")


def health(mirror: Path, s: str, tid: str, t0: float) -> dict:
    h = {"sims": 0, "normal": 0, "nonconverged_steps": 0, "max_abs_discrepancy_pct": 0.0, "listings": 0}
    for host, _ in roots(mirror, s, tid):
        for lst in host.rglob("*.lst") if host.is_dir() else []:
            try:
                if lst.stat().st_mtime < t0 - 1:
                    continue
                size = lst.stat().st_size
                with open(lst, "r", errors="replace") as f:
                    if lst.name == "mfsim.lst":
                        if size > 4e6:
                            f.seek(size - 4_000_000)
                        t = f.read()
                        h["sims"] += 1
                        h["normal"] += "Normal termination" in t[-4000:]
                        m = re.search(r"convergence failure occurred\s+(\d+)\s+time", t, re.I)
                        h["nonconverged_steps"] += int(m.group(1)) if m else 0
                    else:
                        h["listings"] += 1
                        for line in f:
                            if "PERCENT DISCREPANCY" in line:
                                for v in DISC.findall(line):
                                    try:
                                        h["max_abs_discrepancy_pct"] = max(h["max_abs_discrepancy_pct"], abs(float(v)))
                                    except ValueError:
                                        pass
            except OSError:
                continue
    return h


def take_lock(f: Path, force: bool) -> bool:
    """One runner per task: several runners (a batch job and a local one) can share a mirror."""
    f.parent.mkdir(parents=True, exist_ok=True)
    if force:
        f.unlink(missing_ok=True)
    try:
        fd = os.open(f, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    os.write(fd, f"{os.uname().nodename} {os.getpid()} {time.strftime('%F %T')}\n".encode())
    os.close(fd)
    return True


def one_rerun(s: str, rec: dict, key: dict, a) -> dict:
    tid = rec["id"]
    mirror = a.mirror
    res_f = mirror / "_results" / s / f"{tid}.json"
    redo = a.force
    if res_f.exists() and not a.force:
        old = json.loads(res_f.read_text())
        # --redo-incomplete: a run that gave no answer, or left no MF6 listing to look at, is made again
        redo = a.redo_incomplete and (old.get("status") not in ("REPRODUCED", "WITHIN_TOL", "PARTIAL")
                                      or not (old.get("health") or {}).get("sims"))
        if not redo:
            return old
    if not take_lock(mirror / "_locks" / "rerun" / s / f"{tid}.lock", redo):
        return {"set": s, "id": tid, "status": "LOCKED"}
    src = P.set_dir(s) / "ref" / tid
    dst = mirror / "tasks" / P.SETS[s] / "ref" / tid
    script = Path(key[tid].get("reference_script") or f"ref/{tid}/model.py").name
    r = {"set": s, "id": tid, "tier": rec.get("tier"), "split": rec.get("split"), "script": script}
    copy_ref(src, dst, mirror)
    for host, _ in roots(mirror, s, tid)[1:]:
        shutil.rmtree(host, ignore_errors=True)
    stored = {}
    if (dst / "answer.stored.json").exists():
        try:
            stored = json.loads((dst / "answer.stored.json").read_text())
        except json.JSONDecodeError:
            stored = {}
    # a key corrected by adjudication (harness/apply_corrections.py) whose reference script is still the original one:
    # the script is expected to give the ORIGINAL answer, which the key entry keeps
    target = key[tid]["answer"]
    if key[tid].get("original_answer") and not (key[tid].get("correction") or {}).get("corrected_script"):
        target = key[tid]["original_answer"]
        r["compared_with"] = "original_answer (the key was corrected by adjudication; no corrected script on file)"
    r["stored_vs_key"] = compare(rec, target, stored) if isinstance(stored, dict) else {}
    t0 = time.time()
    log = dst / "refcheck_rerun.log"
    try:
        with open(log, "w") as lf:
            p = subprocess.run(sandbox(mirror, dst, not a.no_bwrap, s, tid) + [PY, script], cwd=dst, env=run_env(mirror),
                               stdout=lf, stderr=subprocess.STDOUT, timeout=a.timeout)
        r["rc"] = p.returncode
    except subprocess.TimeoutExpired:
        r["rc"] = "timeout"
    r["seconds"] = round(time.time() - t0, 1)
    new = None
    cand = [dst / "answer.json"] if (dst / "answer.json").exists() else sorted(
        (p for p in dst.glob("answer*.json") if p.name != "answer.stored.json" and p.stat().st_mtime >= t0 - 1),
        key=lambda p: p.stat().st_mtime)[-1:]          # e.g. a corrected script that writes answer_corrected.json
    if cand:
        r["answer_file"] = cand[0].name
        try:
            new = json.loads(cand[0].read_text())
        except json.JSONDecodeError:
            new = None
    if not isinstance(new, dict):
        r["status"] = "TIMEOUT" if r["rc"] == "timeout" else "CRASH" if r["rc"] != 0 else "NO_ANSWER"
    else:
        r["keys"] = compare(rec, target, new)
        fr = [v["tol_frac"] for v in r["keys"].values()]
        rd = [v["rel_diff"] for v in r["keys"].values()]
        r["keys_present"] = f"{sum(v['present'] for v in r['keys'].values())}/{len(r['keys'])}"
        have = [v for v in r["keys"].values() if v["present"]]
        if have and len(have) < len(r["keys"]) and all(v["rel_diff"] is not None and v["rel_diff"] <= 1e-6 for v in have):
            r["status"] = "PARTIAL"        # the script alone writes some of the keys (the builder ran further cases)
            r["max_tol_frac"] = None
        elif any(x is None for x in fr):
            r["status"] = "DIFFERS"
            r["max_tol_frac"] = None
        else:
            r["max_tol_frac"] = max(fr) if fr else 0.0
            r["max_rel_diff"] = max(rd) if rd else 0.0
            r["status"] = ("REPRODUCED" if r["max_rel_diff"] <= 1e-6 else
                           "WITHIN_TOL" if r["max_tol_frac"] <= 1.0 else "DIFFERS")
        r["new_answer"] = {k: new.get(k) for k in rec["keys"]}
    r["health"] = health(mirror, s, tid, t0)
    res_f.parent.mkdir(parents=True, exist_ok=True)
    res_f.write_text(json.dumps(r, indent=1, default=str))
    return r


TAG = re.compile(r"^\s*\[(FAIL|WARN)\]\s*(.*)")


def one_toolkit(s: str, rec: dict, a) -> dict:
    tid = rec["id"]
    mirror = a.mirror
    out = mirror / "_toolkit" / s / tid
    done = out / "done.json"
    if done.exists() and not a.force:
        return json.loads(done.read_text())
    ws = mirror / "tasks" / P.SETS[s] / "ref" / tid
    r = {"set": s, "id": tid}
    res_f = mirror / "_results" / s / f"{tid}.json"
    if not res_f.exists() or json.loads(res_f.read_text()).get("status") not in ("REPRODUCED", "WITHIN_TOL", "PARTIAL", "DIFFERS"):
        r["skipped"] = "no fresh answer"
        return r
    if not take_lock(mirror / "_locks" / "toolkit" / s / f"{tid}.lock", a.force):
        r["skipped"] = "locked by another runner"
        return r
    out.mkdir(parents=True, exist_ok=True)
    tools = a.toolkit / "skills_v2" / "tools"
    scratch = mirror / "_convscratch" / s / tid
    scratch.mkdir(parents=True, exist_ok=True)
    # the simulations the reference script just ran (not the stale input files of older verification runs, and
    # not its own trap runs, which are wrong on purpose): the four run last
    lock = mirror / "_locks" / "rerun" / s / f"{tid}.lock"
    t0 = lock.stat().st_mtime - 2 if lock.exists() else 0.0
    pairs = [(host, inside) for host, inside in fresh_sims(mirror, s, tid, t0) if "trap" not in str(inside).lower()]
    fresh = [inside for _, inside in pairs]
    sims = fresh[-4:]
    r["fresh_sims"], r["checked_sims"] = len(fresh), len(sims)
    r["checked_normal"] = r["checked_unconverged_steps"] = 0
    for host, _ in pairs[-4:]:            # the last runs are the ones an answer is read from
        try:
            tail = host.read_text(errors="replace")[-6000:]
        except OSError:
            continue
        r["checked_normal"] += "Normal termination" in tail
        m = re.search(r"convergence failure occurred\s+(\d+)\s+time", tail, re.I)
        r["checked_unconverged_steps"] += int(m.group(1)) if m else 0
    if not sims:
        r["skipped"] = "no fresh simulation outside trap folders"
        done.write_text(json.dumps(r, indent=1))
        return r
    sim_args = [x for d in sims for x in ("--sim", str(d))]
    cmds = [("check_all", [PY, str(tools / "check_all.py"), str(d)]) for d in sims] + [
        ("physics", [PY, str(tools / "physics.py"), str(ws), *sim_args, "--json", str(out / "physics.json")]),
        ("converge", [PY, str(tools / "converge.py"), str(ws), *sim_args, "--budget-s", str(a.budget_s), "--jobs", "1",
                      "--scratch", str(scratch), "--json", str(out / "converge.json")])]
    texts = collections.defaultdict(str)
    for name, cmd in cmds:
        t1 = time.time()
        try:
            p = subprocess.run(sandbox(mirror, ws, not a.no_bwrap, s, tid) + cmd, cwd=ws, env=run_env(mirror),
                               capture_output=True, text=True, errors="replace", timeout=a.timeout)
            rc, txt = p.returncode, p.stdout + ("\n--- stderr ---\n" + p.stderr if p.stderr.strip() else "")
        except subprocess.TimeoutExpired:
            rc, txt = "timeout", ""
        where = cmd[2] if name == "check_all" else ""
        texts[name] += f"##### {name} {where} rc={rc}\n{txt}\n"
        fails, warns = [], []
        for line in txt.splitlines():
            m = TAG.match(line)
            if m:
                (fails if m.group(1) == "FAIL" else warns).append(m.group(2)[:400])
        e = r.setdefault(name, {"rc": 0, "seconds": 0.0, "n_fail": 0, "n_warn": 0, "fail_rules": [], "warn_rules": []})
        e["rc"] = rc if e["rc"] in (0, None) or rc in (2, "timeout") else e["rc"]
        e["seconds"] = round(e["seconds"] + time.time() - t1, 1)
        e["n_fail"] += len(set(fails))
        e["n_warn"] += len(set(warns))
        # the first word of a tagged line is the rule or check name: enough to count by kind without the content
        e["fail_rules"] = sorted(set(e["fail_rules"]) | {x.split()[0].rstrip(":") for x in fails if x.split()})
        e["warn_rules"] = sorted(set(e["warn_rules"]) | {x.split()[0].rstrip(":") for x in warns if x.split()})
    for name, txt in texts.items():
        (out / f"{name}.txt").write_text(txt)
    shutil.rmtree(scratch, ignore_errors=True)
    done.write_text(json.dumps(r, indent=1))
    return r


def tasks_of(s: str) -> tuple:
    S = P.set_dir(s)
    recs = [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]
    return recs, json.loads((S / "key" / "answers.json").read_text())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mirror", type=Path, required=True)
    ap.add_argument("--sets", default=",".join(SETS))
    ap.add_argument("--ids", default="")
    ap.add_argument("--stage", default="rerun", choices=["rerun", "toolkit", "summary"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--timeout", type=float, default=5400.0)
    ap.add_argument("--budget-s", type=float, default=300.0)
    ap.add_argument("--toolkit", type=Path, default=TOOLKIT)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--redo-incomplete", action="store_true")
    ap.add_argument("--no-bwrap", action="store_true")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--allow-visible", action="store_true",
                    help="accept a mirror outside the folders the solver sandboxes hide (only when no session runs)")
    a = ap.parse_args()
    a.mirror = a.mirror.resolve()
    # The mirror holds copies of the reference scripts and their answers. The solver sandboxes (harness/run_claude.py)
    # show the whole disk read-only and hide only the benchmark repository and the run folders, so a mirror anywhere
    # else (scratch, home) is readable by a running session. On 2026-11-10 one stood on scratch for five hours.
    hidden = [P.runs_dir(s) for s in P.SETS]
    if a.stage != "summary" and not a.allow_visible and not any(h in a.mirror.parents for h in hidden):
        print("refused: put the mirror under a run folder, e.g. " + str(P.runs_dir("bench3") / "_refcheck" / "<date>") +
              " (hidden from the solver sandboxes), or pass --allow-visible when no session is running")
        return 2
    ids = set(filter(None, a.ids.split(",")))
    todo = []
    for s in a.sets.split(","):
        recs, key = tasks_of(s)
        todo += [(s, r, key) for r in recs if not ids or r["id"] in ids]

    if a.stage == "summary":
        rows = []
        for s, rec, _ in todo:
            f = a.mirror / "_results" / s / f"{rec['id']}.json"
            r = json.loads(f.read_text()) if f.exists() else {"set": s, "id": rec["id"], "status": "NOT_RUN"}
            row = {k: r.get(k) for k in ("set", "id", "tier", "split", "status", "rc", "seconds", "max_tol_frac",
                                         "max_rel_diff", "keys_present", "answer_file", "compared_with", "health")}
            sv = [v.get("tol_frac") for v in (r.get("stored_vs_key") or {}).values()]
            row["stored_answer_max_tol_frac"] = None if (not sv or any(x is None for x in sv)) else max(sv)
            t = a.mirror / "_toolkit" / s / rec["id"] / "done.json"
            if t.exists():
                row["toolkit"] = {k: v for k, v in json.loads(t.read_text()).items() if k not in ("set", "id")}
            rows.append(row)
        if a.out:
            a.out.parent.mkdir(parents=True, exist_ok=True)
            a.out.write_text(json.dumps(rows, indent=1))
        for s in a.sets.split(","):
            c = collections.Counter(r["status"] for r in rows if r["set"] == s)
            print(f"{s:9s} {sum(c.values()):4d} tasks: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
        return 0

    link_tree(a.mirror)

    def work(item):
        s, rec, key = item
        try:
            return one_rerun(s, rec, key, a) if a.stage == "rerun" else one_toolkit(s, rec, a)
        except Exception as e:  # noqa: BLE001
            return {"set": s, "id": rec["id"], "status": f"HARNESS_ERROR {type(e).__name__}: {e}"[:200]}

    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        for r in ex.map(work, todo):
            if a.stage == "rerun":
                h = r.get("health") or {}
                f = r.get("max_tol_frac")
                print(f"{r['set']:9s} {r['id']:6s} {str(r.get('status')):11s} "
                      f"tol_frac {'-' if f is None else format(f, '.3g'):>8s}  {r.get('seconds', 0):7.1f} s  "
                      f"sims {h.get('sims', 0)}/{h.get('normal', 0)} normal, nonconv {h.get('nonconverged_steps', 0)}, "
                      f"disc {h.get('max_abs_discrepancy_pct', 0):.3g} %", flush=True)
            else:
                print(f"{r['set']:9s} {r['id']:6s} " + (r.get("skipped") or f"sims {r.get('checked_sims')}/{r.get('fresh_sims')}  " + "  ".join(
                    f"{k} rc={v['rc']} F{v['n_fail']} W{v['n_warn']} {v['seconds']:.0f}s"
                    for k, v in r.items() if isinstance(v, dict))), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
