"""Checks of the published-model tasks against tasks/published_models/DESIGN.md, and merge into the set's files.

    python tasks/published_models/build/validate_real.py            checks of records, inputs, manifest
    python tasks/published_models/build/validate_real.py --run      also runs every truth.py and solve.py
    python tasks/published_models/build/validate_real.py --merge    writes tasks.jsonl, prompts/<id>.md, key/answers.json
                                                                     (only when no check fails)

Checks: record and key fields; 3-6 keys with a tolerance each (relative <= 0.10); the text ends with the standard
answer paragraph and names every key; every input exists; no output, listing, report or calibration-result file
among the inputs; every file under inputs/_shared is byte-identical to its member of the downloaded archive zip
(drafts/<group>/shared_manifest.json); with --run: truth.py prints the key's values (USGS files only) and solve.py,
started in a fresh copy of the inputs, lands within tolerance of them.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
RAW = Path("/opt/agentflopy/published_models")
PY = "/opt/agentflopy/envs/flopy/bin/python"
REC_FIELDS = ["id", "tier", "split", "group", "application", "models", "packages", "grid", "features", "inputs",
              "text", "keys", "tol", "why_unambiguous", "source"]
KEY_FIELDS = ["answer", "truth_source", "reference_script", "reference_result", "reference_shift", "tolerance_basis",
              "runtime_s", "usgs_mf6_version", "changes_needed_to_run"]
# never among a solver's inputs: outputs, listings, reports, calibration results, particle results
FORBIDDEN = {".lst", ".list", ".hds", ".bhd", ".hed", ".cbc", ".cbb", ".bud", ".rei", ".res", ".rec", ".pdf",
             ".mpend", ".mppth", ".mplst", ".mpts", ".timeseries", ".pathline", ".endpoint", ".iobj", ".jcb"}
FORBIDDEN_NAMES = ("_out_", ".obs.output", "solution.csv", "head.obs")
HARDER = {"BS", "MK", "PV"}     # groups of the harder set (DESIGN.md, rules H1-H7)


def err_of(got, ref, kind):
    if not isinstance(got, (int, float)) or isinstance(got, bool):
        return None
    return abs(got - ref) / abs(ref) if kind == "rel" and ref != 0 else abs(got - ref)


def last_json(text: str):
    for line in reversed(text.strip().splitlines()):
        line = line.strip()
        if line.startswith("{"):
            try:
                return json.loads(line)
            except ValueError:
                continue
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--ids", default="")
    a = ap.parse_args()
    E, W, recs, keys = [], [], [], {}
    for d in sorted((HERE / "drafts").glob("*")):
        if not (d / "records.json").exists():
            continue
        rs, ks = json.loads((d / "records.json").read_text()), json.loads((d / "keys.json").read_text())
        recs += rs
        keys.update(ks)
        man = json.loads((d / "shared_manifest.json").read_text()) if (d / "shared_manifest.json").exists() else None
        if man is None:
            E.append(f"{d.name}: no shared_manifest.json")
            continue
        entries = man if isinstance(man, list) else man.get("files", man)
        if isinstance(entries, dict):
            entries = [{"path": k, **(v if isinstance(v, dict) else {"sha1": v})} for k, v in entries.items()]
        zips, n_ok = {}, 0
        for e in entries:
            p = HERE / "inputs" / "_shared" / e["path"] if not str(e["path"]).startswith("inputs/") else HERE / e["path"]
            if not p.is_file():
                E.append(f"{d.name}: manifest file missing on disk: {e['path']}")
                continue
            h = hashlib.sha1(p.read_bytes()).hexdigest()
            if h != e.get("sha1"):
                E.append(f"{d.name}: sha1 of {e['path']} differs from the manifest")
            z, m = e.get("zip"), e.get("member")
            if z and m:
                zp = Path(z) if os.path.isabs(z) else RAW / "downloads" / z
                try:
                    zips.setdefault(zp, zipfile.ZipFile(zp))
                    if hashlib.sha1(zips[zp].read(m)).hexdigest() != h:
                        E.append(f"{d.name}: {e['path']} is not byte-identical to {zp.name}:{m}")
                    else:
                        n_ok += 1
                except (OSError, KeyError) as x:
                    E.append(f"{d.name}: cannot read {z}:{m} ({type(x).__name__})")
            else:
                E.append(f"{d.name}: manifest entry without zip/member: {e['path']}")
        on_disk = {str(p.relative_to(HERE / "inputs" / "_shared")) for p in (HERE / "inputs" / "_shared").rglob("*")
                   if p.is_file()} if (HERE / "inputs" / "_shared").is_dir() else set()
        listed = {str(e["path"]).replace("inputs/_shared/", "") for e in entries}
        print(f"{d.name}: {len(rs)} tasks; manifest {len(entries)} files, {n_ok} identical to the archive")
        man_roots = {x.split("/")[0] for x in listed}
        extra = sorted(x for x in on_disk - listed if x.split("/")[0] in man_roots)
        if extra:
            E.append(f"{d.name}: {len(extra)} files under _shared are not in the manifest, e.g. {extra[:3]}")
    want = set(a.ids.split(",")) - {""}
    for r in recs:
        tid = r.get("id", "?")
        for f in REC_FIELDS:
            if f not in r:
                E.append(f"{tid}: record lacks '{f}'")
        k = keys.get(tid)
        if k is None:
            E.append(f"{tid}: no key entry")
            continue
        for f in KEY_FIELDS:
            if f not in k:
                E.append(f"{tid}: key entry lacks '{f}'")
        ks = r.get("keys", [])
        if not 3 <= len(ks) <= 6:
            E.append(f"{tid}: {len(ks)} keys (3-6)")
        if r.get("tier") != "P" or r.get("split") != "test":
            E.append(f"{tid}: tier/split must be P/test")
        for f in ("existing_model", "input_files", "published_model"):
            if f not in r.get("features", []):
                E.append(f"{tid}: feature '{f}' missing")
        text = r.get("text", "")
        tail = text[text.rfind("Write `answer.json`"):] if "Write `answer.json`" in text else ""
        if not tail or '"verified"' not in tail or '"issues"' not in tail:
            E.append(f"{tid}: standard answer paragraph missing")
        for key in ks:
            if f"`{key}`" not in tail:
                E.append(f"{tid}: key {key} not named in the answer paragraph")
            kind, tol = (r.get("tol", {}).get(key) or [None, None])[:2]
            if kind not in ("rel", "abs") or not isinstance(tol, (int, float)) or tol <= 0:
                E.append(f"{tid}: bad tolerance for {key}")
            elif kind == "rel" and tol > 0.10 + 1e-12:
                E.append(f"{tid}: tolerance of {key} is {tol} (> 0.10)")
            if not isinstance(k.get("answer", {}).get(key), (int, float)):
                E.append(f"{tid}: key {key} has no numeric truth")
            if not k.get("truth_source", {}).get(key):
                E.append(f"{tid}: key {key} has no truth_source")
            sh = k.get("reference_shift", {}).get(key)
            if not isinstance(sh, (int, float)):
                E.append(f"{tid}: key {key} has no reference_shift")
            elif sh > 1 / 3 + 1e-9:
                W.append(f"{tid}: reference shift of {key} is {sh:.2f} of the tolerance (rule 6 asks <= 0.33)")
        low = text.lower()
        for hint in ("dvclose", "hclose", "backslash", "csv_outer", "csv_output", "rclosebnd"):
            if hint in low:
                E.append(f"{tid}: the text hints at the changes needed to run ('{hint}')")
        inp = HERE / "inputs" / tid
        if not inp.is_dir():
            E.append(f"{tid}: inputs/{tid}/ missing")
            continue
        for name in r.get("inputs", []):
            if not (inp / name).exists():
                E.append(f"{tid}: input '{name}' missing (or a broken link)")
        nfiles = 0
        allowed = set(r.get("allowed_inputs", []))      # rule H7: binary files the base model itself reads
        for root, dirs, files in os.walk(inp, followlinks=True):
            for f in files:
                nfiles += 1
                fl = f.lower()
                rel = str(Path(root).relative_to(inp) / f)
                if (Path(fl).suffix in FORBIDDEN or any(x in fl for x in FORBIDDEN_NAMES)) and rel not in allowed:
                    E.append(f"{tid}: forbidden file among the inputs: {rel}")
        if r.get("group") in HARDER:                    # rules H1-H4
            if "scenario_build" not in r.get("features", []):
                E.append(f"{tid}: feature 'scenario_build' missing (harder set)")
            conv = k.get("conventions")
            if not isinstance(conv, list) or not conv:
                E.append(f"{tid}: key entry lacks 'conventions' (rule H4)")
            else:
                big = 0
                for c in conv:
                    for f in ("what", "where_in_inputs", "other_plausible_way", "shift"):
                        if f not in c:
                            E.append(f"{tid}: a convention lacks '{f}'")
                    sh = c.get("shift") if isinstance(c.get("shift"), dict) else {}
                    big += any(isinstance(v, (int, float)) and kk in r.get("tol", {}) and abs(v) > r["tol"][kk][1]
                               for kk, v in sh.items())
                if big < 2:
                    W.append(f"{tid}: only {big} unstated convention(s) with a measured shift above the tolerance (rule H4 asks 2)")
        for s in ("truth.py", "solve.py"):
            if not (HERE / "ref" / tid / s).is_file():
                E.append(f"{tid}: ref/{tid}/{s} missing")
        print(f"{tid}: {len(ks)} keys, {nfiles} input files, max reference shift "
              f"{max([v for v in k.get('reference_shift', {}).values() if isinstance(v, (int, float))] or [float('nan')]):.2f} tol")
        if a.run and (not want or tid in want):
            env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONNOUSERSITE": "1"}
            p = subprocess.run([PY, "-I", str(HERE / "ref" / tid / "truth.py")], capture_output=True, text=True, env=env, timeout=1800)
            tr = last_json(p.stdout)
            if p.returncode or not isinstance(tr, dict):
                E.append(f"{tid}: truth.py failed (rc {p.returncode}): {p.stderr.strip()[-200:]}")
            else:
                for key in ks:
                    kind, tol = r["tol"][key][:2]
                    e = err_of(tr.get(key), k["answer"][key], kind)
                    if e is None or e > 1e-6 * (1 if kind == "rel" else max(1.0, abs(k["answer"][key]))):
                        E.append(f"{tid}: truth.py gives {tr.get(key)} for {key}, the key says {k['answer'][key]}")
            ws = RAW / "build" / "_validate" / tid
            shutil.rmtree(ws, ignore_errors=True)
            ws.mkdir(parents=True)
            shutil.copytree(inp, ws / "inputs")
            t0 = time.time()
            p = subprocess.run([PY, "-I", str(HERE / "ref" / tid / "solve.py")], cwd=ws, capture_output=True, text=True, env=env, timeout=3600)
            dt = time.time() - t0
            try:
                ans = json.loads((ws / "answer.json").read_text())
            except (OSError, ValueError):
                ans = None
            if p.returncode or not isinstance(ans, dict):
                E.append(f"{tid}: solve.py failed (rc {p.returncode}): {p.stderr.strip()[-300:]}")
            else:
                parts = []
                for key in ks:
                    kind, tol = r["tol"][key][:2]
                    e = err_of(ans.get(key), k["answer"][key], kind)
                    parts.append(f"{key} {'-' if e is None else f'{e / tol:.2f}'}")
                    if e is None or e > tol:
                        E.append(f"{tid}: reference solver misses {key}: got {ans.get(key)}, truth {k['answer'][key]}, tol {kind} {tol}")
                print(f"   solve.py {dt:.0f} s; |reference - truth| / tol: " + ", ".join(parts))
                if dt > 900:
                    E.append(f"{tid}: reference solver took {dt:.0f} s (> 900)")
    ids = [r.get("id") for r in recs]
    if len(set(ids)) != len(ids):
        E.append("duplicate task ids")
    print(f"\n{len(recs)} tasks, {len(E)} errors, {len(W)} warnings")
    for x in E:
        print("ERROR  ", x)
    for x in W:
        print("WARNING", x)
    if a.merge and not E:
        (HERE / "tasks.jsonl").write_text("".join(json.dumps(r) + "\n" for r in recs))
        (HERE / "key").mkdir(exist_ok=True)
        os.chmod(HERE / "key", 0o700)
        (HERE / "key" / "answers.json").write_text(json.dumps({r["id"]: keys[r["id"]] for r in recs}, indent=1))
        (HERE / "prompts").mkdir(exist_ok=True)
        for r in recs:
            (HERE / "prompts" / f"{r['id']}.md").write_text(r["text"].rstrip() + "\n")
        print(f"merged {len(recs)} tasks -> tasks.jsonl, prompts/, key/answers.json")
    return 1 if E else 0


if __name__ == "__main__":
    sys.exit(main())
