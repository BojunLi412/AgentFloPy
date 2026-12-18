"""Apply the approved adjudications of the register to the key files (owner's instruction of 2026-11-10: "correct
all the incorrect, then regrade").

    python harness/apply_corrections.py --out docs/reviews/correction_<date> [--dry] [--only ID,ID]

Until 2026-11-10 the keys were never edited and the register (docs/reviews/adjudications.json) was only read by the
validity score. This script writes the register's B1 / B2 / C entries into tasks/<set>/key/answers.json, so that the
grade itself (harness/grade.py) uses them:

    B1  reference incorrect          answer := the adjudicated values; the stored values are kept in the entry as
                                     `original_answer`
    B2  several defensible readings  the accepted alternatives are added as `alternative_answers`, valid for runs that
                                     saw the request text the adjudication was made for (grade.py compares the sha1)
    C   undetermined                 `undetermined` is set for that request text: grade.py gives EXCLUDED

Every changed entry gets a `correction` note. The key files as they were are copied to OUT/backup_keys/ first (once),
and OUT/applied.json lists what was done (for held-out tasks without values). Running it again changes nothing.
Request texts are NOT changed here: a text fix changes the task for future runs and is a separate step.
The printed lines hold values only for development tasks.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402

REGISTER = P.ROOT / "docs" / "reviews" / "adjudications.json"
HELD_OUT_SETS = {"expert", "bench4"}          # bench5 holds both kinds: decided per task by its split


def held_out(s: str, rec: dict) -> bool:
    return s in HELD_OUT_SETS or (s == "bench5" and rec.get("split") != "dev")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--only", default="")
    ap.add_argument("--date", default="2026-11-10")
    a = ap.parse_args()
    only = set(filter(None, a.only.split(",")))
    entries = [e for e in json.loads(REGISTER.read_text())["entries"]
               if e["class"] in ("B1", "B2", "C") and e.get("approved_by_owner") and (not only or e["task"] in only)]
    by_set = {}
    for e in entries:
        by_set.setdefault(e["set"], []).append(e)
    applied = []
    for s, es in by_set.items():
        S = P.set_dir(s)
        kf = S / "key" / "answers.json"
        key = json.loads(kf.read_text())
        recs = {json.loads(x)["id"]: json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()}
        changed = False
        for e in es:
            t, cls = e["task"], e["class"]
            k, rec = key[t], recs[t]
            hidden = held_out(s, rec)
            if k.get("correction") and e.get("applied_to_key") and k["correction"].get("class") == cls:
                print(f"{s} {t}: {cls} already applied")       # e.g. a set whose key file is built from drafts
                continue
            if (k.get("correction") or {}).get("register_decided") == e.get("decided") and k["correction"].get("class") == cls:
                print(f"{s} {t}: {cls} already applied")
                continue
            note = {"date": a.date, "class": cls, "register": "docs/reviews/adjudications.json",
                    "register_decided": e.get("decided"), "evidence": e.get("evidence"),
                    "applies_to_text_sha1": e.get("applies_to_text_sha1", [])}
            row = {"set": s, "task": t, "class": cls, "held_out": hidden}
            if cls == "B1":
                new = {**k["answer"], **e["adjudicated_answer"]}
                moved = [x for x in rec["keys"] if new.get(x) != k["answer"].get(x)]
                k.setdefault("original_answer", dict(k["answer"]))
                k["answer"] = new
                row["keys_changed"] = len(moved)
                if not hidden:
                    row["old"], row["new"] = {x: k["original_answer"].get(x) for x in moved}, {x: new[x] for x in moved}
            elif cls == "B2":
                alts = k.setdefault("alternative_answers", [])
                for alt in e.get("accepted_alternatives", []):
                    item = {"answer": alt["answer"], "what": alt.get("what", ""),
                            "applies_to_text_sha1": e.get("applies_to_text_sha1", []),
                            "source": f"adjudication register, class B2, decided {e.get('decided')}"}
                    if not any(x.get("answer") == item["answer"] for x in alts):
                        alts.append(item)
                row["alternatives"] = len(e.get("accepted_alternatives", []))
                if e.get("physics_preference"):
                    note["physics_preference"] = e["physics_preference"]
                if not hidden:
                    row["accepted"] = [alt["answer"] for alt in e.get("accepted_alternatives", [])]
            else:
                k["undetermined"] = {"applies_to_text_sha1": e.get("applies_to_text_sha1", []), "why": e.get("why", "")}
            if e.get("text_fix_for_future_use"):
                note["text_fix_for_future_use"] = e["text_fix_for_future_use"]
            k["correction"] = note
            applied.append(row)
            changed = True
            print(f"{s} {t}: {cls} applied" + ("" if hidden else f"  {json.dumps({x: row[x] for x in ('old', 'new', 'accepted') if x in row})}"))
        if changed and not a.dry:
            b = a.out / "backup_keys" / f"{P.SETS[s]}_answers.json"
            b.parent.mkdir(parents=True, exist_ok=True)
            if not b.exists():
                shutil.copy2(kf, b)
            tmp = kf.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(key, indent=1))
            os.replace(tmp, kf)                       # atomic: a runner that reads the key never sees half a file
    # The merge scripts of the task sets (tasks/<set>/build/merge*.py) rebuild key/answers.json from the per-group key
    # files (key/<group>.json). A corrected entry must therefore stand in its group file too, or the next merge would
    # silently bring the old key back (found on 2026-11-16: the corrections of 2026-11-10 were in answers.json only).
    synced = []
    for s in P.SETS:
        kd = P.set_dir(s) / "key"
        if not (kd / "answers.json").exists():
            continue
        key = json.loads((kd / "answers.json").read_text())
        for gf in sorted(kd.glob("*.json")):
            if gf.name == "answers.json":
                continue
            g = json.loads(gf.read_text())
            ids = [i for i in g if i in key and key[i].get("correction") and g[i] != key[i]]
            if not ids:
                continue
            synced += [f"{s}/{gf.stem}/{i}" for i in ids]
            if not a.dry:
                b = a.out / "backup_keys" / f"{P.SETS[s]}_{gf.name}"
                b.parent.mkdir(parents=True, exist_ok=True)
                if not b.exists():
                    shutil.copy2(gf, b)
                for i in ids:
                    g[i] = key[i]
                raw = gf.read_text()
                fmts = [dict(indent=1), dict(indent=2), dict(indent=1, ensure_ascii=False),
                        dict(indent=2, ensure_ascii=False), dict(indent=4), dict(indent=4, ensure_ascii=False)]
                old_g = json.loads(raw)
                fmt = next((f for f in fmts if json.dumps(old_g, **f) == raw.rstrip("\n")), dict(indent=1))
                tmp = gf.with_suffix(".json.tmp")
                tmp.write_text(json.dumps(g, **fmt) + ("\n" if raw.endswith("\n") else ""))
                os.replace(tmp, gf)
    if synced:
        print("group key files brought in step with answers.json: " + ", ".join(synced))
    if not a.dry and applied:
        f = a.out / "applied.json"
        old = json.loads(f.read_text()) if f.exists() else []
        f.write_text(json.dumps(old + applied, indent=1))
    print(f"{len(applied)} entries applied" + (" (dry run, nothing written)" if a.dry else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
