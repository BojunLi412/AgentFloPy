"""Remove MF6 binary output that a finished run left in its workspace under a non-standard name (e.g. a budget file
named .cbb), as run_bench5.strip_binaries does for the standard extensions. A file is removed when it is larger than
1 MB, holds a NUL byte in its first 8 KB (binary), is not in the task's inputs/ copy, and is not an image or a
document. The grader reads only text (mfsim.lst, the scripts, answer and provenance files, the transcript), so no
grade changes.

    python harness/strip_outputs.py RUN_DIR [RUN_DIR ...]     (each a finished run's workspace)
    python harness/strip_outputs.py --conds-glob '*_abl_*'    (every finished run of those conditions, all four sets)
    python harness/strip_outputs.py --conds-glob '[a-z]*' --move-to DIR [--workers 4]
        move instead of delete (owner's choice 2026-10-31 for the older campaigns): each file is copied to
        DIR/<runs root>/<condition>/<task>/<path in the workspace>, the copy's size is checked, then the original is
        removed; DIR/manifest_<time>.tsv lists source, copy and bytes of every file moved.
"""
import argparse
import os
import shutil
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

B = Path("/opt/agentflopy")
KEEP = {".png", ".jpg", ".jpeg", ".gif", ".svg", ".pdf", ".zip", ".gz", ".npz", ".xlsx", ".docx"}
MIN_BYTES = 1_000_000


def is_binary(f: Path) -> bool:
    try:
        with open(f, "rb") as fh:
            return b"\0" in fh.read(8192)
    except OSError:
        return False


def strip(ws: Path, dry: bool = False) -> tuple[int, int]:
    n = size = 0
    for f in ws.rglob("*"):
        try:
            if not f.is_file() or f.is_symlink() or f.relative_to(ws).parts[:1] == ("inputs",):
                continue
            s = f.stat().st_size
            if s < MIN_BYTES or f.suffix.lower() in KEEP or not is_binary(f):
                continue
            if not dry:
                f.unlink()
            n += 1
            size += s
        except OSError:
            continue
    return n, size


_LOCK = threading.Lock()


def move(ws: Path, dest_root: Path, manifest) -> tuple[int, int]:
    """Like strip(), but each file is copied under dest_root first (size checked) and removed only then."""
    n = size = 0
    root = ws.parent.parent.name               # bench3_runs, ...
    for f in ws.rglob("*"):
        try:
            if not f.is_file() or f.is_symlink() or f.relative_to(ws).parts[:1] == ("inputs",):
                continue
            s = f.stat().st_size
            if s < MIN_BYTES or f.suffix.lower() in KEEP or not is_binary(f):
                continue
            dst = dest_root / root / ws.parent.name / ws.name / f.relative_to(ws)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(f, dst)            # the filer refuses chmod: no permission copy
            try:
                os.utime(dst, (f.stat().st_atime, f.stat().st_mtime))
            except OSError:
                pass
            if dst.stat().st_size != s:
                print(f"SIZE MISMATCH, kept: {f}", flush=True)
                continue
            f.unlink()
            with _LOCK:
                manifest.write(f"{f}\t{dst}\t{s}\n")
                manifest.flush()
            n += 1
            size += s
        except OSError as e:
            print(f"ERROR, kept: {f}: {e}", flush=True)
            continue
    return n, size


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="*", type=Path)
    ap.add_argument("--conds-glob")
    ap.add_argument("--dry", action="store_true", help="count only, remove nothing")
    ap.add_argument("--move-to", type=Path, help="move the files there instead of deleting them")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    dirs = list(a.dirs)
    if a.conds_glob:
        for root in ("bench3_runs", "bench4_runs", "bench5_runs", "expert_runs"):
            for meta in (B / root / "_meta").glob(f"{a.conds_glob}/*"):
                if (meta / "result.json").is_file():
                    dirs.append(B / root / meta.parent.name / meta.name)
    tot_n = tot_s = 0
    if a.move_to:
        a.move_to.mkdir(parents=True, exist_ok=True)
        with open(a.move_to / f"manifest_{time.strftime('%Y%m%d_%H%M%S')}.tsv", "a") as mf, \
                ThreadPoolExecutor(a.workers) as ex:
            for k, (n, s) in enumerate(ex.map(lambda d: move(d, a.move_to, mf) if d.is_dir() else (0, 0), dirs), 1):
                tot_n += n
                tot_s += s
                if k % 500 == 0:
                    print(f"  {k}/{len(dirs)} workspaces, {tot_n} files, {tot_s / 1e9:.1f} GB moved", flush=True)
        print(f"strip_outputs: {len(dirs)} workspaces, {tot_n} files moved to {a.move_to}, {tot_s / 1e9:.1f} GB")
        return 0
    for d in dirs:
        if d.is_dir():
            n, s = strip(d, a.dry)
            tot_n += n
            tot_s += s
    print(f"strip_outputs: {len(dirs)} workspaces, {tot_n} files {'would be ' if a.dry else ''}removed, {tot_s / 1e9:.1f} GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
