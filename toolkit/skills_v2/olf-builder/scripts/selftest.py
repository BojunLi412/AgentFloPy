"""Self-test of the EXPERIMENTAL OLF skill: build every template mode, run MF6, run check_olf.py on it.

Default --exe: the MF6 nightly $MF6_DEVELOP (default /opt/agentflopy/envs/mf6-develop/mf6, scripts/get_mf6_develop.sh)
(6.9.0.dev0+67116fb) when it exists, else the repo .bin/mf6. The level follows the executable:
  RUN level    (nightly / develop build): every mode runs and is checked with its analytical option
               (--plane, --rising, --depression; coupled: exchange and total balance).
  PARSE level  (release MF6 6.8.1: refuses OLF, details.md P13): MF6 parses the static input and stops
               at the develop-mode gate; check_olf.py --parse-only runs the static checks only.
               NOTHING IS SIMULATED; --require-run turns this into a failure.

Negative controls (check_olf.py must FAIL with one of the named texts):
  neg_no_timeconv     DFW without TIME_CONVERSION (P1)
  neg_zdg_seconds     ZDG rough = n, not n/86400 (P1: ZDG ignores TIME_CONVERSION; run: outflow 0.82 m3/d)
  neg_cdb_seconds     CDB width = 4 m, not 4*86400 (P1, P10; run: the depression keeps 540 instead of 482 m3)
  neg_strt_depth      IC STRT = 0 (a depth) on the sloping plane (P2)
  neg_cfact_length    exchange CFACT = DELR (a length) instead of the cell area (P5)
  neg_pcp_3index      PCP rows "1 1 j rate" on DIS2D (P11; run: rain x21 on cell 1)
  neg_exg_extra       an extra integer in every EXCHANGEDATA row (P16)
  neg_row_layout      DIS2D BOTTOM 10 values per line on a 15-column grid (P12; MF6 stops)
  neg_dfw_typo        misspelled DFW option (MF6 stops)
  neg_fixed_steps     coupled with bedleak 2 and fixed 2-min steps, no ATS (P18; MF6 crashes)  [run level]
  neg_release_gate    the plane checked WITHOUT --parse-only on a release build (P13)        [parse level]

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR] [--require-run]
Exit code 1 if a positive case FAILs, a negative control is not caught, a check crashes, or
(--require-run) the executable refuses OLF.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True

SKILL = Path(__file__).resolve().parents[1]
TEMPLATE = SKILL / "reference" / "olf_template.py"
CHECK = SKILL / "scripts" / "check_olf.py"
NIGHTLY = Path(os.environ.get("MF6_DEVELOP", str(Path("/opt/agentflopy/envs/mf6-develop/mf6"))))
DEFAULT_EXE = str(NIGHTLY) if NIGHTLY.exists() else str(SKILL.parents[1] / ".bin" / "mf6")
sys.path.insert(0, str(SKILL))
import tools_olf as T  # noqa: E402


def load_template():
    spec = importlib.util.spec_from_file_location("_olf_template", TEMPLATE)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def flatten_bottom(ws: Path):
    """neg_row_layout: DIS2D BOTTOM as one block of 10 values per line (rows run on)."""
    p = ws / "olf.dis2d"
    g = T.read_grid(ws, "olf")
    txt = p.read_text()
    start, end = txt.index("BOTTOM"), txt.index("END GRIDDATA")
    p.write_text(txt[:start - 2] + "\n".join("  " + l for l in T.array_lines("BOTTOM", g["bottom"])) + "\n" + txt[end:])


def pcp_3index(ws: Path):
    """neg_pcp_3index: '1 j rate' -> '1 1 j rate' (a 3-integer cellid on DIS2D)."""
    p = ws / "olf.pcp"
    p.write_text(re.sub(r"^  1 (\d+) (\S+)$", r"  1 1 \1 \2", p.read_text(), flags=re.M))


def exg_extra(ws: Path):
    """neg_exg_extra: an extra '1' after the GWF cellid in every exchange row."""
    p = ws / "olf.gwf.exg"
    p.write_text(re.sub(r"^  (\d+ \d+ \d+ \d+ \d+) (\S+ \S+)$", r"  \1 1 \2", p.read_text(), flags=re.M))


def fixed_steps(ws: Path):
    """neg_fixed_steps: 2-min fixed steps (no ATS)."""
    p = ws / "sim.tdis"
    p.write_text(p.read_text().replace("  ATS6 FILEIN sim.ats\n", ""))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--keep", metavar="DIR", help="keep the workspaces in DIR")
    ap.add_argument("--require-run", action="store_true", help="fail when the executable refuses OLF")
    a = ap.parse_args()
    t = load_template()
    exe = str(Path(a.exe).resolve()) if "/" in a.exe else a.exe
    work = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix="olf_selftest_"))
    work.mkdir(parents=True, exist_ok=True)

    probe = work / "_probe"
    if probe.exists():
        shutil.rmtree(probe)
    t.build(probe, "plane")
    t.run(probe, exe, verbose=False)
    gated = T.develop_gate(probe)
    shutil.rmtree(probe, ignore_errors=True)
    level = "PARSE" if gated else "RUN"
    ver = subprocess.run([exe, "-v"], capture_output=True, text=True).stdout.strip().splitlines()
    print(f"selftest level: {level}  ({exe}: {ver[-1] if ver else '?'})")
    if gated:
        print("  This is a RELEASE MF6 build: it refuses OLF ('OLF is still under development'). Only the input and\n"
              "  the static checks are tested; NOTHING IS SIMULATED. Use the nightly for the RUN level.")
    po = ["--parse-only"] if gated else []

    # (name, mode, build kwargs, post-edit, extra check args or None (= template's), expected FAIL texts or None)
    cases = [
        ("plane", "plane", {}, None, None, None),
        ("plane_disv2d", "plane", {"grid": "disv2d"}, None, None, None),
        ("rising", "rising", {}, None, None, None),
        ("depression", "depression", {}, None, None, None),
        ("coupled", "coupled", {}, None, None, None),
        ("neg_no_timeconv", "plane", {"time_conversion": None}, None, None,
         ["DFW TIME_CONVERSION matches TDIS TIME_UNITS"]),
        ("neg_zdg_seconds", "plane", {"zdg_tc": 1.0}, None, None, ["ZDG rough == DFW n / TIME_CONVERSION"]),
        ("neg_cdb_seconds", "depression", {"zdg_tc": 1.0}, None, None, ["CDB width == face width * TIME_CONVERSION"]),
        ("neg_strt_depth", "plane", {"strt_as_depth": True}, None, None, ["STRT is a stage"]),
        ("neg_cfact_length", "coupled", {"cfact_as_length": True}, None, None, ["exchange CFACT = OLF cell area"]),
        ("neg_pcp_3index", "plane", {}, pcp_3index, None, ["stress rows have cellid + value columns only"]),
        ("neg_exg_extra", "coupled", {}, exg_extra, None, ["exchange rows have"]),
        ("neg_row_layout", "depression", {}, flatten_bottom, None, ["start every grid row on a new line"]),
        ("neg_dfw_typo", "plane", {"dfw_typo": True}, None, None, ["static input parsed by MF6", "OLF ran"]),
    ]
    if gated:
        cases.append(("neg_release_gate", "plane", {}, None, [], ["OLF ran (develop build needed)"]))
    else:
        cases.append(("neg_fixed_steps", "coupled", {"bedleak": 2.0}, fixed_steps, None, ["OLF ran"]))

    bad = 0
    for name, mode, bkw, edit, cargs, xfail in cases:
        t0 = time.time()
        ws = work / name
        if ws.exists():
            shutil.rmtree(ws)
        info = t.build(ws, mode, **bkw)
        if edit:
            edit(ws)
        t.run(ws, exe, verbose=False)
        if cargs is None:
            cargs = po + ([] if gated else info["check"])
        p = subprocess.run([sys.executable, str(CHECK), str(ws), *cargs], capture_output=True, text=True)
        out = p.stdout + p.stderr
        if "Traceback" in out:
            status = "ERROR (check_olf crashed)"
            bad += 1
        elif xfail is None:
            status = "PASS" if p.returncode == 0 else "FAIL"
            bad += status != "PASS"
        else:
            hit = any(l.startswith("[FAIL]") and any(x in l for x in xfail) for l in out.splitlines())
            status = "PASS (expected FAIL caught)" if (p.returncode == 1 and hit) else "FAIL (negative control not caught)"
            bad += not status.startswith("PASS")
        print(f"=== {name:17s} mode={mode:10s} {status}  ({time.time() - t0:.1f} s)  check: {' '.join(cargs)}")
        for l in out.splitlines():
            analytic = any(w in l for w in ("plane:", "rising:", "depression:", "exchange OLF", "total water",
                                             "recomputed"))
            if (xfail is None and (l.startswith(("[FAIL]", "[WARN]")) or (l.startswith("[PASS]") and analytic))) \
               or (xfail is not None and l.startswith("[FAIL]")) or ("Traceback" in out and l.startswith("  File")):
                print("    " + l[:240])
    if not a.keep:
        shutil.rmtree(work, ignore_errors=True)
    n = len(cases)
    print(f"\nselftest ({level} level): {n - bad}/{n} cases OK" + (f"  (workspaces in {work})" if a.keep else ""))
    if gated:
        print("NOT VERIFIED: no OLF simulation ran (release build). Rerun with the nightly for the RUN level.")
    return 1 if bad or (gated and a.require_run) else 0


if __name__ == "__main__":
    sys.exit(main())
