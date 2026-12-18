"""Re-run every audit_defaults evidence experiment and rewrite results.json (about 1-2 min on one core).

    python skills_v2/tools/audit_evidence/run_all.py [--exe .bin/mf6] [--work DIR]

Each exp_*.py builds minimal MF6 6.8.1 models that differ in one setting; audit_defaults.py cites the numbers.
"""
from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _common import DEFAULT_EXE, DEFAULT_WORK  # noqa: E402

EXPERIMENTS = ["exp_dsp_ath2", "exp_sto", "exp_ssm", "exp_prt_iflowface", "exp_lak_sfr_units", "exp_mst_ist",
               "exp_buy_vsc", "exp_csub", "exp_oc"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", default=str(DEFAULT_WORK))
    a = ap.parse_args()
    for name in EXPERIMENTS:
        print(f"===== {name}", flush=True)
        importlib.import_module(name).main(["--exe", a.exe, "--work", a.work])
    print(f"results: {HERE / 'results.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
