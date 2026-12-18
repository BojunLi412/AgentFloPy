"""Readers for GWE advanced-package output (SFE, LKE, MWE, UZE), merged into skills_v2/tools/mf6_read.py
(this module re-exports them). Tested on MF6 6.8.1 / flopy 3.11.0 by scripts/selftest.py (which calls run_tests()).

  feature_temperature(ws_or_file, feature=1, time=None, package=None, model=None)
      -> temperature of reach / lake / well / UZF cell `feature` (1-based) from the package's
         TEMPERATURE FILEOUT file. NOT in gwe.ucn (P5), except UZE, which equals its host cell.
  feature_energy(ws_or_file, term, feature=None, time=None, package=None, model=None)
      -> energy rate (E/T, J/d with DAYS) of one term of the feature budget file (BUDGET FILEOUT),
         summed over all features or for one; + = INTO the feature (MF6 sign in that file).
         Terms: GWF, STORAGE, FLOW-JA-FACE, EXT-INFLOW, RAINFALL, EVAPORATION, RUNOFF, WITHDRAWAL,
         EXT-OUTFLOW, STRMBD-COND / LAKEBED-COND / WELLBORE-COND, RATE, INFILTRATION, FROM-MVR, TO-MVR.

package: the GWE package name (SFE-1) or the flow package it is tied to (SFR-1); default = the only
advanced GWE package. time: None = last saved record, a number = nearest saved time, "all" = (times, values).
The MWE pumped temperature is also available as mf6_read.pumped_concentration(ws, "MAW-1").
"""
from __future__ import annotations

import sys
from pathlib import Path

import flopy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from mf6_read import feature_energy, feature_temperature  # noqa: E402,F401

FEATURE_TYPES = ("SFE6", "LKE6", "MWE6", "UZE6")


# ------------------------------------------------------------------------------------------ tests
def run_tests(root) -> list[tuple[str, bool, str]]:
    """Tests on the template workspaces root/{sfe,lke,mwe,uze} built by selftest.py."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
    from mf6_read import pumped_concentration                     # noqa: E402
    root = Path(root)
    out = []

    def t(name, fn):
        try:
            ok, info = fn()
        except Exception as e:                                     # noqa: BLE001
            ok, info = False, repr(e)
        out.append((name, ok, info))

    def sfe():
        ws = root / "sfe"
        ref = flopy.utils.HeadFile(str(ws / "gwe.sfe.bin"), text="TEMPERATURE").get_alldata()[-1].ravel()
        a = feature_temperature(ws, 5)
        b = feature_temperature(ws, 5, package="SFR-1")           # flow package name works too
        tt, v = feature_temperature(ws, 1, time="all")
        cell = flopy.utils.HeadFile(str(ws / "gwe.ucn"), text="TEMPERATURE").get_data()[0, 4, 10]
        ok = a == b == float(ref[4]) and len(tt) == len(v) == 40 and abs(cell - a) > 5.0
        return ok, f"outlet {a:.4f} C (gwe.ucn cell under it {cell:.4f} C: not the stream)"

    def lke():
        ws = root / "lke"
        e = feature_energy(ws, "EXT-INFLOW", 1)
        want = 5000.0 * 1000.0 * 4184.0 * 25.0
        tl = feature_temperature(ws, 1, time=90.0)
        return abs(e - want) <= 1e-6 * want and 19.0 < tl < 20.0, f"EXT-INFLOW {e:.6g} vs rho c Q T {want:.6g} J/d; T(90 d) {tl:.4f}"

    def mwe():
        ws = root / "mwe"
        a = feature_temperature(ws)
        b = pumped_concentration(ws, "MAW-1")
        return abs(a - b) <= 1e-9, f"MWE {a:.6f} vs mf6_read.pumped_concentration {b:.6f} C"

    def uze():
        ws = root / "uze"
        cell = flopy.utils.HeadFile(str(ws / "gwe.ucn"), text="TEMPERATURE").get_data().ravel()
        d = max(abs(feature_temperature(ws, k) - cell[k - 1]) for k in range(1, 11))
        return d <= 1e-6, f"max |UZE T - host cell T| = {d:.2e} C (UZE temperature IS the gwe.ucn value)"

    def bad():
        try:
            feature_temperature(root / "sfe", package="LAK-1")
            return False, "no error for a wrong package"
        except KeyError as e:
            return True, f"KeyError: {e}"

    for name, fn in (("reader sfe", sfe), ("reader lke", lke), ("reader mwe", mwe), ("reader uze", uze),
                     ("reader wrong package", bad)):
        t(name, fn)
    return out


if __name__ == "__main__":
    import sys
    for n, ok, info in run_tests(sys.argv[1]):
        print(f"[{'PASS' if ok else 'FAIL'}] {n}  {info}")
