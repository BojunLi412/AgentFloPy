"""Read CSUB (compaction / land subsidence) output. Tested on MF6 6.8.1 / flopy 3.11.0.

The readers are merged into skills_v2/tools/mf6_read.py and re-exported here (same names and behaviour).
Tests: `python tools_csub.py --test --exe .bin/mf6` builds the four template modes and compares every
function with an independent reading (raw flopy HeadFile / CellBudgetFile / OBS csv and hand sums).

Index: function -> returns -> sign convention
  csub_compaction(ws_or_file, kind="total", time, cell) -> compaction (m) per cell, cumulative since the
                     start; kind = total | interbed | coarse | inelastic | elastic | zdisplacement.
                     + = compaction (cell got thinner). cell = 0-based (layer, row, col) -> one value
  land_subsidence(ws_or_file, x=None, y=None, time)  -> z-displacement of LAYER 1 (= column sum of
                     compaction) at (x, y) (bilinear, y from the south edge) or, without x/y, its maximum
                     over the grid. + = land surface went DOWN
  interbed_compaction(ws_or_csv, icsub, time, obstype="interbed-compaction")
                  -> compaction of ONE interbed system (icsub 1-based, as MF6 numbers it = flopy icsubno + 1)
                     from the CSUB OBS csv (per-interbed values exist only there)
  csub_storage(ws_or_cbc, time | t0, t1) -> dict: cg_elastic, ib_elastic, ib_inelastic, skeletal (their sum,
                     = compacted volume), water_compressibility; rates (m3/d) or volumes (m3) over [t0, t1].
                     + = water RELEASED from storage to the aquifer
  terzaghi_u(tv)  -> average degree of consolidation, doubly drained layer, step load
  terzaghi_compaction(t, kv, ssv, b, rnb, dh) -> rnb*b*ssv*dh*U(kv/ssv*t/(b/2)^2): delay-bed compaction
                     (b = ONE bed thickness, rnb = number of beds, t from the head step)

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/csub-builder"); from tools_csub import *
    s   = land_subsidence("ws", x=5000, y=5000, time=1827)       # m, + = down
    t,s = land_subsidence("ws", x=5000, y=5000, time="all")
    cmp = csub_compaction("ws", kind="inelastic")                # (nlay, nrow, ncol), last saved time
    c1  = interbed_compaction("ws", icsub=1, time="all")         # needs an interbed-compaction obs
    v   = csub_storage("ws", t0=0, t1=3654)["skeletal"]          # m3 released by compaction
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import mf6_read as R  # noqa: E402

__all__ = ["csub_compaction", "land_subsidence", "interbed_compaction", "csub_storage", "terzaghi_u",
           "terzaghi_compaction"]

from mf6_read import (csub_compaction, csub_storage, interbed_compaction, land_subsidence,  # noqa: E402,F401
                      terzaghi_compaction, terzaghi_u)


# ============================================================================ tests
def _test(exe: str, keep: str | None) -> int:
    import importlib.util
    import shutil
    import tempfile

    import flopy

    spec = importlib.util.spec_from_file_location("csub_template", HERE / "reference" / "csub_template.py")
    T = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(T)
    root = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="tools_csub_"))
    root.mkdir(parents=True, exist_ok=True)
    res = []

    def chk(name, ok, det=""):
        res.append(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({det})" if det else ""), flush=True)

    def close(name, got, want, rtol=1e-9, atol=1e-12):
        got, want = np.asarray(got, float), np.asarray(want, float)
        ok = got.shape == want.shape and np.allclose(got, want, rtol=rtol, atol=atol)
        chk(name, ok, f"got {np.array2string(got.ravel()[:3], precision=6)} want "
                      f"{np.array2string(want.ravel()[:3], precision=6)}")

    close("terzaghi_u(0.197) = 0.5", terzaghi_u(0.197), 0.5, rtol=2e-3)
    close("terzaghi_u(0.848) = 0.9", terzaghi_u(0.848), 0.9, rtol=2e-3)
    for mode in ("coarse", "nodelay", "delay", "subsidence"):
        ws = root / mode
        if ws.exists():
            shutil.rmtree(ws)
        sim = T.build(ws, exe, mode)
        sim.write_simulation(silent=True)
        ok, buf = sim.run_simulation(silent=True)
        chk(f"{mode}: run", ok)
        if not ok:
            continue
        raw = {k: flopy.utils.HeadFile(str(ws / f"gwf.csub.{e}"), text=t, precision="double").get_alldata()
               for k, e, t in [("total", "cmp", "CSUB-COMPACTION"), ("interbed", "cmpi", "CSUB-INTERBED"),
                               ("coarse", "cmpc", "CSUB-COARSE"), ("zd", "zdis", "CSUB-ZDISPLACE"),
                               ("inelastic", "cmpv", "CSUB-INELASTIC")]}
        times = np.array(flopy.utils.HeadFile(str(ws / "gwf.csub.cmp"), text="CSUB-COMPACTION",
                                              precision="double").get_times())
        mg = sim.get_model("gwf").modelgrid
        nl, nr, nc = mg.shape
        c = (0, 0, 1) if mode == "delay" else (nl - 1, nr // 2, nc // 2)
        close(f"{mode}: csub_compaction total (last) = raw file", csub_compaction(ws), raw["total"][-1])
        close(f"{mode}: csub_compaction inelastic at a cell, t=all", csub_compaction(ws, "inelastic", "all", c)[1],
              raw["inelastic"][(slice(None),) + c])
        close(f"{mode}: interbed + coarse = total", csub_compaction(ws, "interbed") + csub_compaction(ws, "coarse"),
              csub_compaction(ws), atol=1e-12)
        mid = times[len(times) // 2]
        close(f"{mode}: csub_compaction(time=nearest) ", csub_compaction(ws, time=mid * 1.0001),
              raw["total"][len(times) // 2])
        # land subsidence at a cell centre = zdisplacement layer 1 = column sum
        i, j = c[1], c[2]
        xc, yc = float(mg.xcellcenters[i, j]), float(mg.ycellcenters[i, j])
        if mode != "delay":
            close(f"{mode}: land_subsidence(x, y) at the well cell = zdis[0] = column sum",
                  land_subsidence(ws, xc, yc), raw["total"][-1][:, i, j].sum(), rtol=1e-9, atol=1e-12)
            t_, s_ = land_subsidence(ws, xc, yc, time="all")
            close(f"{mode}: land_subsidence series", s_, raw["zd"][:, 0, i, j], rtol=1e-7, atol=1e-12)
            # halfway between two cell centres: mean of the two (bilinear along a row)
            xm = 0.5 * (float(mg.xcellcenters[i, j]) + float(mg.xcellcenters[i, j + 1]))
            close(f"{mode}: land_subsidence between centres = mean", land_subsidence(ws, xm, yc),
                  0.5 * (raw["zd"][-1, 0, i, j] + raw["zd"][-1, 0, i, j + 1]))
        close(f"{mode}: land_subsidence max over grid", land_subsidence(ws),
              raw["zd"][-1, 0].ravel()[np.argmax(np.abs(raw["zd"][-1, 0]))])
        # storage volume = compacted volume
        area = np.outer(mg.delc, mg.delr)
        st = csub_storage(ws, t0=0.0, t1=float(times[-1]))
        close(f"{mode}: csub_storage skeletal volume = sum(area x compaction)", st["skeletal"],
              float((raw["total"][-1] * area[None]).sum()), rtol=1e-8)
        cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
        d = cbc.get_data(text="CSUB-CGELASTIC")[-1]
        close(f"{mode}: csub_storage rate (last) cg_elastic = raw cbc", csub_storage(ws)["cg_elastic"],
              float(np.sum(d["q"] if getattr(d, "dtype", None) is not None and d.dtype.names else d)))
        # interbed obs
        if mode == "delay":
            t, v = interbed_compaction(ws, 1, time="all")
            obs = R.read_obs(ws / "gwf.csub.obs.csv")
            close("delay: interbed_compaction(1) = obs DB1", v, obs["DB1"])
            m = t > 1.0
            ana = terzaghi_compaction(t[m] - 1.0, T.D_KV, T.D_SSV, T.D_THICK, T.D_RNB, T.D_DH)
            ult = T.D_RNB * T.D_THICK * T.D_SSV * T.D_DH
            rm = float(np.sqrt(np.mean((v[m] - ana) ** 2))) / ult
            chk("delay: interbed_compaction vs terzaghi_compaction", rm < 0.02, f"RMSE(U)={rm:.4f}")
            close("delay: interbed_compaction = interbed file (only bed in its cell)", v, raw["interbed"][:, 0, 0, 1])
        if mode == "subsidence":
            obs = R.read_obs(ws / "gwf.csub.obs.csv")
            # IB_L3 is obs id n+1 (flopy 0-based icsubno n): check against the raw OBS input line
            ids = {l.split()[0].upper(): int(l.split()[2]) for l in R._read_lines(ws / "gwf.csub.obs")
                   if len(l.split()) == 3 and l.split()[1] == "interbed-compaction"}
            close("subsidence: interbed_compaction(IB_L3 id) = obs column",
                  interbed_compaction(ws, ids["IB_L3"], "all")[1], obs["IB_L3"])
            try:
                interbed_compaction(ws, 2)
                chk("subsidence: missing obs raises KeyError with advice", False)
            except KeyError as e:
                chk("subsidence: missing obs raises KeyError with advice", "0-based" in str(e), str(e)[:90])
    # error message when the file is not saved
    ws = root / "nofile"
    if ws.exists():
        shutil.rmtree(ws)
    sim = T.build(ws, exe, "coarse")
    sim.get_model("gwf").get_package("csub").zdisplacement_filerecord = None
    sim.write_simulation(silent=True)
    sim.run_simulation(silent=True)
    try:
        csub_compaction(ws, "zdisplacement")
        chk("missing zdisplacement file -> FileNotFoundError", False)
    except FileNotFoundError as e:
        chk("missing zdisplacement file -> FileNotFoundError with advice", "zdisplacement_filerecord" in str(e))
    raw = flopy.utils.HeadFile(str(ws / "gwf.csub.cmp"), text="CSUB-COMPACTION", precision="double").get_alldata()
    close("no zdisplacement: land_subsidence falls back to the column sum", land_subsidence(ws),
          raw[-1].sum(axis=0).ravel()[np.argmax(np.abs(raw[-1].sum(axis=0)))])
    if not keep:
        shutil.rmtree(root, ignore_errors=True)
    n_bad = res.count(False)
    print(f"tools_csub tests: {len(res)} checks, {n_bad} failed")
    return 1 if n_bad else 0


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--exe", default=str(HERE.parents[1] / ".bin" / "mf6"))
    ap.add_argument("--keep", default=None)
    a = ap.parse_args()
    if a.test:
        sys.exit(_test(a.exe, a.keep))
    print(__doc__)
