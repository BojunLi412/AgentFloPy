"""HSC02 reference: gravel-pit lake dredged in two stages (TVK + TVS + recharge time-array series) against the
reference case without pit.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/HSC02 (provided model and pit_stages.geojson), writes answer.json. `run(**variant)` is reused by
traps/run_traps.py and verify.py.

What the reference does with the provided model:
 1. STO: the provided file has only STEADY-STATE in period 1 (all periods steady). Both runs are transient from period 2.
 2. pit_stages.geojson: stage 2 is stored as [northing, easting]; it is swapped back. A cell is pit if its centre is
    inside the polygon (38 and 29 cells).
 3. 1 Aug 2028 lies 92 d inside stress period 8: the period is split into 92 d + 92 d with 3 steps each.
 4. TVK: K and K33 = 0.5 m/s (K alone leaves K33 at the old value because the NPF file specifies K33).
 5. TVS: SY = 1.0 in the layer-1 pit cells, storage-change integration on (default), and a TRANSIENT block in the STO
    file in each period in which a stage opens (MF6 6.8.1 ignores TVS data in periods without a STO block).
 6. Recharge TAS: new arrays at the two opening dates with -280 mm/yr on the open-water cells.
"""
from __future__ import annotations
import json, shutil, tempfile, time, warnings
from datetime import date
from pathlib import Path
import numpy as np
import flopy

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "HSC02"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
T0 = date(2024, 11, 1)
YEAR_S = 365.0 * 86400.0
K_WATER, SY_WATER = 0.5, 1.0
NET_LOSS = 280.0 / 1000.0 / YEAR_S          # 280 mm/yr -> m/s (365-day year)
P12 = (0, 19, 30)                           # piezometer P-12: layer 1, row 20, column 31
P7 = (2, 20, 35)                            # piezometer P-7: layer 3, row 21, column 36
NROW, NCOL, D = 40, 50, 50.0


def sec(d):
    return (d - T0).days * 86400.0


def point_in_poly(x, y, poly):
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            inside = not inside
    return inside


def poly_area(poly):
    n = len(poly)
    return 0.5 * abs(sum(poly[i][0] * poly[(i + 1) % n][1] - poly[(i + 1) % n][0] * poly[i][1] for i in range(n)))


def read_stages(xo, yo, fix_swap=True, use_origin=True):
    """(row, col) of the 50 m cells whose centre lies inside each polygon."""
    gj = json.loads((INP / "pit_stages.geojson").read_text())
    out = {}
    for f in gj["features"]:
        ring = [tuple(p) for p in f["geometry"]["coordinates"][0][:-1]]
        if fix_swap and ring[0][0] > 1.0e6:          # easting ~ 6.1e5, northing ~ 5.3e6: this ring is [northing, easting]
            ring = [(b, a) for a, b in ring]
        ox, oy = (xo, yo) if use_origin else (0.0, 0.0)
        cells = [(i, j) for i in range(NROW) for j in range(NCOL)
                 if point_in_poly(ox + (j + 0.5) * D, oy + (NROW - i - 0.5) * D, ring)]
        y, m, d = (int(v) for v in f["properties"]["opened"].split("-"))
        out[f["properties"]["stage"]] = dict(cells=cells, opened=date(y, m, d), area=poly_area(ring))
    return out


def parse_tas(path):
    """time (s) -> flat array, from the provided time-array series file."""
    lines = Path(path).read_text().splitlines()
    out, i = {}, 0
    while i < len(lines):
        s = lines[i].strip().lower()
        if s.startswith("begin time"):
            t = float(s.split()[2])
            i += 1
            assert lines[i].strip().upper().startswith("INTERNAL")
            vals = []
            i += 1
            while not lines[i].strip().lower().startswith("end time"):
                vals += [float(v) for v in lines[i].split()]
                i += 1
            out[t] = np.array(vals)
        i += 1
    return out


def build(ws, pit, model_dir=None, refine=1, transient=True, tvk_k33=True, use_tvs=True, net_loss=NET_LOSS, split=True,
          stage2_at=None, fix_swap=True, use_origin=True, disable_integration=False, nstp_mult=1, sto_blocks_at_tvs=True,
          sy_layer2=False, ss_water=None, alt_wel=None):
    model_dir = Path(model_dir) if model_dir else INP / "model"
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(model_dir), verbosity_level=0, exe_name=MF6)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("kw")
    grid = gwf.modelgrid
    f = refine
    assert grid.nrow == NROW * f and grid.ncol == NCOL * f
    fine = lambda cells: [(i * f + a, j * f + b) for (i, j) in cells for a in range(f) for b in range(f)]
    pd = [list(p) for p in sim.tdis.perioddata.get_data()]
    starts = np.concatenate([[0.0], np.cumsum([p[0] for p in pd])])
    assert abs(starts[-1] - sec(date(2030, 11, 1))) < 1.0 and len(pd) == 12
    stages = read_stages(grid.xoffset, grid.yoffset, fix_swap=fix_swap, use_origin=use_origin)
    s1, s2 = stages["stage 1"], stages["stage 2"]
    if fix_swap and use_origin:
        assert len(s1["cells"]) == 38 and len(s2["cells"]) == 29, (len(s1["cells"]), len(s2["cells"]))
        assert abs(s1["area"] - 92295.0) < 1.0 and abs(s2["area"] - 70992.5) < 1.0     # 9.23 ha and 7.10 ha
        assert not set(s1["cells"]) & set(s2["cells"])
        assert not {(P12[1], P12[2]), (P7[1], P7[2]), (15, 35), (25, 35)} & set(s1["cells"] + s2["cells"])
    t1, t2 = sec(s1["opened"]), sec(s2["opened"])
    assert s1["opened"] == date(2026, 5, 1) and s2["opened"] == date(2028, 8, 1)
    if stage2_at is not None:
        t2 = stage2_at
    # --- time discretisation: the opening dates must be starts of stress periods
    nstp0 = int(pd[0][1]) * nstp_mult
    pd = [[p[0], nstp0, 1.0] for p in pd]
    if pit and split:
        for tt in (t1, t2):
            if np.min(np.abs(starts - tt)) > 1.0:
                k = int(np.searchsorted(starts, tt) - 1)
                a, b = tt - starts[k], starts[k + 1] - tt
                assert abs(a - 92 * 86400.0) < 1.0 and abs(b - 92 * 86400.0) < 1.0 and k == 7
                pd[k:k + 1] = [[a, nstp0 // 2, 1.0], [b, nstp0 // 2, 1.0]]
                starts = np.concatenate([[0.0], np.cumsum([p[0] for p in pd])])
    k1, k2 = int(np.argmin(np.abs(starts - t1))), int(np.argmin(np.abs(starts - t2)))
    wel_alt = {}
    if pit and alt_wel is not None:
        # alternative formulation (verify.py): no storage-change integration; the water that fills the new storage is
        # removed by wells during the first time step after each opening. That step becomes its own stress period.
        for kk in sorted((k1, k2), reverse=True):
            L, n = pd[kk][0], pd[kk][1]
            pd[kk:kk + 1] = [[L / n, 1, 1.0], [L - L / n, n - 1, 1.0]]
        starts = np.concatenate([[0.0], np.cumsum([p[0] for p in pd])])
        k1, k2 = int(np.argmin(np.abs(starts - t1))), int(np.argmin(np.abs(starts - t2)))
        base = [[(2, r * f + a, 35 * f + b), -0.025 / f**2] for r in (15, 25) for a in range(f) for b in range(f)]
        for kk, cells, key in ((k1, s1["cells"], "s1"), (k2, s2["cells"], "s2")):
            dt = pd[kk][0]
            extra = [[(0, i, j), -(SY_WATER - 0.20) * alt_wel[key][(i, j)] * (D / f) ** 2 / dt] for (i, j) in fine(cells)]
            wel_alt[kk] = base + extra
            wel_alt[kk + 1] = base
    sim.tdis.nper = len(pd)
    sim.tdis.perioddata = [tuple(p) for p in pd]
    # --- storage: transient after a steady first period (the provided file makes every period steady).
    # MF6 6.8.1 reads TVS period data only in stress periods that have a PERIOD block in the STO file itself
    # (evidence/ev_tvs.py), so TRANSIENT is repeated in the periods in which a stage opens.
    tr = {1: True}
    if pit and sto_blocks_at_tvs:
        tr.update({k1: True, k2: True})
    gwf.remove_package("sto")
    sto = flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=1.0e-5, sy=[0.20, 0.05, 0.15], steady_state={0: True},
                                  transient=(tr if transient else None))
    if pit:
        c1, c2 = fine(s1["cells"]), fine(s2["cells"])
        # TVK: open water has K = 0.5 m/s in all three directions. Layer 1 at the opening of each stage, layer 2 (silt)
        # under the whole pit from the opening of stage 2.
        tvk = {k1: [], k2: []}
        for kk, lay, cells in ((k1, 0, c1), (k2, 0, c2), (k2, 1, c1 + c2)):
            for (i, j) in cells:
                tvk[kk].append([(lay, i, j), "K", K_WATER])
                if tvk_k33:
                    tvk[kk].append([(lay, i, j), "K33", K_WATER])
        tvk = {k: v for k, v in tvk.items() if v}
        if tvk:
            gwf.npf.tvk.initialize(filename="kw.npf.tvk", perioddata=tvk)
        if use_tvs:
            tvs = {k1: [], k2: []}
            for kk, cells in ((k1, c1), (k2, c2)):
                for (i, j) in cells:
                    tvs[kk].append([(0, i, j), "SY", SY_WATER])
                    if ss_water is not None:
                        tvs[kk].append([(0, i, j), "SS", ss_water])
            if sy_layer2:
                tvs[k2] += [[(1, i, j), "SY", SY_WATER] for (i, j) in c1 + c2]
            tvs = {k: v for k, v in tvs.items() if v}
            if tvs:
                sto.tvs.initialize(filename="kw.sto.tvs", perioddata=tvs,
                                   disable_storage_change_integration=(disable_integration or alt_wel is not None))
        if wel_alt:
            gwf.remove_package("wells")
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: base, **wel_alt}, pname="wells")
        # recharge: over open water the model recharge is replaced by the net loss, from the opening date of the stage
        old = parse_tas(model_dir / "kw.rch.tas")
        keys_old = sorted(old)
        new = {}
        for tt in sorted(set(old) | {t1, t2}):
            src = max(k for k in keys_old if k <= tt + 1.0)          # stepwise: the array in force at tt
            a = old[src].reshape(NROW * f, NCOL * f).copy()
            if tt >= t1 - 1.0:
                for (i, j) in c1:
                    a[i, j] = -net_loss
            if tt >= t2 - 1.0:
                for (i, j) in c2:
                    a[i, j] = -net_loss
            new[float(tt)] = a
        gwf.remove_package("rch")
        rch = flopy.mf6.ModflowGwfrcha(gwf, recharge="TIMEARRAYSERIES rch_seasonal", pname="rch")
        rch.tas.initialize(filename="kw.rch.tas", tas_array=new, time_series_namerecord="rch_seasonal",
                           interpolation_methodrecord="stepwise")
    return sim, dict(starts=starts, stages=stages, k1=k1, k2=k2, fine=fine)


def run_case(pit, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"hsc02_{'pit' if pit else 'ref'}_", dir=str(HERE)))
    f = kw.get("refine", 1)
    try:
        sim, info = build(ws, pit, **kw)
        sim.write_simulation(silent=True)
        ok, buf = sim.run_simulation(silent=True)
        if not ok:
            raise RuntimeError("MF6 failed")
        hf = flopy.utils.HeadFile(ws / "kw.hds")
        times = np.array(hf.get_times())
        cb = flopy.utils.CellBudgetFile(ws / "kw.cbc", precision="double")

        def head(cell, t):                               # mean of the f x f cells that make up the 50 m cell
            k = int(np.argmin(np.abs(times - t)))
            assert abs(times[k] - t) < 1.0, (times[k], t)
            h = hf.get_data(totim=times[k])
            lay, i, j = cell
            return float(h[lay, i * f:(i + 1) * f, j * f:(j + 1) * f].mean())
        t_end = sec(date(2030, 11, 1))
        dt = np.diff(np.concatenate([[0.0], times]))
        rivvol = chdvol = rchvol = 0.0
        for k, tt in enumerate(times):
            if k == 0:
                continue                                 # steady first period: identical in both runs
            rivvol += -float(cb.get_data(text="RIV", totim=tt)[0]["q"].sum()) * dt[k]
            chdvol += float(cb.get_data(text="CHD", totim=tt)[0]["q"].sum()) * dt[k]
            rchvol += float(cb.get_data(text="RCHA", totim=tt)[0]["q"].sum()) * dt[k]
        riv = cb.get_data(text="RIV", totim=times[-1])[0]
        hall = hf.get_alldata()
        lst = (ws / "kw.lst").read_text()
        disc = [abs(float(x.split()[-1])) for x in lst.splitlines() if "PERCENT DISCREPANCY" in x]
        res = dict(p12_end=head(P12, t_end), p7_end=head(P7, t_end), river_gain_Ls=-float(riv["q"].sum()) * 1000.0,
                   river_vol=rivvol, chd_vol=chdvol, rch_vol=rchvol, hmin_l1=float(hall[:, 0].min()), hmax=float(hall.max()),
                   maxdisc=max(disc), nper=len(info["starts"]) - 1, h_end=hf.get_data(totim=times[-1]).copy())
        if pit:
            # heads just before each opening (for the alternative formulation) and the lake level at the end
            res["h_before"] = {}
            for key, kk in (("s1", info["k1"]), ("s2", info["k2"])):
                tb = info["starts"][kk]
                kb = int(np.argmin(np.abs(times - tb)))
                assert abs(times[kb] - tb) < 1.0
                res["h_before"][key] = hf.get_data(totim=times[kb])[0].copy()
            cells1 = info["stages"]["stage 1"]["cells"]
            res["lake_end"] = head((0, *cells1[0]), t_end) if cells1 else float("nan")
            res["pit_cells"] = (info["fine"](info["stages"]["stage 1"]["cells"]), info["fine"](info["stages"]["stage 2"]["cells"]))
        hf.close(); cb.close()
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    ref_kw = {k: v for k, v in kw.items() if k in ("transient", "nstp_mult", "refine", "model_dir")}
    r = run_case(False, **ref_kw)
    p = run_case(True, **kw)
    ans = {
        "head_p12_ref_m": r["p12_end"],
        "river_volume_change_1000m3": (p["river_vol"] - r["river_vol"]) / 1000.0,
        "drawdown_p7_end_m": r["p7_end"] - p["p7_end"],
        "river_gain_change_Ls": p["river_gain_Ls"] - r["river_gain_Ls"],
    }
    return ans, dict(ref=r, pit=p)


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    for k in ("ref", "pit"):
        print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in extra[k].items() if isinstance(b, (int, float))})
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 4) for k, v in ans.items()}, indent=1))
