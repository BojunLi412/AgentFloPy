"""XSC08 reference: managed aquifer recharge through an infiltration basin (regional model + refined inset with UZF /
UZE), operation as permitted against the winter-only alternative, 2026-2030.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/XSC08 (provided simulation, basin_operation.csv), writes answer.json.
The provided simulation is copied and its text files are edited:
 1. gwf_site.uzf.ts: METHODS linear (planted setting) -> stepwise, in both runs: the monthly values of the table hold
    for whole months;
 2. operation: the series basin_rate (flow of the table over the whole basin floor, 6000 m2, in m/d) and a second
    series north_rate (the same flow over the northern half, 3000 m2) are written from the table;
 3. southern half out of service from 1 January 2028 (stress period 3), in both runs: a PERIOD 3 block in gwf_site.uzf
    gives the 30 northern UZF cells (rows 11-15 of the site model) the series north_rate and sets the 30 southern
    cells (rows 16-20) to 0.0. UZF period settings persist per cell: cells left out of that block would go on
    infiltrating at basin_rate.
 With the winter-only flow on the northern half the rate (1.296 m/d) exceeds the vertical conductivity of the basin
 floor in the UZF package (1.0 m/d): MF6 rejects the excess (budget term REJ-INF) and the rejected water leaves the
 model.
Keys are read from the GWE temperature file of the regional model, the UZF and UZE budget files and the head and
budget files.
"""
from __future__ import annotations
import csv, json, shutil, subprocess, tempfile, time
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "XSC08"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LS, MONTH, YEARS = 86.4, 365.0 / 12.0, 5
BASIN_AREA = 6000.0
NORTH_AREA = 3000.0                        # rows 11-15 of the site model, in service after 1 January 2028
RETIRE_PERIOD = 3                          # 1 January 2028 = start of stress period 3
T_BG, RHOW, CPW = 11.0, 1000.0, 4184.0
POR, RHOS, CPS = 0.30, 2650.0, 840.0
MW1 = (0, 14, 21)                          # regional model: layer 1, row 15, column 22
BASIN_CENTRE = (0, 12, 14)                 # site model: layer 1, row 13, column 15 (middle of the northern half)
T_MARCH = 4 * 365.0 + 3 * MONTH            # end of March 2030


def read_table():
    rows = list(csv.DictReader(open(INP / "basin_operation.csv")))
    assert [int(r["month"]) for r in rows] == list(range(1, 13))
    return rows


def read_ts(path):
    lines = Path(path).read_text().splitlines()
    i0 = [i for i, l in enumerate(lines) if l.strip().lower().startswith("begin timeseries")][0]
    i1 = [i for i, l in enumerate(lines) if l.strip().lower().startswith("end timeseries")][0]
    data = np.array([[float(v) for v in l.split()] for l in lines[i0 + 1:i1]])
    return lines[:i0 + 1], data, lines[i1:]


def write_ts(path, head, data, tail):
    Path(path).write_text("\n".join(head + ["  " + "  ".join(f"{v:.8f}" for v in row) for row in data] + tail) + "\n")


def build(ws, winter, stepwise=True, ls=LS, steps=12, monthly=True, retire="full", north_area=NORTH_AREA, retire_period=RETIRE_PERIOD):
    """retire: 'full' (reference: period-3 block for all 60 cells), 'north_only' (trap: block lists only the northern
    cells), 'two_series' (verification: no later block, two series that switch in 2028)."""
    ws = Path(ws)
    shutil.copytree(INP / "model", ws, dirs_exist_ok=True)
    tab = read_table()
    # --- 1. time-series method of the basin rate
    txt = (ws / "gwf_site.uzf.ts").read_text()
    assert "METHODS  linear" in txt
    if stepwise:
        (ws / "gwf_site.uzf.ts").write_text(txt.replace("METHODS  linear", "METHODS  stepwise"))
    if steps != 12:
        t = (ws / "mar.tdis").read_text()
        assert t.count("365.00000000  12") == 5
        (ws / "mar.tdis").write_text(t.replace("365.00000000  12", f"365.00000000  {steps}"))
    # --- 2. operation: two series, flow over the whole floor and over the northern half
    col = "winter_only_flow_L_per_s" if winter else "permitted_flow_L_per_s"
    q = np.array([float(r[col]) for r in tab]) * ls                                    # m3/d
    if not monthly:
        q = np.full(12, q.mean())
    head, d, tail = read_ts(ws / "gwf_site.uzf.ts")
    assert d.shape == (12 * YEARS + 1, 2)
    if not winter and ls == LS:
        assert np.allclose(d[:12, 1], q / BASIN_AREA)                                  # the table repeats the model series
    full = np.resize(q / BASIN_AREA, len(d))
    north = np.resize(q / north_area, len(d))
    t_ret = (retire_period - 1) * 365.0
    uzf = (ws / "gwf_site.uzf").read_text()
    cells = [l.split() for l in uzf[uzf.index("BEGIN packagedata"):uzf.index("END packagedata")].splitlines()[1:] if l.strip()]
    rows = {int(c[0]): int(c[2]) for c in cells}                                       # UZF number -> row of the site model
    nn = [n for n, r in rows.items() if 11 <= r <= 15]
    ss = [n for n, r in rows.items() if 16 <= r <= 20]
    assert len(nn) == 30 and len(ss) == 30 and len(rows) == 60
    if retire == "two_series":
        # verification: series that switch on 1 January 2028, assigned in period 1; no later block
        s_north = np.where(d[:, 0] >= t_ret - 1e-6, north, full)
        s_south = np.where(d[:, 0] >= t_ret - 1e-6, 0.0, full)
        head = [h.replace("NAMES  basin_rate", "NAMES  north_series  south_series").replace("METHODS  stepwise", "METHODS  stepwise  stepwise")
                .replace("METHODS  linear", "METHODS  linear  linear") for h in head]
        write_ts(ws / "gwf_site.uzf.ts", head, np.column_stack([d[:, 0], s_north, s_south]), tail)
        for n in nn:
            uzf = uzf.replace(f"\n  {n}  basin_rate  ", f"\n  {n}  north_series  ")
        for n in ss:
            uzf = uzf.replace(f"\n  {n}  basin_rate  ", f"\n  {n}  south_series  ")
        (ws / "gwf_site.uzf").write_text(uzf)
    else:
        head = [h.replace("NAMES  basin_rate", "NAMES  basin_rate  north_rate").replace("METHODS  stepwise", "METHODS  stepwise  stepwise")
                .replace("METHODS  linear", "METHODS  linear  linear") for h in head]
        write_ts(ws / "gwf_site.uzf.ts", head, np.column_stack([d[:, 0], full, north]), tail)
        block = [f"  {n}  north_rate  0.0  0.0  0.0  0.0  0.0  0.0" for n in nn]
        if retire == "full":
            block += [f"  {n}  0.0  0.0  0.0  0.0  0.0  0.0  0.0" for n in ss]
        (ws / "gwf_site.uzf").write_text(uzf.rstrip("\n") + f"\n\nBEGIN period  {retire_period}\n" + "\n".join(block) + f"\nEND period  {retire_period}\n")
    head, d, tail = read_ts(ws / "gwe_site.uze.ts")
    assert np.allclose(d[:12, 1], [float(r["water_temperature_C"]) for r in tab])
    return ws


def run_case(winter, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"xsc08_{'win' if winter else 'per'}_", dir=str(HERE)))
    try:
        build(ws, winter, **kw)
        r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
        if "Normal termination" not in r.stdout:
            raise RuntimeError("MF6 failed: " + r.stdout[-300:].replace("\n", " "))
        rd = lambda f, txt: flopy.utils.HeadFile(ws / f, text=txt)
        tr, tsite, hs = rd("gwe_reg.ucn", "TEMPERATURE"), rd("gwe_site.ucn", "TEMPERATURE"), rd("gwf_site.hds", "HEAD")
        hr = rd("gwf_reg.hds", "HEAD")
        times = np.array(tr.get_times())
        dt = np.diff(np.concatenate([[0.0], times]))
        y5 = times > 4 * 365.0 + 1e-6
        km = int(np.argmin(np.abs(times - T_MARCH)))
        assert abs(times[km] - T_MARCH) < 1e-3
        ub = flopy.utils.CellBudgetFile(ws / "gwf_site.uzf.bud", precision="double")
        eb = flopy.utils.CellBudgetFile(ws / "gwe_site.uze.bud", precision="double")
        cb = flopy.utils.CellBudgetFile(ws / "gwf_reg.cbc", precision="double")
        g = lambda b, txt: np.array([b.get_data(text=txt, totim=t)[0]["q"].sum() for t in times])
        inf, rej = g(ub, "INFILTRATION"), g(ub, "REJ-INF")
        einf, erej = g(eb, "INFILTRATION"), g(eb, "REJ-INF")
        riv = np.array([-cb.get_data(text="RIV", totim=t)[0]["q"].sum() for t in times])
        vol_applied = float((inf * dt)[y5].sum())
        vol_in = float(((inf + rej) * dt)[y5].sum())
        heat_in = float((((einf + erej) - RHOW * CPW * T_BG * (inf + rej)) * dt)[y5].sum() / 3.6e9)       # MWh above 11 C
        heat_applied = float(((einf - RHOW * CPW * T_BG * inf) * dt)[y5].sum() / 3.6e9)
        Tr_end, Ts_end, Hs_end = tr.get_data(totim=times[-1]), tsite.get_data(totim=times[-1]), hs.get_data(totim=times[-1])
        hall = hs.get_alldata()
        res = dict(t_mw1=float(Tr_end[MW1]), vol_in=vol_in, vol_applied=vol_applied, heat_in=heat_in, heat_applied=heat_applied,
                   h_centre_march=float(hs.get_data(totim=times[km])[BASIN_CENTRE]), h_centre_max=float(hall[:, 0, 10:20, 12:18].max()),
                   river_vol_2030=float((riv * dt)[y5].sum()), river_end=float(riv[-1]),
                   t_site_max=float(Ts_end.max()), t_site_min=float(Ts_end.min()),
                   t_reg_max=float(Tr_end[np.abs(Tr_end) < 1e20].max()), t_reg_min=float(Tr_end[np.abs(Tr_end) < 1e20].min()),
                   t_mw1_series=np.array([tr.get_data(totim=t)[MW1] for t in times[11::12]]),
                   uzf_terms=[n.decode().strip() for n in ub.get_unique_record_names()],
                   uze_terms=[n.decode().strip() for n in eb.get_unique_record_names()])
        # heat stored in the inset model above 11 C at the end: solids of the whole cells + water of the saturated part
        bot = np.array([10.0, 0.0]); top = np.array([30.0, 10.0])
        sat = np.clip((Hs_end - bot[:, None, None]) / (top - bot)[:, None, None], 0.0, 1.0)
        vcell = 100.0 * (top - bot)[:, None, None]
        res["stored_site_MWh"] = float((((1 - POR) * RHOS * CPS * vcell + POR * RHOW * CPW * sat * vcell) * (Ts_end - T_BG)).sum() / 3.6e9)
        res["stored_site_satonly_MWh"] = float((((1 - POR) * RHOS * CPS + POR * RHOW * CPW) * sat * vcell * (Ts_end - T_BG)).sum() / 3.6e9)
        res["t_inset_cell_with_mw1_indices"] = float(Ts_end[MW1])
        # the same sum counted from 0 C, end minus start (start: 11 C and the starting heads), to compare with the budget
        H0 = hs.get_data(totim=times[0])
        import flopy as _f
        strt = _f.mf6.MFSimulation.load(sim_ws=str(INP / "model"), verbosity_level=0).get_model("gwf_site").ic.strt.get_data()
        sat0 = np.clip((strt - bot[:, None, None]) / (top - bot)[:, None, None], 0.0, 1.0)
        cap = lambda s_: (1 - POR) * RHOS * CPS * vcell + POR * RHOW * CPW * s_ * vcell
        res["stored_site_from0_gain_MWh"] = float(((cap(sat) * Ts_end).sum() - (cap(sat0) * T_BG).sum()) / 3.6e9)
        lstl = (ws / "gwe_site.lst").read_text().splitlines()
        res["cum_disc_gwe_site"] = abs(float([x for x in lstl if "PERCENT DISCREPANCY" in x][-1].split()[3]))
        es = flopy.utils.CellBudgetFile(ws / "gwe_site.cbc", precision="double")
        sto_cells = np.array([es.get_data(text="STORAGE-CELLBLK", totim=t)[0].sum() for t in times])
        sto_uze = g(eb, "STORAGE")
        res["budget_storage_gain_cells_MWh"] = float(-(sto_cells * dt).sum() / 3.6e9)
        res["budget_storage_gain_uze_MWh"] = float(-(sto_uze * dt).sum() / 3.6e9)
        es.close()
        for nm in ("gwf_reg", "gwf_site", "gwe_reg", "gwe_site"):
            lst = (ws / f"{nm}.lst").read_text().splitlines()
            res[f"disc_{nm}"] = max(abs(float(x.split()[-1])) for x in lst if "PERCENT DISCREPANCY" in x)
        for f in (tr, tsite, hs, hr, ub, eb, cb):
            f.close()
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    a = run_case(False, **{k: v for k, v in kw.items() if k in ("stepwise", "steps", "retire", "retire_period") or (k == "north_area")})
    b = run_case(True, **kw)
    ans = {
        "temp_mw1_permit_C": a["t_mw1"],
        "temp_change_mw1_C": b["t_mw1"] - a["t_mw1"],
        "infiltrated_winter_1000m3": b["vol_in"] / 1000.0,
        "heat_delivered_change_MWh": b["heat_in"] - a["heat_in"],
        "head_change_basin_march_m": b["h_centre_march"] - a["h_centre_march"],
        "river_volume_change_1000m3": (b["river_vol_2030"] - a["river_vol_2030"]) / 1000.0,
        "heat_stored_site_change_MWh": b["stored_site_MWh"] - a["stored_site_MWh"],
    }
    return ans, dict(permit=a, winter=b)


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    for k in ("permit", "winter"):
        print(k, {a: (round(v, 4) if isinstance(v, float) else v) for a, v in extra[k].items() if not isinstance(v, np.ndarray)})
        print("    MW-1 temperature at the end of each year:", np.round(extra[k]["t_mw1_series"], 3))
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 4) for k, v in ans.items()}, indent=1))
