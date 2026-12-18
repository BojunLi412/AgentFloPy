"""XSC07 reference: Mill Brook and Ried Lake, present against planned operation of the plant (2026-2029).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/XSC07 (provided model, plant_operation.csv), writes answer.json.
The provided model is copied and its text files are edited:
 1. gwe.lke: the period block that holds the lake at its observed temperature (STATUS CONSTANT, planted setting) and
    the TS6 line are removed - the lake temperature is simulated in both runs;
 2. plant_operation.csv: the flow columns are headed m3/s but hold L/s (planted data problem); they are read as L/s;
 3. planned operation: the plant flow replaces the series plant_q in gwf.sfr.ts (outfall on reach 8) AND in gwf.lak.ts
    (intake = lake withdrawal), the discharge temperature replaces plant_t in gwe.sfe.ts;
 4. second outfall from 1 January 2028 (stress period 3): "1 inflow 1728.0" in gwf.lak and "1 ext-inflow 30.0" in
    gwe.lke (without the second line the water would enter at 0 C).
Keys are read from the LAK stage file, the LKE temperature and budget files, the SFR budget file and the GWE
temperature file.
"""
from __future__ import annotations
import csv, json, shutil, subprocess, tempfile, time
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "XSC07"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LS = 86.4                                  # 1 L/s in m3/d
MONTH = 365.0 / 12.0
YEARS = 4
WELL = (0, 10, 33)                         # supply well: layer 1, row 11, column 34
OUTFALL2_Q_LS, OUTFALL2_T = 20.0, 30.0
T_AUG = 3 * 365.0 + 8 * MONTH              # end of August 2029


def read_table():
    rows = list(csv.DictReader(open(INP / "plant_operation.csv")))
    assert [int(r["month"]) for r in rows] == list(range(1, 13))
    return rows


def read_ts(path):
    lines = Path(path).read_text().splitlines()
    i0 = [i for i, l in enumerate(lines) if l.strip().lower().startswith("begin timeseries")][0]
    i1 = [i for i, l in enumerate(lines) if l.strip().lower().startswith("end timeseries")][0]
    data = np.array([[float(v) for v in l.split()] for l in lines[i0 + 1:i1]])
    return lines[:i0 + 1], data, lines[i1:]


def write_ts(path, head, data, tail):
    body = ["  " + "  ".join(f"{v:.8f}" for v in row) for row in data]
    Path(path).write_text("\n".join(head + body + tail) + "\n")


def build(ws, planned, lake_active=True, flow_unit=LS, outfall2_temp=True, update_withdrawal=True, monthly=True, steps=12,
          outfall2=True, outfall2_period=3, outfall2_via_brook=False, check_present=True):
    ws = Path(ws)
    shutil.copytree(INP / "model", ws, dirs_exist_ok=True)
    tab = read_table()
    # --- 1. free lake temperature
    if lake_active:
        txt = (ws / "gwe.lke").read_text()
        a = txt.index("BEGIN period  1")
        b = txt.index("END period  1") + len("END period  1")
        assert "status  constant" in txt[a:b]
        txt = txt[:a] + txt[b:]
        txt = txt.replace("  TS6  FILEIN  gwe.lke.ts\n", "")
        (ws / "gwe.lke").write_text(txt)
    if steps != 12:
        t = (ws / "ried.tdis").read_text().replace("365.00000000  12", f"365.00000000  {steps}")
        assert f"  {steps}  " in t or f"  {steps}\n" in t or str(steps) in t
        (ws / "ried.tdis").write_text(t)
    # --- 2./3. plant flow and temperature
    col = "planned" if planned else "present"
    q = np.array([float(r[f"{col}_flow_m3_per_s"]) for r in tab]) * flow_unit           # values are L/s -> m3/d
    tq = np.array([float(r[f"{col}_discharge_temp_C"]) for r in tab])
    if not monthly:
        tq = np.full(12, float((q * tq).sum() / q.sum()))
        q = np.full(12, q.mean())
    head, d, tail = read_ts(ws / "gwf.sfr.ts")
    assert d.shape == (12 * YEARS + 1, 3)
    if not planned and check_present:                 # the table repeats what the model holds for the present operation
        assert np.allclose(d[:12, 2], q), "present plant flow of the table differs from the model"
    d[:, 2] = np.resize(q, len(d))
    write_ts(ws / "gwf.sfr.ts", head, d, tail)
    if update_withdrawal:
        head, d, tail = read_ts(ws / "gwf.lak.ts")
        d[:, 1] = np.resize(q, len(d))
        write_ts(ws / "gwf.lak.ts", head, d, tail)
    head, d, tail = read_ts(ws / "gwe.sfe.ts")
    if not planned:
        assert np.allclose(d[:12, 2], tq)
    d[:, 2] = np.resize(tq, len(d))
    write_ts(ws / "gwe.sfe.ts", head, d, tail)
    # --- 4. second outfall straight into the lake
    if planned and outfall2 and outfall2_via_brook:
        # verification only: the second outfall enters the last brook reach (reach 19) and reaches the lake through the mover
        with open(ws / "gwf.sfr", "a") as f:
            f.write(f"\nBEGIN period  {outfall2_period}\n  19  inflow  {OUTFALL2_Q_LS * LS:.4f}\nEND period  {outfall2_period}\n")
        with open(ws / "gwe.sfe", "a") as f:
            f.write(f"\nBEGIN period  {outfall2_period}\n  19  inflow  {OUTFALL2_T:.4f}\nEND period  {outfall2_period}\n")
    elif planned and outfall2:
        with open(ws / "gwf.lak", "a") as f:
            f.write(f"\nBEGIN period  {outfall2_period}\n  1  inflow  {OUTFALL2_Q_LS * LS:.4f}\nEND period  {outfall2_period}\n")
        if outfall2_temp:
            with open(ws / "gwe.lke", "a") as f:
                f.write(f"\nBEGIN period  {outfall2_period}\n  1  ext-inflow  {OUTFALL2_T:.4f}\nEND period  {outfall2_period}\n")
    return ws


def run_case(planned, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"xsc07_{'plan' if planned else 'now'}_", dir=str(HERE)))
    try:
        build(ws, planned, **kw)
        r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
        if "Normal termination" not in r.stdout:
            raise RuntimeError("MF6 failed: " + r.stdout[-300:].replace("\n", " "))
        rd = lambda f, txt: flopy.utils.HeadFile(ws / f, text=txt)
        sf, lf, tf = rd("gwf.lak.stg", "STAGE"), rd("gwe.lke.ucn", "TEMPERATURE"), rd("gwe.ucn", "TEMPERATURE")
        times = np.array(lf.get_times())
        ka = int(np.argmin(np.abs(times - T_AUG)))
        assert abs(times[ka] - T_AUG) < 1e-3
        stage = sf.get_alldata()[:, 0, 0, 0]
        tlake = lf.get_alldata()[:, 0, 0, 0]
        tg = tf.get_data(totim=times[-1])
        tcell_aug = tf.get_data(totim=times[ka])
        lb = flopy.utils.CellBudgetFile(ws / "gwe.lke.bud", precision="double")
        sb = flopy.utils.CellBudgetFile(ws / "gwf.sfr.bud", precision="double")
        dt = np.diff(np.concatenate([[0.0], times]))
        last_year = times > 3 * 365.0 + 1e-6
        names = [n.decode().strip() for n in lb.get_unique_record_names()]
        adv = np.array([lb.get_data(text="GWF", totim=t)[0]["q"].sum() for t in times])
        cond = np.array([lb.get_data(text="LAKEBED-COND", totim=t)[0]["q"].sum() for t in times])
        e_adv = float(-(adv * dt)[last_year].sum() / 1e9)          # GJ leaving the lake to the aquifer with seepage
        e_cond = float(-(cond * dt)[last_year].sum() / 1e9)        # GJ by conduction through the lake bed
        out_q = float(-sb.get_data(text="EXT-OUTFLOW", totim=times[ka])[0]["q"][-1] / LS)
        hf = rd("gwf.hds", "HEAD"); h = hf.get_data(totim=times[ka]); hf.close()
        res = dict(tlake_aug=float(tlake[ka]), stage_aug=float(stage[ka]), twell_end=float(tg[WELL]), e_adv=e_adv, e_cond=e_cond,
                   outflow_aug_Ls=out_q, tlake=tlake, stage=stage, tcell_under_lake_aug=float(tcell_aug[0, 9, 23]),
                   head_under_lake_aug=float(h[0, 9, 23]), tmax=float(tg.max()), tmin=float(tg.min()), lke_terms=names,
                   tlake_min=float(tlake.min()), tlake_max=float(tlake.max()),
                   lke_budget_2029_GJ={n: float((np.array([lb.get_data(text=n, totim=t)[0]["q"].sum() for t in times]) * dt)[last_year].sum() / 1e9)
                                       for n in names},
                   stage_start_2029=float(stage[35]), tlake_start_2029=float(tlake[35]), stage_end=float(stage[-1]), tlake_end=float(tlake[-1]))
        for nm in ("gwf", "gwe"):
            lst = (ws / f"{nm}.lst").read_text().splitlines()
            res[f"disc_{nm}"] = max(abs(float(x.split()[-1])) for x in lst if "PERCENT DISCREPANCY" in x)
        for f in (sf, lf, tf, lb, sb):
            f.close()
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    a = run_case(False, **{k: v for k, v in kw.items() if k in ("lake_active", "steps", "check_present")})
    b = run_case(True, **kw)
    ans = {
        "lake_temp_present_C": a["tlake_aug"],
        "lake_temp_rise_C": b["tlake_aug"] - a["tlake_aug"],
        "lake_stage_rise_m": b["stage_aug"] - a["stage_aug"],
        "outlet_flow_change_Ls": b["outflow_aug_Ls"] - a["outflow_aug_Ls"],
        "well_temp_rise_C": b["twell_end"] - a["twell_end"],
        "lake_heat_to_aquifer_change_GJ": (b["e_adv"] + b["e_cond"]) - (a["e_adv"] + a["e_cond"]),
    }
    return ans, dict(present=a, planned=b)


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    for k in ("present", "planned"):
        print(k, {a: (round(v, 4) if isinstance(v, float) else v) for a, v in extra[k].items() if not isinstance(v, np.ndarray)})
        print("   lake T 2029:", np.round(extra[k]["tlake"][-12:], 2))
        print("   stage 2029 :", np.round(extra[k]["stage"][-12:], 3))
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 6) for k, v in ans.items()}, indent=1))
