"""XSC06 reference: coastal plain, forecast 2026-2045 with and without the new wellfield.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/XSC06 (provided model, wellfield.csv), writes answer.json.
The pumping rate of the new wells is not in the request or the files (needs_clarification); the reference uses the
answer of the key file: 0.8 ML/d per well.

What the reference does with the provided model:
 1. adds a storage package (the provided flow model has none): layer 1 convertible with SY 0.18, SS 1e-5 1/m in all
    layers, transient in every period - in both runs;
 2. adds the three wells of wellfield.csv from 1 January 2028 (stress period 3), each rate split equally over its two
    screened layers; the WEL block of period 3 repeats the town well with its time-series name (a period block
    replaces the whole list);
 3. saves heads and concentrations of every time step;
 4. converts the MF6 head at MW-3 to equivalent freshwater head: h_f = z + (rho / 1000) (h - z), rho = 1000 + (25/35) C.
"""
from __future__ import annotations
import csv, json, shutil, tempfile, time, warnings
from pathlib import Path
import numpy as np
import flopy

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "XSC06"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
Q_WELL_MLD = 0.8                           # answer to the clarification question, ML/d per well
ML = 1000.0                                # m3 per ML
ROW_T = 7                                  # toe is read in row 8
OW1 = (5, 7, 33)                           # observation well OW-1: layer 6, row 8, column 34
MW3 = (7, 7, 10)                           # monitoring well MW-3: layer 8, row 8, column 11
CREEK_MOUTH = 51                           # last creek reach (reach 52)
START_PERIOD = 2                           # 1 January 2028 = start of stress period 3


def build(ws, wellfield, q_mld=Q_WELL_MLD, sto=True, iconvert1=True, repeat_town=True, ml=ML, steps=12, start_period=START_PERIOD):
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), verbosity_level=0, exe_name=MF6)
    sim.set_sim_path(str(ws))
    gwf, gwt = sim.get_model("gwf"), sim.get_model("gwt")
    nper = sim.tdis.nper.get_data()
    assert nper == 20
    if steps != 12:
        sim.tdis.perioddata = [(365.0, steps, 1.0)] * nper
    if sto:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=[1 if iconvert1 else 0] + [0] * 7, ss=1.0e-5, sy=0.18, transient={0: True})
    if wellfield:
        rows = list(csv.DictReader(open(INP / "wellfield.csv")))
        assert len(rows) == 3 and all(r["start_date"] == "2028-01-01" for r in rows)
        wel = gwf.get_package("wells")
        town = wel.stress_period_data.get_data()[0]
        assert len(town) == 1
        new = []
        for r in rows:
            lays = list(range(int(r["screen_top_layer"]) - 1, int(r["screen_bottom_layer"])))
            for l in lays:
                new.append([(l, int(r["row"]) - 1, int(r["column"]) - 1), -q_mld * ml / len(lays), r["well"]])
        assert abs(sum(n[1] for n in new) + 3 * q_mld * ml) < 1e-9 and len(new) == 6
        spd = {0: [[tuple(town[0]["cellid"]), "town_q", "town"]]}
        spd[start_period] = ([[tuple(town[0]["cellid"]), "town_q", "town"]] if repeat_town else []) + new
        wel.stress_period_data = spd
        wel.maxbound = 7
    gwf.remove_package("oc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    gwt.remove_package("oc")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    return sim


def toe(c_row, xc):
    idx = np.where((c_row[:-1] >= 17.5) & (c_row[1:] < 17.5) & (np.abs(c_row[:-1]) < 1e20))[0]
    j = idx[-1]
    return float(xc[j] + (c_row[j] - 17.5) / (c_row[j] - c_row[j + 1]) * (xc[j + 1] - xc[j]))


def run_case(wellfield, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"xsc06_{'wf' if wellfield else 'base'}_", dir=str(HERE)))
    try:
        sim = build(ws, wellfield, **kw)
        sim.write_simulation(silent=True)
        ok, buf = sim.run_simulation(silent=True, report=True)
        if not ok:
            raise RuntimeError("MF6 failed: " + " ".join(buf[-6:]))
        gwf = sim.get_model("gwf")
        delr = gwf.dis.delr.get_data()
        botm = gwf.dis.botm.get_data()
        xe = np.concatenate([[0.0], np.cumsum(delr)])
        xc = 0.5 * (xe[:-1] + xe[1:])
        hf = flopy.utils.HeadFile(ws / "gwf.hds")
        uf = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION")
        times = np.array(hf.get_times())
        steps = kw.get("steps", 12)
        t_end = times[-1]
        t_q = 2 * 365.0 + 365.0 / 4.0                       # end of March 2028 (end of the third month of period 3)
        kq = int(np.argmin(np.abs(times - t_q)))
        assert abs(times[kq] - t_q) < 1e-6
        c_end = uf.get_data(totim=t_end)
        h_end = hf.get_data(totim=t_end)
        l, i, j = MW3
        z = float(botm[l, i, j] + 2.5)
        rho = 1000.0 + 25.0 / 35.0 * float(c_end[MW3])
        crow = c_end[-1, ROW_T, :]
        jb = [j for j in range(len(xc) - 1) if abs(crow[j]) < 1e20 and crow[j] >= 17.5 and crow[j + 1] < 17.5][-1]
        res = dict(toe=toe(c_end[-1, ROW_T, :], xc), toe_last_cell_above=float(xc[jb]), toe_first_cell_below=float(xc[jb + 1]), h_ow1_q=float(hf.get_data(totim=times[kq])[OW1]), h_ow1_end=float(h_end[OW1]),
                   h_mw3=float(h_end[MW3]), c_mw3=float(c_end[MW3]), hf_mw3=z + rho / 1000.0 * (float(h_end[MW3]) - z))
        # creek: flow-weighted mean concentration of the water leaving the last reach during 2045
        sb = flopy.utils.CellBudgetFile(ws / "gwf.sfr.bud", precision="double")
        sc = flopy.utils.HeadFile(ws / "gwt.sft.ucn", text="CONCENTRATION")
        tl = times[-steps:]
        q = np.array([-sb.get_data(text="EXT-OUTFLOW", totim=t)[0]["q"][CREEK_MOUTH] for t in tl])
        c = np.array([sc.get_data(totim=t).ravel()[CREEK_MOUTH] for t in tl])
        res["creek_c_fw"] = float((q * c).sum() / q.sum())
        res["creek_q_mean"] = float(q.mean())
        res["creek_c_mean"] = float(c.mean())
        cb = flopy.utils.CellBudgetFile(ws / "gwf.cbc", precision="double")
        ghb = cb.get_data(text="GHB", totim=t_end)                   # two GHB packages: sea (160 cells) and inland (80 cells)
        sea = [r for r in ghb if len(r) == 160][0]
        res["sea_net_out"] = -float(sea["q"].sum())
        res["all_ghb_net_out"] = -float(sum(r["q"].sum() for r in ghb))
        res["drn_to_mvr"] = -float(cb.get_data(text="DRN-TO-MVR", totim=t_end)[0]["q"].sum())
        for txt in ("WEL", "DRN", "RCHA"):
            try:
                res[txt.lower()] = float(sum(r["q"].sum() for r in cb.get_data(text=txt, totim=t_end)))
            except Exception:
                pass
        hall = hf.get_alldata()
        res["hmin"], res["hmax"] = float(hall[np.abs(hall) < 1e20].min()), float(hall[np.abs(hall) < 1e20].max())
        call = uf.get_data(totim=t_end)
        res["cmax"], res["cmin"] = float(call[np.abs(call) < 1e20].max()), float(call[np.abs(call) < 1e20].min())
        res["c_wells_end"] = [float(c_end[l_, 7, 30]) for l_ in (4, 5)]
        for name in ("gwf", "gwt"):
            lst = (ws / f"{name}.lst").read_text().splitlines()
            res[f"disc_{name}"] = max(abs(float(x.split()[-1])) for x in lst if "PERCENT DISCREPANCY" in x)
        for f in (hf, uf, sb, sc, cb):
            f.close()
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    base_kw = {k: v for k, v in kw.items() if k in ("sto", "iconvert1", "steps")}
    b = run_case(False, **base_kw)
    w = run_case(True, **kw)
    ans = {
        "toe_base_m": b["toe"],
        "toe_advance_m": w["toe"] - b["toe"],
        "drawdown_ow1_3months_m": b["h_ow1_q"] - w["h_ow1_q"],
        "fw_head_mw3_m": w["hf_mw3"],
        "creek_salinity_change_kgm3": w["creek_c_fw"] - b["creek_c_fw"],
        "sea_discharge_change_m3d": w["sea_net_out"] - b["sea_net_out"],
    }
    return ans, dict(base=b, wellfield=w)


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    print(json.dumps(extra, indent=1))
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 4) for k, v in ans.items()}, indent=1))
