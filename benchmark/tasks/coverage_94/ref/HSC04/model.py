"""HSC04 reference: the two district models are coupled (GWF-GWF + GWE-GWE) and the present and the planned operation
of the Westhaven cooling plant are run for 10 years.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/HSC04/model (provided simulation) and plant_operation.csv, writes answer.json.

What the reference does with the provided simulation:
 1. removes the `link` GHB package from both flow models (and its SSM entries);
 2. removes the constant-temperature package on the shared edge of the Eastfield heat model (planted setting);
 3. adds a GWF-GWF and a GWE-GWE exchange (cell to cell, column 40 of Westhaven to column 1 of Eastfield, same layer
    and row; cl1 = cl2 = 12.5 m, hwva = 25 m, ANGLDEGX = 0, CDIST = 25 m; advection across the interface TVD as in the
    models) and puts the two flow models in one solution and the two heat models in one solution;
 4. 10 years = 10 stress periods of 365 d with 12 equal time steps; plant flow and injection temperature from the
    monthly table through time series (stepwise).
"""
from __future__ import annotations
import csv, json, shutil, tempfile, time, warnings
from pathlib import Path
import numpy as np
import flopy

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "HSC04"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
T_BG, YEARS = 11.0, 10
RHOW, CPW = 1000.0, 4184.0
BW = (1, 14, 11)                           # Eastfield well: layer 2, row 15, column 12
IMS_F = dict(outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-6, "strict"], outer_maximum=100, inner_maximum=300,
             linear_acceleration="bicgstab")
IMS_E = dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1.0, "strict"], outer_maximum=200, inner_maximum=300,
             linear_acceleration="bicgstab", under_relaxation="dbd", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
             under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)


def read_operation():
    rows = list(csv.DictReader(open(INP / "plant_operation.csv")))
    assert [int(r["month"]) for r in rows] == list(range(1, 13))
    return rows


def load_provided():
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), verbosity_level=0)
    out = {}
    for tag in ("w", "e"):
        gwf, gwe = sim.get_model(f"gwf_{tag}"), sim.get_model(f"gwe_{tag}")
        d = dict(nlay=gwf.dis.nlay.get_data(), nrow=gwf.dis.nrow.get_data(), ncol=gwf.dis.ncol.get_data(),
                 delr=gwf.dis.delr.get_data(), delc=gwf.dis.delc.get_data(), top=gwf.dis.top.get_data(), botm=gwf.dis.botm.get_data(),
                 xorigin=gwf.dis.xorigin.get_data(), k=gwf.npf.k.get_data(), k33=gwf.npf.k33.get_data(), strt=gwf.ic.strt.get_data(),
                 chd=gwf.get_package("regional").stress_period_data.get_data()[0], link=gwf.get_package("link").stress_period_data.get_data()[0],
                 wel=gwf.get_package("wells").stress_period_data.get_data()[0],
                 tstrt=gwe.ic.strt.get_data(), scheme=gwe.adv.scheme.get_data(),
                 cnd={n: getattr(gwe.cnd, n).get_data() for n in ("alh", "ath1", "ath2", "atv", "ktw", "kts")},
                 por=gwe.est.porosity.get_data(), cps=gwe.est.heat_capacity_solid.get_data(), rhos=gwe.est.density_solid.get_data(),
                 ctp=(gwe.get_package("inflow_temp").stress_period_data.get_data()[0] if gwe.get_package("inflow_temp") is not None else None))
        out[tag] = d
    return out


def build(ws, planned, coupled="exchange", keep_ctp=False, keep_link=False, gwegwe=True, exg_adv="TVD", q_factor=24.0,
          ts_method="stepwise", annual_mean=False, steps_per_month=1, refine=1, scheme=None, hwva=None):
    """coupled: 'exchange' (two models joined) or 'single' (verification: one model for both districts)."""
    P = load_provided()
    op = read_operation()
    f = refine
    rep = lambda a: np.repeat(np.repeat(np.asarray(a), f, axis=-2), f, axis=-1)
    sim = flopy.mf6.MFSimulation(sim_name="districts", sim_ws=str(ws), exe_name=MF6)
    month = 365.0 / 12.0
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=YEARS, perioddata=[(365.0, 12 * steps_per_month, 1.0)] * YEARS)
    # monthly schedule as time series (time in days from the start; stepwise: the value holds until the next entry)
    col = "planned" if planned else "present"
    qs = [float(r[f"{col}_flow_m3_per_h"]) * q_factor for r in op]
    ts_ = [float(r[f"{col}_injection_temp_C"]) for r in op]
    if annual_mean:
        qm = float(np.mean(qs)); tm = float(np.sum(np.array(qs) * np.array(ts_)) / np.sum(qs))
        qs, ts_ = [qm] * 12, [tm] * 12
    tsdata = [(m * month, qs[m % 12], -qs[m % 12], ts_[m % 12]) for m in range(12 * YEARS)]
    tsdata.append((12 * YEARS * month, qs[0], -qs[0], ts_[0]))
    ts = {"filename": "plant.ts", "timeseries": tsdata, "time_series_namerecord": ["q_inj", "q_ext", "t_inj"],
          "interpolation_methodrecord": [ts_method] * 3, "sfacrecord": [1.0 / f**2, 1.0 / f**2, 1.0]}
    tags = ("w", "e") if coupled == "exchange" else ("all",)
    if coupled == "single":
        w, e = P["w"], P["e"]
        cat = lambda a, b: np.concatenate([a, b], axis=-1)
        allm = dict(w)
        allm.update(ncol=w["ncol"] + e["ncol"], k=cat(w["k"], e["k"]), k33=cat(w["k33"], e["k33"]),
                    delr=np.concatenate([w["delr"], e["delr"]]), top=cat(w["top"], e["top"]), botm=cat(w["botm"], e["botm"]),
                    strt=cat(w["strt"], e["strt"]), tstrt=cat(w["tstrt"], e["tstrt"]),
                    cnd={n: cat(w["cnd"][n], e["cnd"][n]) for n in w["cnd"]}, por=cat(w["por"], e["por"]),
                    cps=cat(w["cps"], e["cps"]), rhos=cat(w["rhos"], e["rhos"]))
        P["all"] = allm
    names = {}
    for tag in tags:
        d = P[tag]
        nrow, ncol = d["nrow"] * f, d["ncol"] * f
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf_{tag}", save_flows=True)
        dkw = dict(nlay=d["nlay"], nrow=nrow, ncol=ncol, delr=np.repeat(d["delr"] / f, f), delc=np.repeat(d["delc"] / f, f),
                   top=rep(d["top"]), botm=rep(d["botm"]), xorigin=d["xorigin"])
        flopy.mf6.ModflowGwfdis(gwf, **dkw)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=rep(d["k"]), k33=rep(d["k33"]), save_specific_discharge=True)
        flopy.mf6.ModflowGwfic(gwf, strt=rep(d["strt"]))

        def fine(cid, off=0):
            l, i, j = cid
            return [(l, i * f + a, (j + off) * f + b) for a in range(f) for b in range(f)]
        chd, wel, lnk, ctp = [], [], [], []
        for src in (("w", "e") if tag == "all" else (tag,)):
            off = P["w"]["ncol"] if (tag == "all" and src == "e") else 0
            s = P[src]
            for r in s["chd"]:
                chd += [[c, float(r["head"]), float(r["temperature"])] for c in fine(r["cellid"], off)]
            for r in s["wel"]:
                nm = r["boundname"].upper()
                for c in fine(r["cellid"], off):
                    if nm == "I1":
                        wel.append([c, "q_inj", "t_inj", nm])
                    elif nm == "E1":
                        wel.append([c, "q_ext", T_BG, nm])
                    else:
                        wel.append([c, float(r["q"]) / f**2, float(r["temperature"]), nm])
            if keep_link and tag != "all":
                for r in s["link"]:
                    lnk += [[c, float(r["bhead"]), float(r["cond"]) / f, float(r["temperature"])] for c in fine(r["cellid"], off)]
            if keep_ctp and s["ctp"] is not None and tag != "all":
                for r in s["ctp"]:
                    ctp += [[c, float(r["temp"])] for c in fine(r["cellid"], off)]
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], stress_period_data=chd, pname="regional")
        haswel = any(isinstance(w_[1], str) for w_ in wel)
        flopy.mf6.ModflowGwfwel(gwf, auxiliary=["TEMPERATURE"], boundnames=True, stress_period_data=wel,
                                timeseries=(ts if haswel else None), auxmultname=None, pname="wells")
        srcs = [("regional", "AUX", "TEMPERATURE"), ("wells", "AUX", "TEMPERATURE")]
        if lnk:
            flopy.mf6.ModflowGwfghb(gwf, auxiliary=["TEMPERATURE"], stress_period_data=lnk, pname="link")
            srcs.append(("link", "AUX", "TEMPERATURE"))
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"gwf_{tag}.hds", budget_filerecord=f"gwf_{tag}.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        gwe = flopy.mf6.ModflowGwe(sim, modelname=f"gwe_{tag}", save_flows=True)
        flopy.mf6.ModflowGwedis(gwe, **dkw)
        flopy.mf6.ModflowGweic(gwe, strt=rep(d["tstrt"]))
        flopy.mf6.ModflowGweadv(gwe, scheme=scheme or d["scheme"])
        flopy.mf6.ModflowGwecnd(gwe, **{n: rep(v) for n, v in d["cnd"].items()})
        flopy.mf6.ModflowGweest(gwe, porosity=rep(d["por"]), heat_capacity_solid=rep(d["cps"]), density_solid=rep(d["rhos"]))
        flopy.mf6.ModflowGwessm(gwe, sources=srcs)
        if ctp:
            flopy.mf6.ModflowGwectp(gwe, stress_period_data=ctp, pname="inflow_temp")
        flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"gwe_{tag}.ucn", budget_filerecord=f"gwe_{tag}.cbc",
                               saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")])
        flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=f"gwf_{tag}", exgmnameb=f"gwe_{tag}", filename=f"{tag}.gwfgwe")
        names[tag] = d
    imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", **IMS_F)
    imse = flopy.mf6.ModflowIms(sim, filename="heat.ims", **IMS_E)
    sim.register_ims_package(imsf, [f"gwf_{t}" for t in tags])
    sim.register_ims_package(imse, [f"gwe_{t}" for t in tags])
    if coupled == "exchange":
        w, e = P["w"], P["e"]
        assert w["nrow"] == e["nrow"] and np.allclose(w["delc"], e["delc"]) and np.allclose(w["botm"][:, :, -1], e["botm"][:, :, 0])
        assert abs(w["xorigin"] + w["delr"].sum() - e["xorigin"]) < 1e-9
        dxw, dxe, dy = w["delr"][-1] / f, e["delr"][0] / f, w["delc"][0] / f
        exd = [[(l, i, w["ncol"] * f - 1), (l, i, 0), 1, dxw / 2, dxe / 2, (hwva if hwva else dy), 0.0, (dxw + dxe) / 2]
               for l in range(w["nlay"]) for i in range(w["nrow"] * f)]
        assert len(exd) == 90 * f
        flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="gwf_w", exgmnameb="gwf_e", nexg=len(exd),
                                auxiliary=["ANGLDEGX", "CDIST"], exchangedata=exd, filename="we.gwfgwf")
        if gwegwe:
            flopy.mf6.ModflowGwegwe(sim, exgtype="GWE6-GWE6", exgmnamea="gwe_w", exgmnameb="gwe_e", gwfmodelname1="gwf_w",
                                    gwfmodelname2="gwf_e", adv_scheme=exg_adv, nexg=len(exd), auxiliary=["ANGLDEGX", "CDIST"],
                                    exchangedata=exd, filename="we.gwegwe")
    return sim, P


def run_case(planned, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"hsc04_{'new' if planned else 'now'}_", dir=str(HERE)))
    f = kw.get("refine", 1)
    try:
        sim, P = build(ws, planned, **kw)
        sim.write_simulation(silent=True)
        ok, buf = sim.run_simulation(silent=True, report=True)
        if not ok:
            raise RuntimeError("MF6 failed: " + " ".join(buf[-6:]))
        e = P["e"]
        if kw.get("coupled", "exchange") == "single":
            uf = flopy.utils.HeadFile(ws / "gwe_all.ucn", text="TEMPERATURE")
            T = uf.get_data(totim=uf.get_times()[-1])[:, :, P["w"]["ncol"] * f:]
            Tall = uf.get_data(totim=uf.get_times()[-1])
            uf.close()
        else:
            uf = flopy.utils.HeadFile(ws / "gwe_e.ucn", text="TEMPERATURE")
            T = uf.get_data(totim=uf.get_times()[-1])
            tt = np.array(uf.get_times())
            l, i, j = BW
            tbw = np.array([uf.get_data(totim=t_)[l, i * f:(i + 1) * f, j * f:(j + 1) * f].mean() for t_ in tt])
            dts = np.diff(np.concatenate([[0.0], tt]))
            bw_removed = float((480.0 * RHOW * CPW * (tbw - T_BG) * dts).sum() / 3.6e9)
            uf.close()
            uw = flopy.utils.HeadFile(ws / "gwe_w.ucn", text="TEMPERATURE")
            Tall = np.concatenate([uw.get_data(totim=uw.get_times()[-1]), T], axis=-1)
            uw.close()
        l, i, j = BW
        t_bw = float(T[l, i * f:(i + 1) * f, j * f:(j + 1) * f].mean())
        thick = np.concatenate([[e["top"][0, 0] - e["botm"][0, 0, 0]], -np.diff(e["botm"][:, 0, 0])])
        vol = thick[:, None, None] * (e["delc"][0] / f) * (e["delr"][0] / f)
        cbulk = e["por"] * RHOW * CPW + (1.0 - e["por"]) * e["rhos"] * e["cps"]
        cb = np.repeat(np.repeat(cbulk, f, 1), f, 2)
        stored = float((vol * cb * (T - T_BG)).sum() / 3.6e9)               # MWh above 11 C
        w = P["w"]
        cbw = np.repeat(np.repeat(w["por"] * RHOW * CPW + (1.0 - w["por"]) * w["rhos"] * w["cps"], f, 1), f, 2)
        Tw = Tall[:, :, :w["ncol"] * f]
        stored_w = float((vol * cbw * (Tw - T_BG)).sum() / 3.6e9)
        res = dict(t_bw=t_bw, stored_e_MWh=stored, stored_all_MWh=stored + stored_w, tmax=float(Tall.max()), tmin=float(Tall.min()),
                   t_east_edge_max=float(T[:, :, -1].max()))
        if kw.get("coupled", "exchange") != "single":
            res["bw_removed_MWh"] = bw_removed
        lst = [x for x in (ws / ("gwe_e.lst" if kw.get("coupled", "exchange") != "single" else "gwe_all.lst")).read_text().splitlines()]
        res["disc"] = max(abs(float(x.split()[-1])) for x in lst if "PERCENT DISCREPANCY" in x)
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    a = run_case(False, **kw)
    b = run_case(True, **kw)
    ans = {"temp_bw_present_C": a["t_bw"], "temp_rise_bw_C": b["t_bw"] - a["t_bw"],
           "heat_stored_east_change_MWh": b["stored_e_MWh"] - a["stored_e_MWh"]}
    return ans, dict(present=a, planned=b)


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    print(json.dumps(extra, indent=1))
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 4) for k, v in ans.items()}, indent=1))
