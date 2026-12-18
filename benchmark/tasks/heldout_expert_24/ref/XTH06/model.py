"""XTH06 reference: Briar Creek headwaters - long-term (steady-state) nitrate loads with the client's UZF flow model.

The supplied steady GWF model (inputs/XTH06/flow_model) is loaded unchanged; TDIS is replaced by NYEARS annual
steady-flow periods; a GWT model is added. UZF flows are handled by SSM (UZF-GWRCH enters at the land-use nitrate
of each UZF cell given through an SPC file; UZF-GWD seepage leaves at the cell concentration). UZT is NOT used:
in MF6 6.8.1 UZT does not carry solute out with UZF groundwater seepage (GWD) or groundwater ET.
Run: python model.py -> answer.json.  build_run(ws, v) with variant switches for traps / verify.
"""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XTH06"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NO3_N = 14.0067 / 62.0049             # mg N per mg NO3
C_LU = {"cropland": 25.0, "farmstead": 8.0, "pasture": 8.0, "woodland": 1.0, "wetland": 0.5}   # mg/L as N
C_GHB = 3.0
C_LAGOON_AS_NO3 = 708.0                 # mg/L as NO3 (as reported)
POR = 0.30
HALF_YR = [30.0, 30.0, 4.0]
DISP = dict(alh=10.0, ath1=1.0, ath2=0.05, atv=0.05)
NYEARS = 300
YEAR = 365.25

KEYS = ["seepage_nitrate_fw_mgN_per_L", "creek_inflow_nitrate_fw_mgN_per_L", "pw1_nitrate_mgN_per_L",
        "denitrification_kgN_per_yr"]


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    shutil.copytree(Path(v.get("flow_dir", INP / "flow_model")), ws)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=MF6, verbosity_level=0)
    gwf = sim.get_model("briar")
    nyears = int(v.get("nyears", NYEARS))
    nstp = int(v.get("nstp", 4))
    sim.remove_package("tdis")
    flopy.mf6.ModflowTdis(sim, nper=nyears, perioddata=[(YEAR, nstp, 1.0)] * nyears, time_units="days")
    dis = gwf.dis
    nlay, nrow, ncol = dis.nlay.get_data(), dis.nrow.get_data(), dis.ncol.get_data()
    uzf = gwf.get_package("UZF-1")
    pk = uzf.packagedata.get_data()
    names = [str(b) for b in pk["boundname"]]
    gwt = flopy.mf6.ModflowGwt(sim, modelname="no3", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="no3.ims", linear_acceleration="bicgstab", outer_dvclose=1e-6,
                                inner_dvclose=1e-8, rcloserecord=[1e-3, "strict"], outer_maximum=200,
                                inner_maximum=500)
    sim.register_ims_package(imst, ["no3"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, delr=dis.delr.get_data(), delc=dis.delc.get_data(),
                            top=dis.top.get_data(), botm=dis.botm.get_data())
    lam = [np.log(2.0) / (h * YEAR) for h in HALF_YR]
    mst = dict(porosity=POR, decay=[np.full((nrow, ncol), l) for l in lam])
    if not v.get("no_decay_kw"):
        mst["first_order_decay"] = True
    flopy.mf6.ModflowGwtmst(gwt, **mst)
    flopy.mf6.ModflowGwtadv(gwt, scheme=v.get("scheme", "tvd"))
    dsp = dict(DISP)
    if v.get("atv_only"):
        dsp.pop("ath2")
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=not v.get("xt3d_on", False), **dsp)
    flopy.mf6.ModflowGwtic(gwt, strt=C_GHB)
    c_lag = C_LAGOON_AS_NO3 * (1.0 if v.get("lagoon_as_no3") else NO3_N)
    # GHB and lagoon WEL carry no auxiliary in the supplied model: give their concentrations through SPC files
    nghb = len(gwf.get_package("GHB-1").stress_period_data.get_data(0))
    nwel = len(gwf.get_package("LAGOON").stress_period_data.get_data(0))
    spc = {"UZF-1": [(i + 1, C_LU[nm]) for i, nm in enumerate(names)],
           "LAGOON": [(i + 1, c_lag) for i in range(nwel)]}
    if not v.get("ghb_not_in_ssm"):
        spc["GHB-1"] = [(i + 1, C_GHB) for i in range(nghb)]
    fileinput = []
    for pname, rows in spc.items():
        fn = f"no3_{pname.lower()}.spc"
        body = "\n".join(f"  {i} CONCENTRATION {c:.6f}" for i, c in rows)
        (ws / fn).write_text(f"BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN DIMENSIONS\n  MAXBOUND {len(rows)}\nEND DIMENSIONS\n\n"
                             f"BEGIN PERIOD 1\n{body}\nEND PERIOD\n")
        fileinput.append((pname, fn))
    if v.get("use_uzt"):
        fileinput = [f for f in fileinput if f[0] != "UZF-1"]
        flopy.mf6.ModflowGwtuzt(gwt, flow_package_name="UZF-1", pname="UZT-1",
                                packagedata=[(i, C_GHB) for i in range(len(names))],
                                uztperioddata=[(i, "INFILTRATION", C_LU[nm]) for i, nm in enumerate(names)])
    flopy.mf6.ModflowGwtssm(gwt, fileinput=fileinput)
    flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="PW-1", pname="MWT-1", packagedata=[(0, C_GHB)],
                            observations={"mwt.csv": [("pw1", "CONCENTRATION", 1)]})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="no3.ucn", budget_filerecord="no3.cbc",
                           budgetcsv_filerecord="no3.bud.csv", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="briar", exgmnameb="no3", filename="briar_no3.gwfgwt")
    gwf.oc.saverecord = {nyears - 1: [("HEAD", "LAST"), ("BUDGET", "LAST")]}
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed: " + " | ".join(buf[-6:]))
    return post(ws, gwf, gwt, v)


def post(ws, gwf, gwt, v):
    import csv
    rows = list(csv.DictReader(open(ws / "no3.bud.csv")))
    last = rows[-1]

    def col(prefix, io):
        return sum(float(val) for k, val in last.items() if k.startswith(prefix) and k.endswith(io))
    # final-year rates (steady): mass/d in mg/L*m3/d = g/d
    cbc = gwf.output.budget()
    gwd = cbc.get_data(text="UZF-GWD")[-1]
    conc = gwt.output.concentration().get_data().ravel()
    q_gwd = -gwd["q"]
    seep_mass = float(np.sum(q_gwd * conc[gwd["node"] - 1]))            # g/d
    if v.get("use_uzt"):
        # what a UZT model reports: its budget has no seepage term; nitrate stays (GWD x C would use inflated C)
        seep_mass = float(np.sum(q_gwd * conc[gwd["node"] - 1]))
    seep_q = float(np.sum(q_gwd))
    riv = cbc.get_data(text="RIV")[-1]
    riv_out = -riv["q"]
    creek_mass = float(np.sum(np.where(riv_out > 0, riv_out * conc[riv["node"] - 1], 0.0)))
    creek_q = float(np.sum(np.where(riv_out > 0, riv_out, 0.0)))
    mw = np.genfromtxt(ws / "mwt.csv", delimiter=",", names=True)
    decay = col("DECAY-AQUEOUS", "_OUT") - col("DECAY-AQUEOUS", "_IN")
    kg_yr = YEAR / 1000.0
    res = {"seepage_nitrate_load_kgN_per_yr": seep_mass * kg_yr,
           "seepage_nitrate_fw_mgN_per_L": seep_mass / seep_q,
           "creek_nitrate_load_kgN_per_yr": creek_mass * kg_yr,
           "creek_inflow_nitrate_fw_mgN_per_L": creek_mass / creek_q,
           "pw1_nitrate_mgN_per_L": float(mw["PW1"][-1]),
           "denitrification_kgN_per_yr": decay * kg_yr}
    # steady-state check: change of PW-1 over the last 20 % of the run
    n = len(mw["PW1"])
    res["_pw1_drift_last20pct"] = float(mw["PW1"][-1] - mw["PW1"][int(0.8 * n)])
    res["_ssm_csv_last"] = {k: float(val) for k, val in last.items() if "(" in k}
    return res


def main():
    r = build_run(HERE / "ws")
    ans = {k: round(r[k], 4) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2), "drift", r["_pw1_drift_last20pct"])
    return r


if __name__ == "__main__":
    main()
