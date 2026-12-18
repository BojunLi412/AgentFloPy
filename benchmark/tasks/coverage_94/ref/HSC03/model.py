"""HSC03 reference: sea-level rise on a coastal cross-section (GWF + BUY + GWT), built from the two data files.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/HSC03/transect.csv and sea_level_projection.csv, writes answer.json.
One simulation per case: period 1 = spin-up at the 2025 sea level, period 2 = 2025-2100.
"""
from __future__ import annotations
import json, shutil, tempfile, time, warnings
from pathlib import Path
import numpy as np
import flopy

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "HSC03"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
YEAR = 365.0
SPINUP_YR, SCEN_YR = 150, 75
CS, RHO_F, RHO_S = 35.0, 1000.0, 1025.0
THICK, NLAY0 = 30.0, 30                     # aquifer thickness (m) and number of layers of the prescribed grid
MW_COL, MW_LAY = 35, 24                     # a check point (not graded): column 36, layer 25
CANAL_LEVEL, CANAL_COND = 1.2, 1.0          # canal: drain level (m) and conductance (m2/d per m of coast)
SEA_COND = 8.0                              # sea GHB: m2/d per metre of wall height
ALH, ATH, ATV, DIFFC = 10.0, 1.0, 0.2, 8.64e-5   # dispersivities (m) and diffusion coefficient (m2/d)


def read_inputs():
    tr = np.genfromtxt(INP / "transect.csv", delimiter=",", names=True)
    sl = np.genfromtxt(INP / "sea_level_projection.csv", delimiter=",", names=True)
    assert len(tr) == 110 and tr["x_from_m"][0] == 0 and tr["x_to_m"][-1] == 2000
    assert np.all(tr["x_to_m"][:-1] == tr["x_from_m"][1:])
    return tr, sl


def build(ws, slr, rx=1, rz=1, steps_per_year=12, spin_steps_per_year=12, ims="tight", buy_aux=True, ssm_aux=True,
          ath2_ok=True, scheme="upstream", rch_factor=1.0, sl_factor=1.0e-3, ts_method="linear", drhodc=None,
          sea_as_fresh_head=False, spinup_yr=SPINUP_YR, sto=False, fwh_bc=False, gwt_ims=None, gwf_ims=None, xt3d_off=False, atv=None):
    tr, sl = read_inputs()
    nlay, ncol = NLAY0 * rz, 110 * rx
    dz = THICK / NLAY0 / rz
    dx = np.repeat((tr["x_to_m"] - tr["x_from_m"]) / rx, rx)
    xe = np.concatenate([[0.0], np.cumsum(dx)])
    xc = 0.5 * (xe[:-1] + xe[1:])
    kcol = np.repeat(tr["k_horizontal_m_per_d"], rx)
    rch = np.repeat(tr["recharge_mm_per_yr"], rx) / 1000.0 / YEAR * rch_factor
    assert abs(dx.sum() - 2000.0) < 1e-9 and abs(nlay * dz - THICK) < 1e-9
    botm = -dz * (np.arange(nlay) + 1)
    sim = flopy.mf6.MFSimulation(sim_name="hsc03", sim_ws=str(ws), exe_name=MF6)
    pd = [(spinup_yr * YEAR, spinup_yr * spin_steps_per_year, 1.0), (SCEN_YR * YEAR, SCEN_YR * steps_per_year, 1.0)]
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2, perioddata=pd)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    if ims == "tight":
        kwf = dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-6, "strict"], outer_maximum=100, inner_maximum=500,
                   linear_acceleration="bicgstab")
        kwt = dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-6, "strict"], outer_maximum=100, inner_maximum=300,
                   linear_acceleration="bicgstab")
    else:                                    # flopy defaults (only the acceleration of the transport solution is set)
        kwf, kwt = {}, dict(linear_acceleration="bicgstab")
    kwt = gwt_ims if gwt_ims is not None else kwt
    kwf = gwf_ims if gwf_ims is not None else kwf
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", **kwf)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", **kwt)
    sim.register_ims_package(imsf, ["gwf"])
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm)
    k = np.tile(kcol, (nlay, 1)).reshape(nlay, 1, ncol)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    if sto:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    dr = (RHO_S - RHO_F) / CS if drhodc is None else drhodc
    flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO_F, nrhospecies=1, packagedata=[(0, dr, 0.0, "gwt", "CONCENTRATION")])
    # sea: GHB over the full thickness of the quay-wall column; head = sea level (as a column of seawater), 8 m2/d per
    # metre of wall height
    t_sl = (sl["year"] - 2025.0) * YEAR + spinup_yr * YEAR
    v_sl = sl["sea_level_mm_above_2025"] * sl_factor
    zc = botm + dz / 2.0
    ghb = []
    for kk in range(nlay):
        if fwh_bc:        # SEAWAT habit: equivalent freshwater head at the cell centre (present sea level only)
            hb = 0.0 + (RHO_S - RHO_F) / RHO_F * (0.0 - zc[kk])
        else:
            hb = "sealevel" if slr else 0.0
        ghb.append([(kk, 0, 0), hb, SEA_COND * dz, CS if buy_aux else 0.0, CS])
    ts = None
    if slr and not fwh_bc:
        ts = {"filename": "sea.ts", "timeseries": [(0.0, 0.0)] + list(zip(t_sl.tolist(), v_sl.tolist())),
              "time_series_namerecord": "sealevel", "interpolation_methodrecord": ts_method}
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=["CONCENTRATION", "CSSM"], stress_period_data=ghb, timeseries=ts, pname="sea")
    assert abs(sum(g[2] for g in ghb) - SEA_COND * THICK) < 1e-9
    # canal: DRN in the top cell(s) of the column 1200-1225 m
    jc = [j for j in range(ncol) if 1200.0 <= xc[j] < 1225.0]
    assert len(jc) == rx
    drn = [[(0, 0, j), CANAL_LEVEL, CANAL_COND / len(jc)] for j in jc]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, pname="canal")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch.reshape(1, ncol), pname="rch")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    # transport
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    # dispersion with the default XT3D formulation (the request prescribes it; XT3D_OFF moves the toe by 14 m)
    dkw = dict(xt3d_off=True) if xt3d_off else {}
    if ath2_ok:
        flopy.mf6.ModflowGwtdsp(gwt, alh=ALH, ath1=ATH, ath2=ATV, atv=(ATV if atv is None else atv), diffc=DIFFC, **dkw)
    else:                                    # trap: vertical transverse value given as ATV only; ATH2 defaults to ATH1
        flopy.mf6.ModflowGwtdsp(gwt, alh=ALH, ath1=ATH, atv=ATV, diffc=DIFFC, **dkw)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.30)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("sea", "AUX", "CSSM")] if ssm_aux else None)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")],
                           printrecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim, dict(dx=dx, dz=dz, nlay=nlay, ncol=ncol, jc=jc, xc=xc, rx=rx, rz=rz)


def toe(c_bottom, xc):
    """x at which the concentration in the bottom layer equals 17.5 g/L, linear between cell centres."""
    half = CS / 2.0
    idx = np.where((c_bottom[:-1] >= half) & (c_bottom[1:] < half))[0]
    if len(idx) == 0:
        return 0.0 if c_bottom[0] < half else float("nan")
    j = idx[-1]
    return float(xc[j] + (c_bottom[j] - half) / (c_bottom[j] - c_bottom[j + 1]) * (xc[j + 1] - xc[j]))


def run_case(slr, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"hsc03_{'slr' if slr else 'base'}_", dir=str(HERE)))
    try:
        sim, info = build(ws, slr, **kw)
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        if not ok:
            raise RuntimeError("MF6 failed")
        uc = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION")
        hf = flopy.utils.HeadFile(ws / "gwf.hds")
        cb = flopy.utils.CellBudgetFile(ws / "gwf.cbc", precision="double")
        tt = uc.get_times()
        dx, dz, xc, rx, rz = info["dx"], info["dz"], info["xc"], info["rx"], info["rz"]
        vol = (dx[None, :] * dz) * np.ones((info["nlay"], 1))
        res = {}
        for name, t in (("2025", tt[0]), ("2100", tt[-1])):
            c = uc.get_data(totim=t)
            res["toe_" + name] = toe(c[-1, 0, :], xc)
            # monitoring well: mean of the cells that make up the cell of the prescribed grid
            j0, k0 = MW_COL * rx, MW_LAY * rz
            res["cmw_" + name] = float(c[k0:k0 + rz, 0, j0:j0 + rx].mean())
            res["drain_" + name] = -float(cb.get_data(text="DRN", totim=t)[0]["q"].sum())
            g = cb.get_data(text="GHB", totim=t)[0]["q"]
            res["sea_out_" + name] = -float(g[g < 0].sum())
            res["sea_in_" + name] = float(g[g > 0].sum())
            res["rch_" + name] = float(cb.get_data(text="RCHA", totim=t)[0]["q"].sum())
            res["hmax_" + name] = float(hf.get_data(totim=t).max())
            res["saltmass_" + name] = float((c[:, 0, :] * vol).sum() * 0.30)
            res["h_canal_" + name] = float(hf.get_data(totim=t)[0, 0, info["jc"][0]])
        lst = (ws / "gwf.lst").read_text().splitlines()
        res["disc_flow"] = max(abs(float(x.split()[-1])) for x in lst if "PERCENT DISCREPANCY" in x)
        lst = (ws / "gwt.lst").read_text().splitlines()
        res["disc_mass"] = max(abs(float(x.split()[-1])) for x in lst if "PERCENT DISCREPANCY" in x)
        # cumulative mass budget (kg) at the end of each period: boundary terms only (everything except storage)
        mb = flopy.utils.Mf6ListBudget(str(ws / "gwt.lst"), budgetkey="MASS BUDGET FOR ENTIRE MODEL")
        cum = mb.get_cumulative()
        net = [sum(float(cum[n][k]) * (1 if n.endswith("_IN") else -1) for n in cum.dtype.names
                   if n.endswith(("_IN", "_OUT")) and not n.startswith(("STORAGE", "TOTAL"))) for k in (0, -1)]
        res["boundary_mass_in_2025_2100"] = net[1] - net[0]
        uc.close(); hf.close(); cb.close()
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    b = run_case(False, **kw)
    s = run_case(True, **kw)
    ans = {
        "toe_2025_m": s["toe_2025"],
        "toe_shift_2100_m": s["toe_2100"] - b["toe_2100"],
        "canal_flow_change_m3d": s["drain_2100"] - b["drain_2100"],
        "salt_mass_increase_t": (s["saltmass_2100"] - b["saltmass_2100"]) / 1000.0,
    }
    return ans, dict(base=b, slr=s)


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    print(json.dumps(extra, indent=1))
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 4) for k, v in ans.items()}, indent=1))
