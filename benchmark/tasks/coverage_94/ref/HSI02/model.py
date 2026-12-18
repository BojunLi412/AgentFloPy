"""HSI02 reference: salt-water upconing below a partially penetrating supply well (3-D, MAW + MWT, BUY).

US units: feet, days; pumping in US gallons per minute; densities in lb/ft3; chloride in mg/L.
    python model.py     runs schedule A (seasonal) and schedule B (continuous) and writes answer.json
run(ws, **opt) is reused by verify.py and traps/run_traps.py.
"""
import json
import re
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- values stated in the request -------------------------------------------------------------------------
WIDTHS = [250, 150, 100, 60, 40, 30, 20, 20, 20, 20, 20, 30, 40, 60, 100, 150, 250]   # ft, columns and rows
NLAY, DZ, TOP = 16, 10.0, 0.0            # 16 layers of 10 ft, top 0 ft, base -160 ft
KH_SAND, KH_SHELL, ANIS = 60.0, 240.0, 10.0   # ft/d ; Kv = Kh / 10
SHELL_LAYER = 5                           # layer 5 (-40 to -50 ft) is the shell bed
POR = 0.25
AL, AT = 10.0, 1.0                        # ft
Z_INTERFACE = -120.0                      # ft: fresh above, sea water below (initially sharp)
CL_SEA = 19000.0                          # mg/L
RHO_F, RHO_S = 62.40, 63.96               # lb/ft3
H_FRESH = 2.0                             # ft, head in the fresh zone at the model edge
SCREEN = (-20.0, -50.0)                   # ft (layers 3-5)
RW = 0.5                                  # ft
GPM = 1440.0 / 7.48052                    # ft3/d per US gpm (192.5)
QA_GPM, ON, OFF, NCYC = 180.0, 150.0, 210.0, 3     # schedule A: three operating years of 360 d
QB_GPM = 20.0                             # schedule B, continuous for NCYC * 360 d
LIMIT = 250.0                             # mg/L
DT = 5.0                                  # d


def native_heads(zc, h_fresh=H_FRESH, rho_f=RHO_F, rho_s=RHO_S):
    """MF6 (hydraulic-head formulation) head of a hydrostatic column: fresh water (head h_fresh) above
    Z_INTERFACE, sea water below.  Pressure is continuous at the interface:
        p(z) = rho_f g (h_fresh - zi) + rho_s g (zi - z)   ->   h_salt = z + p / (rho_s g) = zi + rho_f/rho_s (h_fresh - zi)"""
    h_salt = Z_INTERFACE + rho_f / rho_s * (h_fresh - Z_INTERFACE)
    return np.where(zc > Z_INTERFACE, h_fresh, h_salt)


def build(ws, schedule="A", q_gpm=None, widths=None, nlay=NLAY, dt=DT, bnd="native", denseref=RHO_F,
          gpm_factor=GPM, maw_density=True, well="maw", kh_shell=KH_SHELL, ncyc=NCYC, scheme="TVD",
          ims_default=False, t_ims=None, edge="cnc", xt3d_off=False):
    widths = np.array(WIDTHS if widths is None else widths, float)
    n = len(widths)
    dz = (TOP - (-160.0)) / nlay
    assert abs(widths.sum() - 1360.0) < 1e-9
    ic = int(np.argmin(np.abs(np.cumsum(widths) - widths / 2 - 680.0)))        # centre cell
    assert abs((np.cumsum(widths) - widths / 2)[ic] - 680.0) < 1e-9
    sim = flopy.mf6.MFSimulation(sim_name="hsi02", sim_ws=str(ws), exe_name=MF6)
    if schedule == "A":
        pd = []
        for _ in range(ncyc):
            pd += [(ON, int(round(ON / dt)), 1.0), (OFF, int(round(OFF / dt)), 1.0)]
        q = QA_GPM if q_gpm is None else q_gpm
    else:                       # continuous
        pd = [((ON + OFF) * ncyc, int(round((ON + OFF) * ncyc / dt)), 1.0)]
        q = QB_GPM if q_gpm is None else q_gpm
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    if ims_default == "closure":      # BICGSTAB and enough iterations, closure criteria at the MF6 defaults
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=500)
    elif ims_default:
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims")
    else:
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=500, outer_dvclose=1e-7, inner_dvclose=1e-8,
                                    rcloserecord=[1e-5, "strict"])
    sim.register_ims_package(imsf, ["flow"])
    botm = [TOP - dz * (k + 1) for k in range(nlay)]
    zc = np.array([TOP - dz * (k + 0.5) for k in range(nlay)])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=n, ncol=n, delr=widths, delc=widths, top=TOP, botm=botm,
                            length_units="feet")
    shell_top, shell_bot = TOP - DZ * (SHELL_LAYER - 1), TOP - DZ * SHELL_LAYER      # -40, -50 ft
    kh = np.where((zc < shell_top) & (zc > shell_bot), kh_shell, KH_SAND)
    assert (kh == kh_shell).sum() * dz == 10.0
    k3 = np.ones((nlay, n, n)) * kh[:, None, None]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k3, k33=k3 / ANIS)
    c0 = np.where(zc > Z_INTERFACE, 0.0, CL_SEA)
    assert (c0 == 0).sum() * dz == 120.0
    drhodc = (RHO_S - RHO_F) / CL_SEA                 # lb/ft3 per mg/L
    if bnd == "native":
        hb = native_heads(zc)
    elif bnd == "uniform":                            # TRAP: the fresh-zone head in every layer
        hb = np.full(nlay, H_FRESH)
    elif bnd == "efh":                                # TRAP variant: SEAWAT-style equivalent freshwater heads
        hb = np.where(zc > Z_INTERFACE, H_FRESH, H_FRESH + (RHO_S / RHO_F - 1.0) * (Z_INTERFACE - zc))
    else:
        raise ValueError(bnd)
    flopy.mf6.ModflowGwfic(gwf, strt=np.ones((nlay, n, n)) * hb[:, None, None])
    flopy.mf6.ModflowGwfbuy(gwf, denseref=denseref, packagedata=[(0, drhodc, 0.0, "trans", "CONCENTRATION")])
    chd = [((k, i, j), hb[k], c0[k]) for k in range(nlay) for i in range(n) for j in range(n)
           if i in (0, n - 1) or j in (0, n - 1)]
    assert len(chd) == nlay * (4 * n - 4)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="EDGE")
    lays = [k for k in range(nlay) if TOP - dz * k <= SCREEN[0] + 1e-9 and botm[k] >= SCREEN[1] - 1e-9]
    assert abs(len(lays) * dz - 30.0) < 1e-9
    rate = -q * gpm_factor
    if well == "maw":
        if maw_density:
            pk = [(0, RW, SCREEN[1], H_FRESH, "THIEM", len(lays), 0.0)]
            aux = ["CONCENTRATION"]
        else:
            pk = [(0, RW, SCREEN[1], H_FRESH, "THIEM", len(lays))]
            aux = None
        conn = [(0, i, (k, ic, ic), TOP - dz * k, botm[k], -999.0, -999.0) for i, k in enumerate(lays)]
        if schedule == "A":
            per = {}
            for c in range(ncyc):
                per[2 * c] = [(0, "rate", rate)]
                per[2 * c + 1] = [(0, "rate", 0.0)]
        else:
            per = {0: [(0, "rate", rate)]}
        flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=pk, connectiondata=conn, perioddata=per, auxiliary=aux,
                                pname="WELL", budget_filerecord="flow.maw.bud",
                                observations={"maw_obs.csv": [("qwell", "RATE", (0,)), ("hwell", "HEAD", (0,))] +
                                              [(f"q{k + 1}", "MAW", (0,), (i,)) for i, k in enumerate(lays)]})
    else:                        # comparison: WEL cells, rate split in proportion to Kh * thickness
        tk = kh[lays] * dz
        w = [((k, ic, ic), rate * tk[i] / tk.sum()) for i, k in enumerate(lays)]
        if schedule == "A":
            per = {}
            for c in range(ncyc):
                per[2 * c] = w
                per[2 * c + 1] = []
        else:
            per = {0: w}
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=per, pname="WELL")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", saverecord=[("HEAD", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="trans", save_flows=True)
    if ims_default == "closure":
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=500)
    elif ims_default:
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims")
    else:
        # TVD makes the transport matrix depend on the solution; delta-bar-delta under-relaxation stops the
        # limiter from flip-flopping between outer iterations (it does not change the converged solution)
        kw = t_ims or dict(outer_dvclose=1e-2, inner_dvclose=1e-3, rcloserecord=[1e-2, "strict"],
                           under_relaxation="DBD", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
                           under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=500, **kw)
    sim.register_ims_package(imst, ["trans"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=n, ncol=n, delr=widths, delc=widths, top=TOP, botm=botm,
                            length_units="feet")
    flopy.mf6.ModflowGwtic(gwt, strt=np.ones((nlay, n, n)) * c0[:, None, None])
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    # full dispersion tensor (XT3D, the MF6 default); xt3d_off=True is the simplified formulation
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=AT, ath2=AT, atv=AT, diffc=0.0, xt3d_off=True if xt3d_off else None)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    # edge ring: the cells keep their initial chloride (constant concentration), so the fixed heads keep meaning the
    # hydrostatic pressure of the initial profile.  edge="ssm": TRAP, only the entering water gets the layer's chloride;
    # edge="none": TRAP, nothing (entering water is fresh)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("EDGE", "AUX", "CONCENTRATION")] if edge in ("cnc", "ssm") else None)
    if edge == "cnc":
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[(cid, float(c)) for cid, _, c in chd])
    obs = {"cell_obs.csv": [(f"c{k + 1}", "CONCENTRATION", (k, ic, ic)) for k in lays]}
    flopy.mf6.ModflowUtlobs(gwt, continuous=obs, filename="trans.obs", digits=10)
    if well == "maw":
        kw = dict(flow_package_auxiliary_name="CONCENTRATION") if maw_density else {}
        flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(0, 0.0)], pname="WELL", flow_package_name="WELL",
                                observations={"mwt_obs.csv": [("cwell", "CONCENTRATION", (0,))]}, **kw)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="trans.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans")
    return sim, lays, kh


def first_exceedance(t, c, pumping, limit=LIMIT):
    """First time (d) at which the pumped-water chloride exceeds the limit: linear interpolation between the ends of
    consecutive time steps of the same pumping season; None if never."""
    for i in range(len(t)):
        if pumping[i] and c[i] > limit:
            if i > 0 and pumping[i - 1]:
                return float(t[i - 1] + (limit - c[i - 1]) / (c[i] - c[i - 1]) * (t[i] - t[i - 1]))
            # first step of a season: interpolate from the start of the step (concentration at the season start
            # is taken as the resting-well value at that time)
            t0 = t[i - 1] if i > 0 else 0.0
            c0 = c[i - 1] if i > 0 else 0.0
            if c0 >= limit:
                return float(t0)
            return float(t0 + (limit - c0) / (c[i] - c0) * (t[i] - t0))
    return None


def run(ws, keep=False, **opt):
    ws = Path(ws)
    sim, lays, kh = build(ws, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    el = time.time() - t0
    assert ok, "MF6 failed: " + str(ws)
    schedule = opt.get("schedule", "A")
    ncyc = opt.get("ncyc", NCYC)
    cell = np.genfromtxt(ws / "cell_obs.csv", delimiter=",", names=True)
    t = cell["time"]
    cyc = ON + OFF
    pumping = np.ones(len(t), bool) if schedule == "B" else ((t - 1e-6) % cyc) < ON
    c_mean = np.mean([cell[f"C{k + 1}"] for k in lays], axis=0)
    if opt.get("well", "maw") == "maw":
        cw = np.genfromtxt(ws / "mwt_obs.csv", delimiter=",", names=True)["CWELL"]
        mo = np.genfromtxt(ws / "maw_obs.csv", delimiter=",", names=True)
        qfrac = [float(mo[f"Q{k + 1}"][2] / sum(mo[f"Q{kk + 1}"][2] for kk in lays)) for k in lays]
    else:
        tk = kh[lays]
        cw = sum(cell[f"C{k + 1}"] * tk[i] for i, k in enumerate(lays)) / tk.sum()
        qfrac = list(tk / tk.sum())
    out = {"t_exceed_d": first_exceedance(t, cw, pumping),
           "t_exceed_cellmean_d": first_exceedance(t, c_mean, pumping),
           "c_end_last_pumping_mgL": float(cw[pumping][-1]),
           "cmean_end_last_pumping_mgL": float(c_mean[pumping][-1]),
           "c_max_pumping_mgL": float(cw[pumping].max()),
           "season_end_mgL": [round(float(cw[np.argmin(np.abs(t - (c * cyc + ON)))]), 2) for c in range(ncyc)],
           "season_end_cellmean_mgL": [round(float(c_mean[np.argmin(np.abs(t - (c * cyc + ON)))]), 2) for c in range(ncyc)],
           "year_end_mgL": [round(float(cw[np.argmin(np.abs(t - (c + 1) * cyc))]), 2) for c in range(ncyc)],
           "screen_inflow_fractions_step3": [round(x, 4) for x in qfrac]}
    lst = (ws / "flow.lst").read_text()
    pdis = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    h = flopy.utils.HeadFile(str(ws / "flow.hds")).get_data()
    out["diag"] = {"mf6_seconds": round(el, 1), "flow_max_pct_discrepancy": max(pdis), "head_min_ft": float(h.min()),
                   "head_max_ft": float(h.max())}
    if not keep:
        for p in ws.glob("*"):
            if p.suffix in (".hds", ".ucn", ".cbc", ".bud", ".grb"):
                p.unlink()
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = run(HERE / "run_A", schedule="A")
    b = run(HERE / "run_B", schedule="B")
    ans = {"days_to_250_seasonal": round(a["t_exceed_d"], 1),
           "cl_end_season2_mgL": round(a["season_end_mgL"][1], 1),
           "days_to_250_continuous": None if b["t_exceed_d"] is None else round(b["t_exceed_d"], 1)}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "A": a, "B": b,
                                                       "workflow_seconds": round(time.time() - t0, 1)}, indent=1))
    print(json.dumps(ans), round(time.time() - t0, 1))
