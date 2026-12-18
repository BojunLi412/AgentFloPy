"""MPK05 reference: seasonal UZF water balance (recharge and ET) over a sloping field with a valley drain."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
IN = 0.0254
NROW, NCOL, D = 15, 25, 50.0
BOT = 0.0
KH = 4.0                          # m/d
SY = 0.30
VKS = 0.35                        # m/d
THTR, THTS, EPS = 0.08, 0.38, 4.5
EXTWC = 0.12
EXTDP = 2.5                       # m
LTR = 0.150 / 365.25              # long-term infiltration 150 mm/yr -> m/d
MONTHS = [30, 31, 30, 31, 31, 30]                     # Apr..Sep
FINF_MM = [95.0, 60.0, 25.0, 10.0, 15.0, 40.0]        # infiltration mm per month
PET_IN = [3.0, 4.6, 6.0, 7.1, 6.3, 4.4]                # PET inches per month
RIV_STAGE = 21.0


def land(j):
    # land surface: 22.0 m at the valley (column 1) rising 0.75 m per column
    return 22.0 + 0.75 * j


def theta_eq(q):
    return THTR + (THTS - THTR) * (q / VKS) ** (1.0 / EPS)


def run(ws, trap=None, nstp_per_month=None, refine=1, nwavesets=40, ntrail=7):
    os.makedirs(ws, exist_ok=True)
    nrow, ncol, d = NROW * refine, NCOL * refine, D / refine
    per = [(1.0, 1, 1.0)]
    for m in MONTHS:
        per.append((float(m), (-nstp_per_month * m) if (nstp_per_month and nstp_per_month < 0) else (nstp_per_month or m), 1.0))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=len(per), perioddata=per)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=200)
    g = flopy.mf6.ModflowGwf(sim, modelname="fld", newtonoptions="")
    xc = (np.arange(ncol) + 0.5) * d                     # distance from valley edge
    top_col = 22.0 + 0.75 * (xc / D - 0.5)
    top = np.tile(top_col, (nrow, 1))
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=KH)
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=SY, ss=1e-5, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(g, strt=top - 2.0)
    # valley stream (first column of 50-m cells): RIV stage 21.0 m, conductance 2000 m2/d per 50 m
    rivc = []
    for i in range(nrow):
        for j in range(refine):
            rivc.append(((0, i, j), RIV_STAGE, 2000.0 / refine / refine, 19.0))
    flopy.mf6.ModflowGwfriv(g, stress_period_data=rivc)
    thti = theta_eq(LTR)
    if trap == "thti_residual":
        thti = THTR
    uz, n = [], 0
    for i in range(nrow):
        for j in range(ncol):
            uz.append((n, (0, i, j), 1, -1, 0.1, VKS, THTR, THTS, thti, EPS))
            n += 1
    pdat = {0: [(k, LTR, 0.0, EXTDP, EXTWC, 0.0, 0.0, 0.0) for k in range(n)]}
    for p, (m, f, e) in enumerate(zip(MONTHS, FINF_MM, PET_IN), start=1):
        finf = f / 1000.0 / m
        pet = e * IN / m
        if trap == "pet_per_day_as_inches":
            pet = e / 1000.0 / m          # treat inches as mm (illustrative unit slip)
        pdat[p] = [(k, finf, pet, EXTDP, EXTWC, 0.0, 0.0, 0.0) for k in range(n)]
    opts = dict(simulate_et=True, unsat_etwc=True, linear_gwet=True)
    if trap == "no_gwet":
        opts.pop("linear_gwet")
    flopy.mf6.ModflowGwfuzf(g, pname="uzf", nuzfcells=n, ntrailwaves=ntrail, nwavesets=nwavesets, packagedata=uz,
                            perioddata=pdat, save_flows=True, budget_filerecord="fld.uzf.cbc", **opts)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="fld.hds", budget_filerecord="fld.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "mf6 failed"
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "fld.cbc"))
    ucb = flopy.utils.CellBudgetFile(os.path.join(ws, "fld.uzf.cbc"))
    kk = cbc.get_kstpkper()
    dts = []
    for (kstp, kper) in kk:
        L, ns = per[kper][0], per[kper][1]
        dts.append(L / ns)
    dts = np.array(dts)
    season = np.array([kper >= 1 for (_, kper) in kk])

    def tot(cb, name):
        if name.encode().rjust(16) not in [r for r in cb.get_unique_record_names()]:
            return 0.0
        vals = np.array([float(np.sum(x["q"])) for x in cb.get_data(text=name)])
        assert len(vals) == len(kk)
        return float(np.sum(vals[season] * dts[season]))

    rch = tot(cbc, "UZF-GWRCH")
    gwet = -tot(cbc, "UZF-GWET")
    uzet = -tot(ucb, "UZET")
    return {"recharge_to_water_table_m3": rch, "total_et_m3": uzet + gwet,
            "_uzet_m3": uzet, "_gwet_m3": gwet, "_thti": thti}


def answer(res):
    return {k: v for k, v in res.items() if not k.startswith("_")}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = run(os.path.join(here, "run"))
    print(res)
    json.dump(answer(res), open(os.path.join(here, "answer.json"), "w"), indent=2)
