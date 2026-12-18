"""XSS15: minimal evidence models for the MF6 6.8.1 behaviour the task depends on (one soil column, two models).
Run:  python evidence.py   -> prints the numbers and writes evidence_result.txt
 A. UZT and rejected infiltration: UZF rejects infiltration above VKS. UZT books the rejected water in its budget
    at the infiltration concentration, but the equation it solves takes it out at the concentration of the UZF
    cell. The solute budget of the package does not close and the mass in the soil is wrong: too much stays when
    the rejected water carries solute, and solute is flushed out of the soil when clean water is rejected later.
    Applying only what can infiltrate (min(rate, VKS)) gives the physical result.
 B. A UZT INFILTRATION concentration stays in force for that cell until another value is given; an empty period
    block does not switch it off (unlike the list of a stress package).
 C. UZF: PET is ignored without SIMULATE_ET (no message). SIMULATE_ET alone gives the water-content formulation
    (same numbers as with UNSAT_ETWC).
 D. UZT: by default unsaturated-zone ET takes no solute with it (UZET concentration 0), so the solute stays.
 E. NTRAILWAVES: the default 7 is not converged for drainage with root-zone ET; 15 and more agree.
 F. ET extinction depth below the bottom of the top UZF cell: the top cell only gets the share thickness/EXTDP of
    the PET and the cells below take nothing, so ET is lost (the design keeps the root zone inside the top layer).
 G. ATS: NSTP and TSMULT of an ATS period are ignored; the period starts with DT0 and grows by DTADJ up to DTMAX."""
import sys, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import *  # noqa
import flopy
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)


def column(tag, finf, cinf, vks=0.5, pet=0.0, et=None, nlay=1, extdp=1.0, extwc=0.10, thti=0.10, uzet=None, ntrail=7,
           perlen=1.0, nstp=10, ats=None, reset=None):
    """one column 1 m x 1 m, 10 m thick, water table at 2 m; finf / cinf: one value per stress period."""
    ws = scratch("XSS15", "ev_" + tag)
    nper = len(finf)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6))
    tdis = flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(perlen, nstp, 1.0)] * nper)
    if ats:
        flopy.mf6.ModflowUtlats(tdis, maxats=len(ats), perioddata=ats)
    kw = dict(complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, linear_acceleration="bicgstab")
    ims1 = flopy.mf6.ModflowIms(sim, filename="f.ims", **kw); ims2 = flopy.mf6.ModflowIms(sim, filename="t.ims", **kw)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", newtonoptions="newton", save_flows=True)
    botm = [10.0 - 10.0 * (k + 1) / nlay for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=2, delr=1.0, delc=1.0, top=10.0, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=2.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-6, sy=0.3, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((nlay - 1, 0, 1), 2.0)])
    pk = [(k, (k, 0, 0), 1 if k == 0 else 0, k + 1 if k < nlay - 1 else -1, 0.01, vks, 0.05, 0.35, thti, 3.5) for k in range(nlay)]
    pd = {i: [(0, finf[i], pet, extdp, extwc, -1.1, -75.0, 1.0)] for i in range(nper)}
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=nlay, ntrailwaves=ntrail, nwavesets=300, packagedata=pk, perioddata=pd, pname="uzf",
                            save_flows=True, budget_filerecord="f.uzf.bud", wc_filerecord="f.uzf.wc", **(et or {}))
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="f.cbc", saverecord=[("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t", save_flows=True)
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=2, delr=1.0, delc=1.0, top=10.0, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt); flopy.mf6.ModflowGwtmst(gwt, porosity=0.3); flopy.mf6.ModflowGwtssm(gwt)
    upd = {}
    last = None
    for i in range(nper):
        if reset == "never" and i > 0:
            continue
        if reset == "empty_block" and i > 0:
            upd[i] = []
            continue
        if cinf[i] != last:
            upd[i] = [(0, "INFILTRATION", cinf[i])]; last = cinf[i]
    if uzet is not None:
        upd[0] = upd.get(0, []) + [(0, "UZET", uzet)]
    flopy.mf6.ModflowGwtuzt(gwt, pname="uzt", flow_package_name="uzf", packagedata=[(k, 0.0) for k in range(nlay)],
                            uztperioddata=upd, save_flows=True, budget_filerecord="t.uzt.bud", concentration_filerecord="t.uzt.ucn")
    flopy.mf6.ModflowGwtoc(gwt, budget_filerecord="t.cbc", concentration_filerecord="t.ucn", saverecord=[("BUDGET", "ALL"), ("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgmnamea="f", exgmnameb="t")
    sim.register_ims_package(ims1, ["f"]); sim.register_ims_package(ims2, ["t"])
    sim.write_simulation(silent=True)
    if reset == "empty_block":                      # flopy does not write empty blocks for this package: add them by hand
        f = ws / "t.uzt"; txt = f.read_text()
        for i in range(1, nper):
            if f"BEGIN period  {i + 1}" not in txt and f"BEGIN period {i + 1}" not in txt:
                txt += f"\nBEGIN period {i + 1}\nEND period {i + 1}\n"
        f.write_text(txt)
    run_mf6(ws)
    ub = flopy.utils.CellBudgetFile(str(ws / "f.uzf.bud"), precision="double")
    tb = flopy.utils.CellBudgetFile(str(ws / "t.uzt.bud"), precision="double")
    t = np.array(ub.get_times()); dts = np.diff(np.concatenate([[0.0], t]))
    o = {"times": t, "dts": dts}
    for bud, pre in ((ub, "W:"), (tb, "M:")):
        for name in [n.decode().strip() for n in bud.get_unique_record_names()]:
            if name in ("AUXILIARY", "FLOW-JA-FACE"):
                continue
            recs = bud.get_data(text=name)
            o[pre + name] = float(sum(np.sum(r["q"]) * d for r, d in zip(recs, dts)))
            o[pre + name + ":per"] = [float(sum(np.sum(r["q"]) * d for r, d, tt in zip(recs, dts, t) if i * perlen < tt <= (i + 1) * perlen + 1e-9))
                                      for i in range(nper)]
    o["c"] = flopy.utils.HeadFile(str(ws / "t.uzt.ucn"), text="CONCENTRATION").get_alldata()[-1].ravel()[:nlay]
    return o


r = lambda x: round(float(x), 3)
say("A. VKS 0.5 m/d, column 1 m2; period 1 (1 d): 1.0 m/d applied with 100 g/m3; period 2 (1 d): 1.0 m/d of clean water")
a = column("a1", [1.0, 1.0], [100.0, 0.0])
say(f"   MF6 rejects : water infiltrated {r(a['W:INFILTRATION'] + a['W:REJ-INF'])} m3 (applied 2.0, rejected {r(-a['W:REJ-INF'])});"
    f" UZT budget: INFILTRATION {r(a['M:INFILTRATION'])} g, REJ-INF {r(a['M:REJ-INF'])} g -> expected in the soil 50 g")
say(f"                 mass really in the column (storage + passed to groundwater): after period 1 "
    f"{r(-a['M:STORAGE:per'][0] - a['M:GWF:per'][0])} g, after period 2 {r(-a['M:STORAGE'] - a['M:GWF'])} g"
    f"   (period 2 removed {r(-a['M:STORAGE:per'][1] - a['M:GWF:per'][1])} g with rejected clean water)")
b = column("a2", [0.5, 0.5], [100.0, 0.0])
say(f"   capped by hand (0.5 m/d applied): INFILTRATION {r(b['M:INFILTRATION'])} g, REJ-INF {r(b['M:REJ-INF'])} g, "
    f"mass in the column after period 1 {r(-b['M:STORAGE:per'][0] - b['M:GWF:per'][0])} g, after period 2 {r(-b['M:STORAGE'] - b['M:GWF'])} g")

say("B. 0.1 m/d infiltration in three periods; UZT INFILTRATION 100 g/m3 given in period 1 only")
for mode, txt in (("never", "no later UZT block      "), ("empty_block", "empty blocks in 2 and 3 "), (None, "INFILTRATION 0 in period 2")):
    c = column("b", [0.1, 0.1, 0.1], [100.0, 0.0, 0.0], reset=mode)
    say(f"   {txt}: mass entering per period (g) = {[r(x) for x in c['M:INFILTRATION:per']]}")

say("C. no infiltration, PET 5 mm/d, initial water content 0.20, extinction water content 0.10, 2 d")
for et, txt in ((None, "no ET keyword            "), ({"simulate_et": True}, "SIMULATE_ET              "),
                ({"simulate_et": True, "unsat_etwc": True}, "SIMULATE_ET + UNSAT_ETWC ")):
    c = column("c", [0.0, 0.0], [0.0, 0.0], pet=0.005, thti=0.20, et=et)
    say(f"   {txt}: unsaturated-zone ET = {r(-c.get('W:UZET', 0.0) * 1000)} mm")

say("D. 0.01 m/d with 100 g/m3 for 1 d, then 1 d without; PET 5 mm/d, SIMULATE_ET")
for uz, txt in ((None, "UZET not given (default 0)"), (1e30, "UZET 1e30 (ET takes solute)")):
    c = column("d", [0.01, 0.0], [100.0, 0.0], pet=0.005, thti=0.20, et={"simulate_et": True}, uzet=uz)
    say(f"   {txt}: solute removed by ET = {r(-c.get('M:UZET', 0.0))} g of {r(c['M:INFILTRATION'])} g")

say("E. 20 mm/d for 2 d then 28 d without rain, PET 4 mm/d, root zone 1 m, initial water content 0.12 (30 one-day periods)")
for nt in (3, 7, 15, 30, 60):
    c = column("e", [0.02] * 2 + [0.0] * 28, [0.0] * 30, pet=0.004, thti=0.12, et={"simulate_et": True}, ntrail=nt, nstp=1, vks=0.2)
    say(f"   NTRAILWAVES {nt:2d}: ET {r(-c['W:UZET'] * 1000):8.3f} mm, recharge {r(-c['W:GWF'] * 1000):8.3f} mm")

say("F. as C with SIMULATE_ET, 2 d, PET 5 mm/d; top UZF cell 2 m thick (5 layers of 2 m) or 10 m thick (1 layer)")
for nl, ex in ((1, 1.0), (5, 1.0), (1, 3.0), (5, 3.0)):
    c = column("f", [0.0, 0.0], [0.0, 0.0], pet=0.005, thti=0.20, et={"simulate_et": True}, nlay=nl, extdp=ex)
    say(f"   {nl} layer(s), EXTDP {ex} m: ET = {r(-c['W:UZET'] * 1000)} mm")

say("G. one period of 1 d with NSTP 10; ATS record for it: DT0 0.02, DTMIN 1e-5, DTMAX 0.5, DTADJ 2, DTFAILADJ 5")
c = column("g", [0.1], [0.0], ats=[(0, 0.02, 1.0e-5, 0.5, 2.0, 5.0)])
say("   time-step lengths used:", [round(float(x), 4) for x in c["dts"]])
(Path(__file__).parent / "evidence_result.txt").write_text("\n".join(OUT) + "\n")
for d in (DRAFT / "scratch" / "XSS15").glob("ev_*"):
    clean_binaries(d)
