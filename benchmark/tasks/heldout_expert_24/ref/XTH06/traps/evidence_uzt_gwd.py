"""Minimal MF6 evidence (XTH06 T1): with UZT, UZF groundwater seepage (GWD) and groundwater ET (GWET) remove water
but NO solute.

1-row model, 20 cells; a well injects 20 m3/d at 100 mg/L at the west end; the water table reaches land surface
and seeps out (UZF SIMULATE_GWSEEP); optional UZF groundwater ET.
  UZT=True : the GWT mass budget has only WEL in and STORAGE out - nothing leaves with the seepage, so the seepage
             cells concentrate the solute far above 100 mg/L.
  UZT=False: UZF flows go through SSM (unlisted -> outflow at the cell concentration): the solute leaves with the
             seepage and concentrations stay <= 100 mg/L.
Source: src/Model/GroundWaterTransport/gwt-uzt.f90 header ('GWD and GWD-TO-MVR do not seem to be included'),
gwf-uzf.f90 uzf_setup_budobj (no GWD/GWET terms in the UZF budget object), tsp-ssm.f90 (packages with an
advanced transport package are skipped: iatp /= 0).
"""
import os, sys, numpy as np, flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
def run(ws, use_uzt, gwet):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(3650.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-9, linear_acceleration="bicgstab", outer_maximum=500)
    nc = 20
    dis = dict(nlay=1, nrow=1, ncol=nc, delr=10., delc=10., top=10., botm=0.)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=1)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=9.0)
    # inflow at west via WEL (conc 100), cells to the east have land surface at 10: water table near surface -> GWD
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0,0,0), 20.0, 100.0)], auxiliary=["CONC"], pname="WEL-1")
    pkd = [(j, (0,0,j), 1, 0, 0.5, 1.0, 0.05, 0.35, 0.15, 4.0) for j in range(nc)]
    per = [(j, 0.0, 0.003 if gwet else 0.0, 1.0, 0.1, 0.0, 0.0, 0.0) for j in range(nc)]
    flopy.mf6.ModflowGwfuzf(gwf, pname="UZF-1", simulate_gwseep=True, simulate_et=gwet, linear_gwet=gwet,
                            nuzfcells=nc, packagedata=pkd, perioddata={0: per}, ntrailwaves=7, nwavesets=40, save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET","LAST")], printrecord=[("BUDGET","LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8, inner_dvclose=1e-9)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.35)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    if use_uzt:
        flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1","AUX","CONC")])
        flopy.mf6.ModflowGwtuzt(gwt, flow_package_name="UZF-1", packagedata=[(j, 0.0) for j in range(nc)], save_flows=True, print_flows=True)
    else:
        flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1","AUX","CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION","LAST")], printrecord=[("BUDGET","LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        return None, [l for l in buf if "ERROR" in l.upper()][:3]
    c = gwt.output.concentration().get_data()[0,0,:]
    lst = open(os.path.join(ws,"gwt.lst")).read(); i = lst.rfind("MASS BUDGET FOR ENTIRE MODEL")
    blk = [l for l in lst[i:i+3000].splitlines() if "=" in l]
    flst = open(os.path.join(ws,"gwf.lst")).read(); j = flst.rfind("VOLUME BUDGET FOR ENTIRE MODEL")
    fblk = [l for l in flst[j:j+3000].splitlines() if "=" in l]
    return (c, blk, fblk), None
for uzt in (True, False):
    for gwet in (False, True):
        r, e = run(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_uzt", f"uzt{int(uzt)}_et{int(gwet)}"), uzt, gwet)
        print("UZT", uzt, "GWET", gwet)
        if r is None: print("  FAILED", e); continue
        c, blk, fblk = r
        print("  conc:", np.round(c[[0,5,10,15,19]],2))
        print("  GWF:", [l.split()[0]+"="+l.split()[2] for l in fblk if l.split()[0] not in ("TOTAL","IN","PERCENT")][:16])
        print("  GWT:", [l.split()[0]+"="+l.split()[2] for l in blk][:16])
