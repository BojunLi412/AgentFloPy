"""Verified variable-density template: GWF + BUY (+ VSC) coupled to GWT or GWE (MF6 6.8.1, flopy 3.11).
Copy and edit; do not import (the self-test and SKILL.md experiments do import it and patch the constants).

One simulation, GWF + one transport model, one IMS each, one GWF-GWT (or GWF-GWE) exchange.
Units: meters and DAYS. Concentration in kg/m3 (= g/L; seawater 35 kg/m3 TDS), density in kg/m3.
Equation of state: rho = DENSEREF + DRHODC * (C - CRHOREF)   (seawater: 1000 + 0.7 * 35 = 1024.5)

Modes (see SKILL.md decision table):
  "henry"    Henry (1964) seawater-intrusion benchmark, standard case a = 0.2637, b = 0.1 (80 x 40 cells,
             2 m x 1 m), fresh inflow on the left, sea (GHB at the face, head = sea level, C = 35) on the right
             -> toe of the 0.5 isochlor on the base: 1.401 m vs published 1.371-1.393
  "wedge"    steady saltwater wedge in a confined coastal aquifer (top at sea level), fresh inflow Q
             from the land side, sea floor offshore -> toe 74.2 m vs Glover (1959) 97.0 m sharp,
             69.0 m with the Pool & Carrera (2011) mixing factor (SKILL.md P9)
  "convect"  free convection: dense water on top of fresh water in a closed box (Horton-Rogers-Lapwood),
             Ra = K (drho/rho0) H / (n D). Ra < 4 pi^2 stays diffusive (Sherwood 1), above convects
             (Ra = 100: Sherwood 2.651, Kimura et al. 1986; this 40 x 80 grid gives 2.829, P9). --ra sets Ra.
  "vsc"      1D column, 50 C water injected into a 10 C aquifer, GWE + VSC (Voss nonlinear viscosity);
             --no-vsc runs the same model without VSC: Q/Q_novsc = 0.77 cold, 1.84 hot (2.4x change, P12).

Run:  python buy_template.py --mode henry --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

SIM, GWF, GWT, GWE = "sim", "flow", "trans", "heat"

# ---------------------------------------------------------------- fluid (kg/m3, kg/m/s)
DENSEREF = 1000.0                # kg/m3, fresh water
C_SEA = 35.0                     # kg/m3 TDS. PITFALL (P1): C in mg/L (35000) needs DRHODC = 7e-4, not 0.7
DRHODC = 0.7                     # (kg/m3)/(kg/m3) = (1024.5-1000)/35. Normalized C (0..1): DRHODC = 24.5
CRHOREF = 0.0                    # reference concentration of the EOS

# ---------------------------------------------------------------- henry (MF6 example ex-gwt-henry-a)
HENRY = dict(L=2.0, H=1.0, ncol=80, nlay=40, k=864.0, n=0.35,
             q_in=5.7024,        # m3/d per 1 m width  -> Henry a = q/(K H drho/rho0) = 0.264
             # PITFALL (diffc): MF6 GWT multiplies DIFFC by porosity. Henry b = n*diffc/q = 0.1 needs
             # diffc = 0.57024/0.35 = 1.629257 m2/d. The MF6 example's 0.57024 is b = 0.035 (toe 1.18, not 1.40).
             diffc=1.629257,
             drhodc=25.0 / 35.0,  # Henry's rho_sea = 1025 kg/m3 (a = 0.2637); 0.7 (1024.5) moves the toe +1 %
             perlen=0.5, nstp=500)
# ---------------------------------------------------------------- wedge (Glover 1959)
WEDGE = dict(B=20.0,             # aquifer thickness below sea level (top at z = 0 = sea level), m
             L_land=200.0, L_sea=20.0, dx=2.0, dz=0.5,
             k=10.0, n=0.3, q_in=0.5,  # m/d, -, m2/d fresh discharge per m of coast
             alpha_l=0.1, alpha_t=0.01, diffc=1e-4,
             perlen=5475.0, nstp=548)     # steady by ~4000 d (toe 74.23 m at 4560 d, 74.25 at 7300 d)
# ---------------------------------------------------------------- convect (Horton-Rogers-Lapwood)
CONVECT = dict(H=1.0, L=2.0, nlay=40, ncol=80, n=0.1, diffc=0.01, ra=100.0, perlen=200.0, nstp=200)
# ---------------------------------------------------------------- vsc (Voss 1984 viscosity of water)
VSC = dict(ncol=50, dx=1.0, k=10.0, n=0.25, h_left=1.0, h_right=0.0, t_amb=10.0, t_in=50.0,
           viscref=1.002e-3,     # kg/m/s at CVISCREF = 20 C. K given at 20 C.
           cviscref=20.0, a2=10.0, a3=248.37, a4=133.15,
           rho_s=2650.0, c_s=880.0, c_w=4184.0, ktw=0.58 * 86400, kts=2.5 * 86400,
           alpha_l=0.5, perlen=365.0, nstp=365)


def ims(sim, name, complexity="MODERATE"):
    # PITFALL (P8): rclose must be small against cell flows. SIMPLE defaults on the Henry flow model: toe 0.963
    # instead of 1.401 and a 200 % budget error with Normal termination. PITFALL (P16): GWT with TVD is
    # asymmetric -> BICGSTAB (CG is a loud error). These settings gave 0 % budgets in every mode.
    return flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", complexity=complexity,
                                outer_dvclose=1e-8, outer_maximum=200, inner_dvclose=1e-9,
                                inner_maximum=300, rcloserecord=1e-6,
                                linear_acceleration="BICGSTAB")


def add_buy(gwf, species_model: str = GWT, aux: str = "CONCENTRATION", **kw):
    # PITFALL (P15/P2): modelname MUST be the GWT (or GWE) model coupled by a GWF-GWT exchange in THIS simulation
    # (a wrong name or a flow-only/FMI run is a loud error; dropping BUY instead silently removes all density).
    # PITFALL (P4): auxspeciesname is the aux column BUY reads on GHB/RIV/DRN for the boundary density; a GHB
    # without it (or aux DENSITY) is treated as FRESH water -> no seawater enters.
    # PITFALL (P1): DRHODC is per concentration unit: 0.7 for kg/m3, 7e-4 for mg/L, 24.5 for C in 0..1.
    pd = [(0, kw.get("drhodc", DRHODC), kw.get("crhoref", CRHOREF), species_model, aux)]
    return flopy.mf6.ModflowGwfbuy(gwf, denseref=kw.get("denseref", DENSEREF), nrhospecies=1,
                                   packagedata=pd, density_filerecord=f"{GWF}.rho", pname="BUY")


def build(ws: Path, exe: str, mode: str, ra: float | None = None, use_vsc: bool = True) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    p = {"henry": HENRY, "wedge": WEDGE, "convect": CONVECT, "vsc": VSC}[mode]
    # PITFALL (P11): MF6 solves GWF, then GWT, once per step: density lags one step. Keep the buoyancy Courant
    # number (K*drho/rho0/n)*dt/dz <~ 20 (spurious convection in a stable column above ~50).
    # PITFALL (P13): do NOT add solution-group MXITER > 1 to mfsim.nam: on MF6 6.8.1 it creates solute mass.
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(p["perlen"], p["nstp"], 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    # PITFALL: CREATE the GWF IMS before the GWT/GWE IMS (mfsim.nam follows creation order).
    sim.register_ims_package(ims(sim, GWF), [GWF])
    tname = GWE if mode == "vsc" else GWT
    tr = (flopy.mf6.ModflowGwe if mode == "vsc" else flopy.mf6.ModflowGwt)(sim, modelname=tname, save_flows=True)
    sim.register_ims_package(ims(sim, tname), [tname])
    # PITFALL (P2): BUY needs this exchange. FMI (flow read from files) cannot feed density back.
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWE6" if mode == "vsc" else "GWF6-GWT6",
                            exgmnamea=GWF, exgmnameb=tname)
    T = flopy.mf6  # short alias

    if mode == "henry":
        nlay, ncol, dz, dx = p["nlay"], p["ncol"], p["H"] / p["nlay"], p["L"] / p["ncol"]
        botm = [p["H"] - dz * (k + 1) for k in range(nlay)]
        dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=p["H"], botm=botm)
        T.ModflowGwfdis(gwf, **dis)
        T.ModflowGwfic(gwf, strt=p["H"])
        T.ModflowGwfnpf(gwf, icelltype=0, k=p["k"], save_specific_discharge=True)
        add_buy(gwf, drhodc=p["drhodc"])
        # PITFALL (P6): MF6 BUY uses HYDRAULIC heads. The sea boundary is sea level (1.0 m here) at EVERY depth.
        # SEAWAT-style freshwater-equivalent heads h + (rho_s/rho_f - 1)(h - z) put the toe at 0.967 instead of 1.401.
        # PITFALL (P4): the aux CONCENTRATION (name = BUY auxspeciesname) gives the GHB water its density;
        # without it the GHB water is fresh and nothing intrudes. The same aux feeds SSM below.
        # PITFALL (P5): GHB with cond = K dz dy / (0.5 dx) puts the sea on the cell FACE. CHD on the last column
        # puts it at the cell centre with a simulated (not fixed) C there: toe 1.324 instead of 1.401.
        cond = p["k"] * dz * 1.0 / (0.5 * dx)
        ghb = [[(k, 0, ncol - 1), p["H"], cond, C_SEA] for k in range(nlay)]
        T.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["CONCENTRATION"], pname="GHB-1")
        wel = [[(k, 0, 0), p["q_in"] / nlay, 0.0] for k in range(nlay)]
        T.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="WEL-1")
        T.ModflowGwtdis(tr, **dis)
        T.ModflowGwtic(tr, strt=C_SEA)          # MF6 example: aquifer starts full of seawater
        T.ModflowGwtmst(tr, porosity=p["n"])
        T.ModflowGwtadv(tr, scheme="TVD")
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        T.ModflowGwtdsp(tr, diffc=p["diffc"])
        # PITFALL (P3): the sea boundary must be in SSM or its inflow enters at C = 0 (no intrusion).
        T.ModflowGwtssm(tr, sources=[("GHB-1", "AUX", "CONCENTRATION"), ("WEL-1", "AUX", "CONCENTRATION")])

    elif mode == "wedge":
        dx, dz, B = p["dx"], p["dz"], p["B"]
        ncol, nlay = int(round((p["L_sea"] + p["L_land"]) / dx)), int(round(B / dz))
        botm = [-dz * (k + 1) for k in range(nlay)]
        dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm)
        T.ModflowGwfdis(gwf, **dis)
        T.ModflowGwfic(gwf, strt=0.0)
        T.ModflowGwfnpf(gwf, icelltype=0, k=p["k"], save_specific_discharge=True)
        add_buy(gwf)
        # x = 0 (the coastline) is L_sea from the left edge; land to the right. Sea floor = top of the
        # offshore cells: GHB at sea level with the vertical conductance of half a cell.
        nsea = int(round(p["L_sea"] / dx))
        cond = p["k"] * dx * 1.0 / (0.5 * dz)
        ghb = [[(0, 0, j), 0.0, cond, C_SEA] for j in range(nsea)]
        # PITFALL (P6): hydraulic head = sea level (0) at every depth of the offshore face too.
        ghb += [[(k, 0, 0), 0.0, p["k"] * dz / (0.5 * dx), C_SEA] for k in range(1, nlay)]
        T.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["CONCENTRATION"], pname="GHB-1")
        wel = [[(k, 0, ncol - 1), p["q_in"] / nlay, 0.0] for k in range(nlay)]
        T.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="WEL-1")
        T.ModflowGwtdis(tr, **dis)
        T.ModflowGwtic(tr, strt=0.0)          # fresh aquifer; seawater intrudes. PITFALL (P10): steady by ~4000 d
        T.ModflowGwtmst(tr, porosity=p["n"])
        T.ModflowGwtadv(tr, scheme="TVD")
        T.ModflowGwtdsp(tr, alh=p["alpha_l"], ath1=p["alpha_t"], diffc=p["diffc"])
        T.ModflowGwtssm(tr, sources=[("GHB-1", "AUX", "CONCENTRATION"), ("WEL-1", "AUX", "CONCENTRATION")])

    elif mode == "convect":
        ra = p["ra"] if ra is None else ra
        nlay, ncol, H = p["nlay"], p["ncol"], p["H"]
        dz, dx = H / (nlay - 1), p["L"] / ncol     # CNC cell centres (layers 0 and nlay-1) are H apart
        # Ra = K (drho/rho0) H / (n D)  ->  K for the requested Ra
        k = ra * p["n"] * p["diffc"] / (DRHODC * C_SEA / DENSEREF * H)
        top = H + 0.5 * dz
        botm = [top - dz * (i + 1) for i in range(nlay)]
        dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=top, botm=botm)
        T.ModflowGwfdis(gwf, **dis)
        T.ModflowGwfic(gwf, strt=top)
        T.ModflowGwfnpf(gwf, icelltype=0, k=k, save_specific_discharge=True)
        add_buy(gwf)
        # one CHD cell pins the head level of the closed box (net flow through it is ~0)
        T.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), top, C_SEA]], auxiliary=["CONCENTRATION"],
                        pname="CHD-1")
        T.ModflowGwtdis(tr, **dis)
        zc = np.array([top - dz * (i + 0.5) for i in range(nlay)])
        xc = (np.arange(ncol) + 0.5) * dx
        c0 = C_SEA * (zc[:, None] - zc[-1]) / H + 0.01 * C_SEA * np.sin(np.pi * zc[:, None] / H) * np.cos(np.pi * xc[None, :] / H)
        T.ModflowGwtic(tr, strt=np.clip(c0, 0, C_SEA).reshape(nlay, 1, ncol))
        T.ModflowGwtmst(tr, porosity=p["n"])
        T.ModflowGwtadv(tr, scheme="TVD")
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        T.ModflowGwtdsp(tr, diffc=p["diffc"])
        T.ModflowGwtssm(tr, sources=[("CHD-1", "AUX", "CONCENTRATION")])
        cnc = [[(0, 0, j), C_SEA] for j in range(ncol)] + [[(nlay - 1, 0, j), 0.0] for j in range(ncol)]
        T.ModflowGwtcnc(tr, stress_period_data=cnc, pname="CNC-1")

    elif mode == "vsc":
        ncol, dx = p["ncol"], p["dx"]
        dis = dict(nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=1.0, botm=0.0)
        T.ModflowGwfdis(gwf, **dis)
        T.ModflowGwfic(gwf, strt=p["h_left"])
        # PITFALL (P12): K is the conductivity AT CVISCREF. VSC scales it by viscref/mu(T) per cell: set cviscref
        # to the temperature at which K was measured (here K is at 20 C, the aquifer is 10 C: Q -23 % at t = 0).
        T.ModflowGwfnpf(gwf, icelltype=0, k=p["k"], save_specific_discharge=True)
        chd = [[(0, 0, 0), p["h_left"], p["t_in"]], [(0, 0, ncol - 1), p["h_right"], p["t_amb"]]]
        T.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD-1")
        if use_vsc:
            # PITFALL (P12): NONLINEAR (Voss) uses only mu(T)/mu(cviscref), so viscref cancels. LINEAR:
            # mu = viscref + dviscdc (C - cviscref); both in the same unit (kg/m/s). viscref left at its default 1.0
            # with dviscdc 1.923e-6 has no effect; dviscdc 1.923e-3 makes seawater 77x more viscous.
            # modelname / auxspeciesname link the GWE model and the CHD aux column, as in BUY.
            flopy.mf6.ModflowGwfvsc(gwf, viscref=p["viscref"], temperature_species_name="TEMPERATURE",
                                    thermal_formulation="NONLINEAR", thermal_a2=p["a2"], thermal_a3=p["a3"],
                                    thermal_a4=p["a4"], nviscspecies=1,
                                    packagedata=[(0, 0.0, p["cviscref"], GWE, "TEMPERATURE")],
                                    viscosity_filerecord=f"{GWF}.visc", pname="VSC")
        T.ModflowGwedis(tr, **dis)
        T.ModflowGweic(tr, strt=p["t_amb"])
        T.ModflowGweadv(tr, scheme="TVD")
        # PITFALL (P17): alh without ath1 is a loud error that MF6 blames on flow.npf.
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        T.ModflowGwecnd(tr, alh=p["alpha_l"], ath1=0.1 * p["alpha_l"], ktw=p["ktw"], kts=p["kts"])
        T.ModflowGweest(tr, porosity=p["n"], density_water=DENSEREF, heat_capacity_water=p["c_w"],
                        density_solid=p["rho_s"], heat_capacity_solid=p["c_s"])
        T.ModflowGwessm(tr, sources=[("CHD-1", "AUX", "TEMPERATURE")])

    saverec = [("HEAD", "LAST"), ("BUDGET", "LAST")] if mode != "vsc" else [("HEAD", "ALL"), ("BUDGET", "ALL")]
    T.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                   saverecord=saverec, printrecord=[("BUDGET", "ALL")])
    if mode == "vsc":
        T.ModflowGweoc(tr, temperature_filerecord=f"{GWE}.ucn", budget_filerecord=f"{GWE}.cbc",
                       saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "ALL")])
    else:
        T.ModflowGwtoc(tr, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                       saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")],
                       printrecord=[("BUDGET", "ALL")])
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="henry", choices=["henry", "wedge", "convect", "vsc"])
    ap.add_argument("--ra", type=float, help="convect mode: Rayleigh number (default 100)")
    ap.add_argument("--no-vsc", action="store_true", help="vsc mode: same model without VSC")
    ap.add_argument("--ws", default="buy_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode, a.ra, not a.no_vsc)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    name = GWE if a.mode == "vsc" else GWT
    c = sim.get_model(name).output.temperature().get_data() if a.mode == "vsc" else \
        sim.get_model(name).output.concentration().get_data()
    print(f"mode={a.mode}  final {'T' if a.mode == 'vsc' else 'C'}: min={c.min():.4g} max={c.max():.4g}")


if __name__ == "__main__":
    main()
