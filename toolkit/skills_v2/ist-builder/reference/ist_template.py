"""Verified GWF + GWT dual-domain (IST) and mass-source (SRC) template (MF6 6.8.1, flopy 3.11.0).
Copy and edit; do not import. Units: meters, DAYS, grams (C in g/m3 = mg/L, SRC rate in g/d).

Modes (see SKILL.md section 1):
  "pulse"      1D column, mobile-immobile (IST) mass transfer, 10-d pulse -> early peak + long tail
  "sorbdecay"  1D column, step input, linear sorption + first-order decay in BOTH domains
  "backdiff"   1D column fully contaminated (mobile AND immobile), flushed with clean water
  "kinetic"    1D column, rate-limited (first-order kinetic) sorption written as an IST domain
  "src"        2D aquifer (dry vadose layer 1 over confined layer 2), SRC point mass source
  "compare"    three 1D simulations in WS/src, WS/cnc, WS/ssm: SRC vs CNC vs WEL+SSM injection
--variant reproduces a pitfall (details.md) for the selftest negative controls; leave it at "none".

Run:  python ist_template.py --mode pulse --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

SIM, GWF, GWT = "sim", "flow", "trans"

# ---------------------------------------------------------------- 1D column (pulse, sorbdecay, backdiff, kinetic)
NCOL, DELR = 200, 0.1            # m: 20 m column, 1 m2 cross-section (DELC 1, 1 m thick)
Q_IN = 0.1                       # m3/d inflow at column 0 (WEL, flux inlet) = Darcy flux 0.1 m/d
K = 10.0                         # m/d
# Porosity split. State the BULK porosities (pore volume per CELL volume), then convert:
THETA_M = 0.2                    # mobile pore volume per cell volume
THETA_IM = 0.1                   # immobile pore volume per cell volume (total porosity 0.3)
VOLFRAC = 0.4                    # fraction of the cell volume that is the immobile domain (P2: must be < 1)
# PITFALL (P1): MST porosity is per MOBILE-DOMAIN volume and IST porosity per IMMOBILE-DOMAIN volume.
MST_POR = THETA_M / (1.0 - VOLFRAC)    # 0.3333
IST_POR = THETA_IM / VOLFRAC           # 0.25
ZETAIM = 0.005                   # 1/d, transfer coefficient per CELL volume (vG&W alpha; P3: not 1/s, not alpha/theta_im)
ALPHA_L, ALPHA_TH, DIFFC = 0.1, 0.01, 0.0   # m, m, m2/d
C0, T_PULSE = 1.0, 10.0          # g/m3, d
PERLEN = {"pulse": 200.0, "sorbdecay": 200.0, "backdiff": 200.0, "kinetic": 150.0}
DT = 0.1                         # d  (Courant v*dt/dx = 0.5*0.1/0.1 = 0.5)
RHOB, KD = 1600.0, 1.0e-4        # kg/m3 (per DOMAIN volume, P5), m3/kg (0.1 L/kg)
LAM_M, LAMS_M = 0.01, 0.005      # 1/d mobile aqueous / sorbed decay
LAM_IM, LAMS_IM = 0.02, 0.01     # 1/d immobile aqueous / sorbed decay (IST has its OWN rates, P4)
# kinetic: all sorption rate-limited, s' = K_KIN*(KD*C - s): an IST domain with capacity RHOB*KD
THETA_K, K_KIN, VF_KIN = 0.25, 0.05, 0.2    # mobile bulk porosity, 1/d, volfrac of the "sorbed domain"

# ---------------------------------------------------------------- 2D SRC aquifer
S_NROW, S_NCOL, S_DX, S_DY = 61, 101, 1.0, 0.5     # 101 m x 30.5 m
S_TOP, S_BOT1, S_BOT2 = 12.0, 10.0, 0.0            # layer 1 = vadose zone (dry), layer 2 = aquifer (b = 10 m)
S_Q, S_POR = 0.1, 0.25                             # m/d Darcy flux along +x, porosity
S_AL, S_AT = 1.0, 0.1                              # m
S_MDOT = 1000.0                                    # g/d  (a "spill of 1 kg/d"; 1 kg = 1000 g, C in g/m3)
S_SRC_RC = (S_NROW // 2, 20)                       # source row, column -> x = 20.5 m, y = 15.25 m
S_PERLEN, S_NSTP = 100.0, 200

# ---------------------------------------------------------------- compare (1D, 50 m, source at x = 10.25 m)
X_NCOL, X_DX, X_POR, X_Q = 100, 0.5, 0.25, 0.1
X_MDOT, X_PERLEN, X_NSTP, X_J = 1.0, 100.0, 200, 20
X_QINJ = 0.01                                       # m3/d injection for the WEL+SSM variant (C = MDOT/QINJ)


def _sim(ws: Path, exe: str, perioddata):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(perioddata), perioddata=perioddata)
    return sim


def _gwf(sim, dis: dict, icelltype=0):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    # PITFALL (gwt-builder P10): create the flow IMS before the transport IMS.
    # tight closure: with the default SIMPLE dvclose the src mode (dry layer 1) had a -0.81 % flow discrepancy
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="SIMPLE", outer_dvclose=1e-6,
                               inner_dvclose=1e-8, rcloserecord=[1e-6, "STRICT"])
    sim.register_ims_package(ims, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    return gwf


def _gwt(sim, dis: dict):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWT}.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                               outer_dvclose=1e-8, inner_dvclose=1e-10)
    sim.register_ims_package(ims, [GWT])
    flopy.mf6.ModflowGwtdis(gwt, **dis)          # same DIS as GWF (gwt-builder P7)
    return gwt


def _oc(gwf, gwt):
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    # CONCENTRATION ALL also sets how often the immobile file (cim_filerecord) is written.
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])


# ================================================================ 1D column modes
def build_column(ws: Path, exe: str, mode: str, variant: str = "none") -> flopy.mf6.MFSimulation:
    perlen = PERLEN[mode]
    if mode == "pulse":
        per = [(T_PULSE, int(round(T_PULSE / DT)), 1.0), (perlen - T_PULSE, int(round((perlen - T_PULSE) / DT)), 1.0)]
        cin = {0: C0, 1: 0.0}
    else:
        per = [(perlen, int(round(perlen / DT)), 1.0)]
        cin = {0: 0.0 if mode == "backdiff" else C0}
    sim = _sim(ws, exe, per)
    dis = dict(nlay=1, nrow=1, ncol=NCOL, delr=DELR, delc=1.0, top=1.0, botm=0.0)
    gwf = _gwf(sim, dis)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
    # Flux inlet: WEL inflow carrying C (aux + SSM); outlet: CHD in the last column.
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={k: [[(0, 0, 0), Q_IN, c]] for k, c in cin.items()},
                            auxiliary=["CONCENTRATION"], pname="WEL-1")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, NCOL - 1), 1.0]], pname="CHD-1")

    gwt = _gwt(sim, dis)
    mst_por, ist_por, zeta, volfrac = MST_POR, IST_POR, ZETAIM, VOLFRAC
    if variant == "bulk_porosity":           # P1: bulk porosities typed into MST/IST
        mst_por, ist_por = THETA_M, THETA_IM
    if variant == "zeta_seconds":            # P3: 0.005 1/d given as 0.005/86400 (a "1/s" value not converted)
        zeta = ZETAIM / 86400.0
    if variant == "zeta_k":                  # P3: the immobile relaxation rate alpha/theta_im typed as zetaim
        zeta = ZETAIM / THETA_IM
    mst, ist = {}, {}
    if mode == "kinetic":
        # s' = K_KIN (KD C - s)  <=>  IST domain with Cim = s/KD, capacity RHOB*KD (per cell), zetaim = K_KIN*RHOB*KD
        volfrac = VF_KIN
        mst_por = THETA_K / (1.0 - volfrac)
        ist_por = RHOB * KD / volfrac        # 0.8: a "porosity" of the sorption sites, not water
        zeta = K_KIN * RHOB * KD
    if mode == "sorbdecay":
        # PITFALL (P5): bulk_density is per DOMAIN volume: pass the aquifer rho_b to BOTH packages.
        # PITFALL (P4, P15, P16): IST sorption and decay are separate from MST; both packages must switch
        # them on, IST needs its own decay AND decay_sorbed arrays (decay_sorbed even without sorption).
        mst = dict(sorption="linear", bulk_density=RHOB, distcoef=KD,
                   first_order_decay=True, decay=LAM_M, decay_sorbed=LAMS_M)
        ist = dict(sorption="linear", bulk_density=RHOB, distcoef=KD,
                   first_order_decay=True, decay=LAM_IM, decay_sorbed=LAMS_IM)
        if variant == "rho_split":           # P5: rho_b pre-multiplied by the domain fractions
            mst["bulk_density"], ist["bulk_density"] = RHOB * (1 - VOLFRAC), RHOB * VOLFRAC
        if variant == "ist_decay0":          # P4: IST decay switched on only to satisfy MF6, rates 0
            ist.update(decay=0.0, decay_sorbed=0.0)
    strt = 0.0
    if mode == "backdiff":
        strt = C0
        # PITFALL (P6): GWT IC sets the MOBILE domain only; the immobile start is IST cim (default 0).
        if variant != "no_cim":
            ist["cim"] = C0
    flopy.mf6.ModflowGwtic(gwt, strt=strt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=mst_por, **mst)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
    # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
    # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, ath1=ALPHA_TH, diffc=DIFFC)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION")])
    # PITFALL (P7): the .ucn holds the MOBILE concentration only; cim_filerecord writes the immobile one.
    # budgetcsv_filerecord: the IST budget (immobile storage, decay); its binary budget file stays empty (P8).
    flopy.mf6.ModflowGwtist(gwt, save_flows=True, porosity=ist_por, volfrac=volfrac, zetaim=zeta,
                            cim_filerecord=f"{GWT}.cim", budgetcsv_filerecord=f"{GWT}.ist.csv",
                            cimprintrecord=None, pname="IST-1", **ist)
    _oc(gwf, gwt)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


# ================================================================ SRC point source
def build_src(ws: Path, exe: str, variant: str = "none") -> flopy.mf6.MFSimulation:
    sim = _sim(ws, exe, [(S_PERLEN, S_NSTP, 1.0)])
    dis = dict(nlay=2, nrow=S_NROW, ncol=S_NCOL, delr=S_DX, delc=S_DY, top=S_TOP, botm=[S_BOT1, S_BOT2])
    gwf = _gwf(sim, dis)
    k = S_Q / 0.01                           # hydraulic gradient 0.01
    h_left = 6.0
    h_right = h_left - 0.01 * S_DX * (S_NCOL - 1)
    flopy.mf6.ModflowGwfic(gwf, strt=h_left)
    # layer 1 convertible and above the water table (dry, inactive for GWT); layer 2 confined, T = k*10 m
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=k, save_specific_discharge=True, save_saturation=True)
    chd = [[(1, i, 0), h_left] for i in range(S_NROW)] + [[(1, i, S_NCOL - 1), h_right] for i in range(S_NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")

    gwt = _gwt(sim, dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=S_POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
    # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
    # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
    flopy.mf6.ModflowGwtdsp(gwt, alh=S_AL, ath1=S_AT, diffc=0.0)
    flopy.mf6.ModflowGwtssm(gwt)               # CHD inflow at C = 0 (no aux needed)
    r, c = S_SRC_RC
    # PITFALL (P9): smassrate is MASS per time (g/d when C is g/m3), never a concentration.
    rate = S_MDOT / 1000.0 if variant == "kg" else S_MDOT        # "kg": 1 kg/d typed as 1 (P9)
    # PITFALL (P10): SRC puts mass in the cell with no water; the flow field dilutes it.
    # PITFALL (P14): an SRC cell above the water table (dry) takes no mass under Picard (standard)
    # flow: put it in the saturated layer, or set highest_saturated=True.
    lay = 0 if variant in ("dry_src", "highest_saturated") else 1
    # PITFALL (P11): SRC has no concentration column; an aux only acts through auxmultname (a multiplier).
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[[(lay, r, c), rate]], pname="SRC-1",
                            highest_saturated=variant == "highest_saturated",
                            save_flows=True, print_flows=False)
    _oc(gwf, gwt)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


# ================================================================ SRC vs CNC vs WEL+SSM
def build_compare(ws: Path, exe: str, kind: str, variant: str = "none") -> flopy.mf6.MFSimulation:
    # PITFALL (P12): the three give different mass fluxes for the same intent; (P13) a CNC cell's content
    # is outside the budget, so leave CNC cells out of any mass inventory.
    sim = _sim(ws, exe, [(X_PERLEN, X_NSTP, 1.0)])
    dis = dict(nlay=1, nrow=1, ncol=X_NCOL, delr=X_DX, delc=1.0, top=1.0, botm=0.0)
    gwf = _gwf(sim, dis)
    q = 0.0 if variant == "noflow" else X_Q
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
    wel = [[(0, 0, 0), q, 0.0]] if q > 0 else []
    if kind == "ssm":   # the same mass rate as water: X_QINJ m3/d at C = X_MDOT / X_QINJ (adds water)
        wel.append([(0, 0, X_J), X_QINJ, X_MDOT / X_QINJ])
    if wel:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="WEL-1")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, X_NCOL - 1), 1.0]], pname="CHD-1")
    gwt = _gwt(sim, dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=X_POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
    # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
    # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
    flopy.mf6.ModflowGwtdsp(gwt, alh=0.5, ath1=0.05, diffc=0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION")] if wel else None)
    if kind == "src":
        flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[[(0, 0, X_J), X_MDOT]], pname="SRC-1", save_flows=True)
    if kind == "cnc":   # "the source cell is at C = MDOT/q": the mass flux is whatever flow and dispersion take
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(0, 0, X_J), X_MDOT / X_Q]], pname="CNC-1")
    _oc(gwf, gwt)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def _run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


def _lst_cum(lst: Path, term: str) -> float:
    """Net cumulative mass (IN - OUT) of `term` in the last model budget table of a GWT .lst."""
    txt = lst.read_text(errors="replace")
    blk = txt[txt.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    tin = tout = 0.0
    part = "IN"
    for line in blk.splitlines():
        s = line.strip()
        if s.startswith("OUT:"):
            part = "OUT"
        if s.startswith(term + " ="):
            v = float(s.split("=")[1].split()[0])
            tin, tout = (tin + v, tout) if part == "IN" else (tin, tout + v)
        if "PERCENT DISCREPANCY" in s:
            break
    return tin - tout


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="pulse", choices=["pulse", "sorbdecay", "backdiff", "kinetic", "src", "compare"])
    ap.add_argument("--ws", default="ist_ws")
    ap.add_argument("--exe", default="mf6")
    ap.add_argument("--variant", default="none",
                    choices=["none", "bulk_porosity", "zeta_seconds", "zeta_k", "rho_split", "ist_decay0", "no_cim",
                             "kg", "dry_src", "highest_saturated", "noflow"],
                    help="reproduce a pitfall (details.md); 'none' for real use")
    a = ap.parse_args()
    ws = Path(a.ws)
    if a.mode == "compare":
        out = []
        for kind in ("src", "cnc", "ssm"):
            _run(build_compare(ws / kind, a.exe, kind, a.variant))
            c = flopy.utils.HeadFile(str(ws / kind / f"{GWT}.ucn"), text="CONCENTRATION").get_data()[0, 0]
            term = {"src": "SRC", "cnc": "CNC", "ssm": "WEL"}[kind]
            out.append(f"{kind}: mass in={_lst_cum(ws / kind / f'{GWT}.lst', term):.4g} g "
                       f"C(x+10m)={c[X_J + 20]:.4g} C(x-5m)={c[X_J - 10]:.4g}")
        print(f"mode=compare variant={a.variant}  " + "  ".join(out))
        return
    if a.mode == "src":
        _run(build_src(ws, a.exe, a.variant))
        c = flopy.utils.HeadFile(str(ws / f"{GWT}.ucn"), text="CONCENTRATION").get_data()
        r, j = S_SRC_RC
        m = _lst_cum(ws / f"{GWT}.lst", "SRC")
        print(f"mode=src variant={a.variant}  SRC mass in={m:.6g} g (rate x time {S_MDOT * S_PERLEN:.6g})  "
              f"C(+10 m)={c[1, r, j + 10]:.4f}  C(+20 m)={c[1, r, j + 20]:.4f} g/m3")
        return
    _run(build_column(ws, a.exe, a.mode, a.variant))
    ucn = flopy.utils.HeadFile(str(ws / f"{GWT}.ucn"), text="CONCENTRATION")
    cim = flopy.utils.HeadFile(str(ws / f"{GWT}.cim"), text="CIM")
    t = np.array(ucn.get_times())
    j = int(round(10.0 / DELR))                                     # x = 10.05 m
    bt = ucn.get_alldata()[:, 0, 0, j]
    cm, ci = ucn.get_alldata()[-1, 0, 0], cim.get_alldata()[-1, 0, 0]
    thm = MST_POR * (1 - VOLFRAC) if a.mode != "kinetic" else THETA_K
    thi = IST_POR * VOLFRAC if a.mode != "kinetic" else RHOB * KD
    frac = (thi * ci.sum()) / (thm * cm.sum() + thi * ci.sum() + 1e-300)
    print(f"mode={a.mode} variant={a.variant}  C(10 m): peak={bt.max():.4f} at t={t[bt.argmax()]:.2f} d  "
          f"C(t_end)={bt[-1]:.4g}  immobile share of aqueous mass at t_end={frac:.3f}")


if __name__ == "__main__":
    main()
