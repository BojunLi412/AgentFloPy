"""Verified GWE advanced-package template: SFE, LKE, MWE, UZE (+ MVE) (MF6 6.8.1, flopy 3.11.0).
Copy and edit; do not import.

One simulation: GWF (+ SFR / LAK / MAW / UZF) coupled to GWE (+ SFE / LKE / MWE / UZE) by a
GWF6-GWE6 exchange (the uze mode also has GWT + UZT for the solute-vs-heat timing).
Units: meters, DAYS, joules, kg, deg C. Every energy rate is per DAY: W (J/s) * 86400 -> J/d,
thermal conductivities W/m/C * 86400 -> J/d/m/C (KTW, KTS and the feature ktf alike; P1).

Modes (see SKILL.md decision table):
  "sfe"  5-reach gaining stream (5 rows x 21 columns, 1 layer): INFLOW 5000 m3/d at 8 C, groundwater
         from CHD at 14 C discharges into it; streambed conduction ktf = 1.5 W/m/C over 1 m
         -> steady mixing T_n = (sum Q_i T_i rho c + ktf A/b (T_cell - T_n)) / (rho c Q_out) (check --mixing)
  "mve"  "sfe" + a well pumping 2000 m3/d of groundwater into reach 1 through MVR / MVE
         -> the same mixing check with the FROM-MVR energy (check --mixing)
  "lke"  closed well-mixed lake (90 000 m2, 5 m deep, 450 000 m3) with a 25 C inflow of 5000 m3/d and
         an equal withdrawal, lake starts at 10 C, no lake-aquifer exchange, ktf = 0
         -> T(t) = T_in + (T0 - T_in) exp(-Q t / V) (check --tank 25)
  "mwe"  3 layers (aquifer 10 C / aquitard / aquifer 20 C), one MAW screened in layers 1 and 3
         pumping 500 m3/d -> pumped T = conduction-corrected flow-weighted mean of the cells (check --pumped)
  "uze"  1D column, 10 stacked 5 m UZF cells, water table 7.5 m, finf 0.02 m/d at 20 C into a 10 C
         profile; GWT + UZT (C = 1) in the same run -> heat-front velocity
         finf rho_w c_w / ((theta - thtr) rho_w c_w + (1 - n) rho_s c_s) vs UZT (check --front 10 20 --gwt gwt)

Run:  python gwe_adv_template.py --mode sfe --ws /path/to/ws --exe /path/to/mf6
Check: python skills_v2/tools/check_all.py WS   (+ --pass "gwe_adv:--mixing" etc.)
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

SEC_PER_DAY = 86400.0
# ---------------------------------------------------------------- GWE properties (m, d, J, kg, C)
POROSITY = 0.25
RHO_W, C_W = 1000.0, 4184.0        # kg/m3, J/kg/C
RHO_S, C_S = 2650.0, 880.0         # GRAIN density, J/kg/C (gwe-builder P4)
KTW = 0.58 * SEC_PER_DAY           # J/d/m/C  (0.58 W/m/C)
KTS = 2.5 * SEC_PER_DAY            # J/d/m/C  (2.5 W/m/C)
ALPHA_L, ALPHA_TH = 1.0, 0.1       # m
# PITFALL P6: evaporation from SFE/LKE removes rho_w * LATENT * Q_evap of energy (MF6 6.8.1 default
# 2.4535e6 J/kg, used even when you do not set it) and GWE has NO radiation / sensible-heat input.
# PITFALL P14: LKE/SFE have no atmospheric keywords ("Unknown LKE data keyword: SHORTWAVE"); for an
# observed lake/stream temperature use status CONSTANT + TEMPERATURE (a time series if it varies).
LATENT = 2.453e6                   # J/kg; set it explicitly so the listing shows the value used
# ---------------------------------------------------------------- feature conduction
# PITFALL P1: ktf is J/d/m/C with DAYS (W/m/C * 86400), like KTW/KTS. PITFALL P7: conduction
# = ktf * FLOW-AREA / thickness * (T_cell - T_feature); FLOW-AREA = rwid*rlen (SFR), the connection
# area (LAK), 2*pi*r_w*screen length (MAW). The thickness (rbthcnd / fthk) must be > 0 (P13).
KTF_BED = 1.5 * SEC_PER_DAY        # streambed / lakebed / grout, J/d/m/C
RBTHCND = 1.0                      # m of streambed material that conducts heat (not the SFR rbth)
# ---------------------------------------------------------------- sfe / mve
NROW_S, NCOL_S, DELR_S, DELC_S = 5, 21, 50.0, 100.0
H_S = 13.0                         # CHD head, above the stage -> gaining stream
T_GW, T_IN_S, Q_IN_S = 14.0, 8.0, 5000.0   # groundwater C, stream inflow C, inflow m3/d
Q_MVR = 2000.0                     # mve: well pumping to reach 1, m3/d
# ---------------------------------------------------------------- lke
N_L, D_L = 7, 100.0
LAKE_CELLS = [(i, j) for i in range(2, 5) for j in range(2, 5)]   # 3 x 3 cells = 90 000 m2
LAKE_STAGE, LAKE_BOT = 15.0, 10.0  # m (lake on the model top, 5 m deep)
Q_IN_L, T_IN_L, T0_L = 5000.0, 25.0, 10.0
BEDLEAK_L = 1.0e-9                 # 1/d: ~no lake-aquifer water exchange (closed tank)
KTF_L = 0.0                        # no lakebed conduction here; KTF_BED makes it -2.26 C at 180 d (P1)
# ---------------------------------------------------------------- mwe
T_LAYERS = [10.0, 12.0, 20.0]      # C per layer (aquifer / aquitard / aquifer)
H_LAYERS = [40.0, 38.0, 36.0]      # far-field heads (downward gradient)
Q_MAW, RW = -500.0, 0.1            # m3/d (pumping negative), well RADIUS m
FTHK = 0.1                         # m of grout / filter pack that conducts heat
# ---------------------------------------------------------------- uze
VKS, THTR, THTS, EPS = 1.0, 0.05, 0.35, 3.5
TOP_U, NLAY_U, WT_U = 50.0, 10, 7.5
FINF_U, T_INF_U, T0_U = 0.02, 20.0, 10.0
PERLEN_U, NSTP_U = 1500.0, 300

SIM, GWF, GWE, GWT = "sim", "gwf", "gwe", "gwt"


def theta_eq(finf=FINF_U, vks=VKS, thtr=THTR, thts=THTS, eps=EPS):
    """Brooks-Corey water content carrying finf by gravity drainage."""
    return thtr + (thts - thtr) * (min(finf, vks) / vks) ** (1.0 / eps)


def uze_front_velocity(finf=FINF_U, n=0.35):
    """Heat-front speed in the UZE column (m/d). PITFALL P8: only the MOBILE water (theta - thtr)
    stores heat in UZE; the residual water holds none (tested: exact to 4 digits)."""
    th = theta_eq(finf)
    return finf * RHO_W * C_W / ((th - THTR) * RHO_W * C_W + (1 - n) * RHO_S * C_S)


def _ims(sim, name):
    ims = flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", complexity="MODERATE", outer_maximum=500,
                               outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    return ims


def _gwe_base(sim, dis, strt, sources, porosity=POROSITY, latent=LATENT):
    gwe = flopy.mf6.ModflowGwe(sim, modelname=GWE, save_flows=True)
    sim.register_ims_package(_ims(sim, GWE), [GWE])         # created AFTER the GWF IMS (gwe-builder P13)
    flopy.mf6.ModflowGwedis(gwe, **dis)                     # same DIS as GWF (gwe-builder P8)
    flopy.mf6.ModflowGweic(gwe, strt=strt)                  # aquifer IC only; never reaches a feature (P3)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_TH, ktw=KTW, kts=KTS)
    est = dict(porosity=porosity, density_water=RHO_W, heat_capacity_water=C_W,
               density_solid=RHO_S, heat_capacity_solid=C_S)
    if latent is not None:
        est["latent_heat_vaporization"] = latent
    flopy.mf6.ModflowGweest(gwe, **est)
    # SSM lists the ordinary GWF boundaries (CHD, WEL, GHB ...). SFR/LAK/MAW/UZF are handled by
    # their GWE package; WITHOUT that package their water enters the aquifer at 0 C (P4).
    flopy.mf6.ModflowGwessm(gwe, sources=sources)
    return gwe


def _gwe_oc(gwe):
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"{GWE}.ucn", budget_filerecord=f"{GWE}.cbc",
                           saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])


def _feature_out(pname):
    # PITFALL P5: the feature temperature is NOT in gwe.ucn (except UZE, whose temperature IS the
    # host cell's). Without temperature_filerecord it exists only in the .lst; without
    # budget_filerecord the feature energy balance cannot be checked.
    base = f"{GWE}.{pname.split('-')[0].lower()}"
    return dict(save_flows=True, print_temperature=True, print_flows=True,
                temperature_filerecord=f"{base}.bin", budget_filerecord=f"{base}.cbc")


def build(ws: Path, exe: str, mode: str, ktf_bed: float = KTF_BED, inflow_temp: bool = True,
          feature: bool = True, evap: float = 0.0, lake_strt: float = T0_L) -> flopy.mf6.MFSimulation:
    """ktf_bed / inflow_temp / feature / evap / lake_strt exist for the selftest negative controls."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    per = {"sfe": (20.0, 40), "mve": (20.0, 40), "lke": (180.0, 180), "mwe": (100.0, 50),
           "uze": (PERLEN_U, NSTP_U)}[mode]
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(per[0], per[1], 1.0)])
    newton = mode == "uze"
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True, newtonoptions="NEWTON" if newton else None)
    sim.register_ims_package(_ims(sim, GWF), [GWF])

    if mode in ("sfe", "mve"):
        dis = dict(nlay=1, nrow=NROW_S, ncol=NCOL_S, delr=DELR_S, delc=DELC_S, top=20.0, botm=0.0)
        jc = NCOL_S // 2
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf, strt=H_S)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
        chd = [[(0, i, j), H_S, T_GW] for i in range(NROW_S) for j in (0, NCOL_S - 1)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD-1")
        # reaches N -> S along column jc: rno, cellid, rlen, rwid, rgrd, rtp, rbth, rhk, man, ncon, ustrf, ndv
        pkd = [[n, (0, n, jc), DELC_S, 10.0, 1e-3, 11.0, 1.0, 1.0, 0.035, 1 if n in (0, NROW_S - 1) else 2, 1.0, 0]
               for n in range(NROW_S)]
        cd = [[n] + ([n - 1] if n > 0 else []) + ([-(n + 1)] if n < NROW_S - 1 else []) for n in range(NROW_S)]
        sources = [("CHD-1", "AUX", "TEMPERATURE")]
        if mode == "mve":
            flopy.mf6.ModflowGwfwel(gwf, pname="WEL-1", mover=True, auxiliary=["TEMPERATURE"],
                                    stress_period_data={0: [[(0, 2, 3), -Q_MVR, T_GW]]})
            # PITFALL P12: MVR in GWF needs MVE in GWE (loud; the message says "GWT MVT").
            flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=2, packages=[["WEL-1"], ["SFR-1"]],
                                    perioddata={0: [["WEL-1", 0, "SFR-1", 0, "FACTOR", 1.0]]},
                                    budget_filerecord=f"{GWF}.mvr.cbc")
            sources.append(("WEL-1", "AUX", "TEMPERATURE"))    # extraction leaves at cell T anyway
        flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=NROW_S, packagedata=pkd, connectiondata=cd,
                                perioddata={0: [[0, "INFLOW", Q_IN_S]]}, time_conversion=86400.0,
                                length_conversion=1.0, mover=mode == "mve", save_flows=True,
                                stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.cbc")
        strt = T_GW
    elif mode == "lke":
        dis = dict(nlay=2, nrow=N_L, ncol=N_L, delr=D_L, delc=D_L, top=LAKE_BOT, botm=[5.0, 0.0])
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf, strt=9.0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, sy=0.2, transient={0: True})
        chd = [[(k, i, j), 9.0, T0_L] for k in range(2) for i in range(N_L) for j in (0, N_L - 1)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD-1")
        conn = [[0, n, (0, i, j), "VERTICAL", BEDLEAK_L, 0.0, 0.0, 0.0, 0.0] for n, (i, j) in enumerate(LAKE_CELLS)]
        area = len(LAKE_CELLS) * D_L * D_L
        pd = [[0, "inflow", Q_IN_L], [0, "withdrawal", Q_IN_L - evap * area]]
        if evap:
            pd.append([0, "evaporation", evap])
        flopy.mf6.ModflowGwflak(gwf, pname="LAK-1", nlakes=1, packagedata=[[0, LAKE_STAGE, len(conn)]],
                                connectiondata=conn, perioddata={0: pd}, save_flows=True,
                                stage_filerecord=f"{GWF}.lak.stg", budget_filerecord=f"{GWF}.lak.cbc")
        sources, strt = [("CHD-1", "AUX", "TEMPERATURE")], T0_L
    elif mode == "mwe":
        d0 = [10.0 * 1.4 ** k for k in range(1, 9)]
        dx = np.array(d0[::-1] + [10.0] * 5 + d0)
        n = dx.size
        c = n // 2
        botm = [20.0, 10.0, 0.0]
        dis = dict(nlay=3, nrow=n, ncol=n, delr=dx, delc=dx, top=30.0, botm=botm)
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf, strt=H_LAYERS[1])
        k = np.array([10.0, 0.001, 20.0])[:, None, None] * np.ones((3, n, n))
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, save_specific_discharge=True, save_saturation=True)
        edge = sorted({(L, i, j) for L in range(3) for i in range(n) for j in (0, n - 1)} |
                      {(L, i, j) for L in range(3) for j in range(n) for i in (0, n - 1)})
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[e, H_LAYERS[e[0]], T_LAYERS[e[0]]] for e in edge],
                                auxiliary=["TEMPERATURE"], pname="CHD-1")
        conn = [(0, 0, (0, c, c), 30.0, botm[0], 2.0, 0.5), (0, 1, (2, c, c), botm[1], botm[2], 2.0, 0.5)]
        flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", nmawwells=1, packagedata=[(0, RW, 0.0, H_LAYERS[1], "THIEM", 2)],
                                connectiondata=conn, perioddata={0: [(0, "rate", Q_MAW)]}, save_flows=True,
                                head_filerecord=f"{GWF}.maw.hds", budget_filerecord=f"{GWF}.maw.cbc")
        sources = [("CHD-1", "AUX", "TEMPERATURE")]
        strt = np.array(T_LAYERS)[:, None, None] * np.ones((3, n, n))
    elif mode == "uze":
        botm = list(np.linspace(TOP_U, 0.0, NLAY_U + 1)[1:])
        dis = dict(nlay=NLAY_U, nrow=1, ncol=1, delr=1.0, delc=1.0, top=TOP_U, botm=botm)
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf, strt=WT_U)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0, save_specific_discharge=True, save_saturation=True)
        flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=THTS - THTR, transient={0: True})
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(NLAY_U - 1, 0, 0), WT_U, 1.0e4, 0.0, T0_U]],
                                auxiliary=["CONCENTRATION", "TEMPERATURE"], pname="GHB-1")
        pd = [[k, (k, 0, 0), 1 if k == 0 else 0, k + 1 if k < NLAY_U - 1 else -1, 0.5, VKS, THTR, THTS, THTR, EPS]
              for k in range(NLAY_U)]
        flopy.mf6.ModflowGwfuzf(gwf, pname="UZF-1", nuzfcells=NLAY_U, ntrailwaves=7, nwavesets=40, packagedata=pd,
                                perioddata={0: [[0, FINF_U, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]}, save_flows=True,
                                budget_filerecord=f"{GWF}.uzf.cbc", wc_filerecord=f"{GWF}.uzf.wc")
        sources, strt = [("GHB-1", "AUX", "TEMPERATURE")], T0_U
    else:
        raise ValueError(mode)

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])

    if mode == "uze":                                        # GWT + UZT for the timing comparison
        gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
        sim.register_ims_package(_ims(sim, GWT), [GWT])
        flopy.mf6.ModflowGwtdis(gwt, **dis)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        # PITFALL: GWT porosity must equal STO sy where the water table moves (recipes-builder P6)
        flopy.mf6.ModflowGwtmst(gwt, porosity=THTS - THTR)
        flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
        flopy.mf6.ModflowGwtssm(gwt, sources=[("GHB-1", "AUX", "CONCENTRATION")])
        flopy.mf6.ModflowGwtuzt(gwt, flow_package_name="UZF-1", pname="UZT-1",
                                packagedata=[[k, 0.0] for k in range(NLAY_U)],
                                uztperioddata={0: [[0, "INFILTRATION", 1.0]]}, save_flows=True,
                                concentration_filerecord=f"{GWT}.uzt.ucn", budget_filerecord=f"{GWT}.uzt.cbc")
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)

    gwe = _gwe_base(sim, dis, strt, sources, porosity=THTS if mode == "uze" else POROSITY)
    # PITFALL P10: flow_package_name must be the pname of the GWF package (loud if not). With FMI
    # (flow from an earlier run) also list ("SFR-1", "gwf.sfr.cbc") in FMI packagedata (P11).
    # PITFALL P2: every inflow term of the flow package needs its temperature here (INFLOW,
    # RAINFALL, RUNOFF / EXT-INFLOW / RATE of an injecting well / INFILTRATION); unset = 0 C.
    if mode in ("sfe", "mve") and feature:
        per = {0: [[0, "INFLOW", T_IN_S]]} if inflow_temp else None
        # packagedata: rno, strt, ktf, rbthcnd.  PITFALL P3: strt is the reach's own IC.
        flopy.mf6.ModflowGwesfe(gwe, pname="SFE-1", flow_package_name="SFR-1",
                                packagedata=[[n, T_GW, ktf_bed, RBTHCND] for n in range(NROW_S)],
                                reachperioddata=per, **_feature_out("SFE-1"))
        if mode == "mve":
            flopy.mf6.ModflowGwemve(gwe, budget_filerecord=f"{GWE}.mve.cbc")
    elif mode == "lke" and feature:
        per = {0: [[0, "ext-inflow", T_IN_L]]} if inflow_temp else None
        # packagedata: lakeno, strt, ktf, rbthcnd.  PITFALL P3: the lake starts at THIS strt, not at the
        # GWE IC (tested strt 0: 7.05 instead of 14.23 C at 30 d).
        flopy.mf6.ModflowGwelke(gwe, pname="LKE-1", flow_package_name="LAK-1",
                                packagedata=[[0, lake_strt, KTF_L, RBTHCND]],
                                lakeperioddata=per, **_feature_out("LKE-1"))
    elif mode == "mwe" and feature:
        # packagedata: mawno, strt, ktf, fthk. A pumping well needs no "rate" temperature; an INJECTING
        # well does (P2: injected water at 0 C otherwise).
        flopy.mf6.ModflowGwemwe(gwe, pname="MWE-1", flow_package_name="MAW-1",
                                packagedata=[[0, float(np.mean(T_LAYERS)), ktf_bed, FTHK]], **_feature_out("MWE-1"))
    elif mode == "uze" and feature:
        # packagedata: ifno, strt (ignored in practice: UZE is held equal to its host GWE cell, P3).
        # PITFALL P9: the UZE budget file's THERMAL-EQUIL is not a per-cell residual in 6.8.1: do not
        # read per-cell UZE energy balances from it (the GWE model budget is fine).
        per = {0: [[0, "INFILTRATION", T_INF_U]]} if inflow_temp else None
        flopy.mf6.ModflowGweuze(gwe, pname="UZE-1", flow_package_name="UZF-1",
                                packagedata=[[k, T0_U] for k in range(NLAY_U)], uzeperioddata=per,
                                **_feature_out("UZE-1"))
    _gwe_oc(gwe)
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=GWF, exgmnameb=GWE)
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="sfe", choices=["sfe", "mve", "lke", "mwe", "uze"])
    ap.add_argument("--ws", default="gwe_adv_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    sim = build(ws, a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    f = {"sfe": "sfe", "mve": "sfe", "lke": "lke", "mwe": "mwe", "uze": "uze"}[a.mode]
    t = flopy.utils.HeadFile(str(ws / f"{GWE}.{f}.bin"), text="TEMPERATURE").get_alldata()
    print(f"mode={a.mode}  feature T at the end: {np.array2string(t[-1].ravel(), precision=4)} C")
    if a.mode == "lke":
        tt = np.array(flopy.utils.HeadFile(str(ws / f"{GWE}.lke.bin"), text="TEMPERATURE").get_times())
        v = len(LAKE_CELLS) * D_L * D_L * (LAKE_STAGE - LAKE_BOT)
        print(f"  tank ODE at t = {tt[-1]:g} d: {T_IN_L + (T0_L - T_IN_L) * np.exp(-Q_IN_L * tt[-1] / v):.4f} C")
    if a.mode == "uze":
        print(f"  predicted heat-front speed {uze_front_velocity():.5f} m/d, "
              f"wetting front {FINF_U / (theta_eq() - THTR):.4f} m/d")


if __name__ == "__main__":
    main()
