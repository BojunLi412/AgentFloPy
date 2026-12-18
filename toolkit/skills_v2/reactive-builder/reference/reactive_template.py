"""Verified GWF + GWT reactive-transport template (MF6 6.8.1, flopy 3.11.0): MST sorption isotherms,
zero- and first-order decay in the aqueous and sorbed phases, and a 2-species decay chain A -> B.
Copy and edit; do not import. Units: meters, DAYS, grams, kg of solid:
C in g/m3 (= mg/L), bulk density in kg/m3, Kd in m3/kg (0.1 L/kg = 1e-4 m3/kg), sorbed S in g/kg.

Modes (see SKILL.md section 1):
  "linear"      1D column, step input, linear sorption: front retarded by R = 1 + rho_b Kd / theta
  "decay_both"  1D column, linear sorption + first-order decay in BOTH phases (decay_sorbed = decay)
  "decay_aq"    the same, first-order decay in the AQUEOUS phase only (decay_sorbed = 0)
  "freundlich"  1D column, Freundlich n = 0.5: self-sharpening front (traveling wave)
  "zero"        batch reactor (no flow), 4 cells: zero-order decay (aqueous, sorbed) and production
  "langmuir"    batch reactor (no flow), SRC loads 1 g/d into 1 m3: Langmuir equilibrium partitioning
  "chain"       batch reactor, decay chain A -> B: two GWT models, B's SRC = A's decay of the SAME step,
                set per stress period (two passes: A first, then A + B)
  "chain_api"   the same chain in ONE run through the MF6 shared library (libmf6, ctypes): B's SRC is
                set from A's solution inside each time step (solutions solved in order GWF, A, B)
--variant reproduces a pitfall (details.md) for the selftest negative controls; leave it at "none".

Run:  python reactive_template.py --mode linear --ws /path/to/ws --exe /path/to/mf6
      python reactive_template.py --mode chain --ws WS --exe MF6 [--dt 0.5]
      python reactive_template.py --mode chain_api --ws WS --exe MF6 [--lib /path/to/libmf6.so]
"""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import shutil
from pathlib import Path

import flopy
import numpy as np

SIM, GWF, GWT = "sim", "flow", "trans"
GWT_A, GWT_B = "parent", "daughter"           # chain: one GWT model per species

# ---------------------------------------------------------------- materials (shared by every mode)
THETA = 0.25                     # porosity (mobile, no IST)
RHO_S = 2650.0                   # kg/m3 particle (grain) density
# PITFALL (P2): bulk_density is the DRY BULK density (1 - n) rho_s, not the grain density 2650.
RHOB = (1.0 - THETA) * RHO_S     # 1987.5 kg/m3
# PITFALL (P1): rho_b * Kd must be dimensionless: kg/m3 with m3/kg (or g/cm3 with L/kg).
KD = 1.0e-4                      # m3/kg  (= 0.1 L/kg = 0.1 mL/g); rho_b Kd = 0.19875 -> R = 1.795
T_HALF = 20.0                    # d
# PITFALL (P6): MF6 decay is a RATE CONSTANT, lambda = ln 2 / half-life (not 1 / half-life, not the half-life).
LAM = math.log(2.0) / T_HALF     # 0.034657 1/d

# ---------------------------------------------------------------- 1D column (linear, decay_*, freundlich)
NCOL, DELR = 100, 0.1            # 10 m, 1 m2 cross-section
Q_IN = 0.1                       # m3/d WEL inflow in column 0 (flux inlet) = Darcy flux 0.1 m/d -> v = 0.4 m/d
K = 10.0                         # m/d
ALPHA_L, DIFFC = 0.1, 0.0        # m, m2/d  (grid Pe = 1)
C0 = 1.0                         # g/m3 inflow concentration
DT = 0.1                         # d (Courant v dt/dx = 0.4)
PERLEN = {"linear": 60.0, "decay_both": 100.0, "decay_aq": 100.0, "freundlich": 36.0}
KF, NF = 1.0e-4, 0.5             # Freundlich S = KF C^NF (S g/kg, C g/m3): KF units depend on C units (P3)

# ---------------------------------------------------------------- batch reactors (zero, langmuir, chain)
# zero: one cell per case; no ADV/DSP and no flow, so the cells do not interact
ZERO_CASES = [  # (label, Kd m3/kg, decay g/m3/d, decay_sorbed g/kg/d)
    ("aqueous, no sorption", 0.0, 0.05, 0.0),
    ("aqueous, sorbed phase inert", KD, 0.05, 0.0),
    ("aqueous + sorbed", KD, 0.05, 2.5e-5),
    ("production (negative decay)", KD, -0.02, 0.0),
]
ZERO_C0, ZERO_PERLEN, ZERO_DT = 1.0, 40.0, 0.5
# langmuir: S = KL SBAR C / (1 + KL C)
KL = 0.5                         # m3/g  (= L/mg; distcoef)
SBAR = 0.01                      # g/kg  (= 10 mg/kg; sp2)  PITFALL (P3): mg/kg typed as 10 -> 1000x capacity
L_MDOT, L_PERLEN, L_DT = 1.0, 40.0, 1.0      # g/d into 1 m3
# chain A -> B
CH_T_HALF_A, CH_T_HALF_B = 10.0, 30.0        # d
CH_LAM_A, CH_LAM_B = math.log(2) / CH_T_HALF_A, math.log(2) / CH_T_HALF_B
CH_KD_A, CH_KD_B = 1.0e-4, 5.0e-5            # m3/kg
CH_YIELD = 1.0                   # g of B per g of A decayed (molar mass B / molar mass A for a 1:1 reaction)
CH_CA0, CH_PERLEN, CH_DT = 1.0, 60.0, 0.5    # g/m3, d, d (one step per stress period: SRC is per period)


def _sim(ws: Path, exe: str, perioddata):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(perioddata), perioddata=perioddata)
    return sim


def _gwf(sim, dis: dict):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    # gwt-builder P10: create the flow IMS before any transport IMS
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="SIMPLE", outer_dvclose=1e-6,
                               inner_dvclose=1e-8, rcloserecord=[1e-6, "STRICT"])
    sim.register_ims_package(ims, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    return gwf


def _gwt(sim, name: str, dis: dict, nonlinear=False, outer_maximum=None):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=name, save_flows=True)
    # PITFALL (P19): Freundlich/Langmuir make the GWT equation nonlinear: SIMPLE stops at step 1; MODERATE
    # (DBD under-relaxation, outer iterations) converges. PITFALL (P15): and keep Courant <= 1.
    kw = dict(complexity="MODERATE", outer_maximum=outer_maximum or 200, under_relaxation="DBD") if nonlinear \
        else dict(complexity="SIMPLE")
    ims = flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", linear_acceleration="BICGSTAB",
                               outer_dvclose=1e-8, inner_dvclose=1e-10, **kw)
    sim.register_ims_package(ims, [name])
    flopy.mf6.ModflowGwtdis(gwt, **dis)          # same DIS as GWF (gwt-builder P7)
    return gwt


def _gwt_oc(gwt, name):
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{name}.ucn", budget_filerecord=f"{name}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])


def _exchange(sim, name):
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=name, filename=f"{name}.gwfgwt")


# ================================================================ 1D column
def mst_column(mode: str, variant: str) -> dict:
    """MST keywords for the column modes. Every keyword is explicit (flopy omits what you leave out)."""
    rhob, kd, lam = RHOB, KD, LAM
    if variant == "particle_density":        # P2: grain density typed as bulk density
        rhob = RHO_S
    if variant == "kd_lkg":                  # P1: Kd 0.1 L/kg typed as 0.1 into an m3/kg model
        kd = 0.1
    if variant == "inv_halflife":            # P6: lambda = 1 / t_half instead of ln 2 / t_half
        lam = 1.0 / T_HALF
    if mode == "freundlich":
        # PITFALL (P4): sp2 is the Freundlich EXPONENT here (S = distcoef C^sp2), but the Langmuir CAPACITY.
        return dict(sorption="freundlich", bulk_density=rhob, distcoef=KF, sp2=NF)
    mst = dict(sorption="linear", bulk_density=rhob, distcoef=kd)
    if mode in ("decay_both", "decay_aq"):
        # PITFALL (P5): decay acts on the aqueous phase only; decay_sorbed is the sorbed-phase rate.
        # Both phases decaying (radioactive decay): decay_sorbed = decay. Aqueous-only (biodegradation of
        # dissolved mass): decay_sorbed = 0. MF6 stops if decay_sorbed is missing with sorption on (P16).
        mst.update(first_order_decay=True, decay=lam, decay_sorbed=lam if mode == "decay_both" else 0.0)
        if variant == "both_keywords":       # P7: both decay keywords -> MF6 silently applies ZERO-order
            mst["zero_order_decay"] = True   # (decay_aq: rate read as g/m3/d; decay_both: no convergence)
        if variant == "no_keyword":          # P8: decay arrays without first_order_decay are ignored
            mst["first_order_decay"] = False
    return mst


def build_column(ws: Path, exe: str, mode: str, variant: str = "none") -> flopy.mf6.MFSimulation:
    dt = 2.0 if variant == "big_dt" else DT
    perlen = PERLEN[mode]
    sim = _sim(ws, exe, [(perlen, int(round(perlen / dt)), 1.0)])
    dis = dict(nlay=1, nrow=1, ncol=NCOL, delr=DELR, delc=1.0, top=1.0, botm=0.0)
    gwf = _gwf(sim, dis)
    # flux inlet: WEL inflow carrying C0 (aux + SSM; gwt-builder P1, P6); outlet: CHD in the last column
    c_in = 0.0 if variant == "central" else C0   # "central": an initial 1-m plume flushed by clean water
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 0), Q_IN, c_in]], auxiliary=["CONCENTRATION"],
                            pname="WEL-1")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, NCOL - 1), 1.0]], pname="CHD-1")

    nonlin = mode == "freundlich"
    # "big_dt" (Courant 8, P15) and "few_outer" (2 outer iterations: MF6 stops, P19) are the variants
    gwt = _gwt(sim, GWT, dis, nonlinear=nonlin, outer_maximum=2 if variant == "few_outer" else None)
    strt = np.zeros(NCOL)
    if variant == "central":
        strt[5:15] = C0
    flopy.mf6.ModflowGwtic(gwt, strt=strt)
    # sorbate_filerecord writes S (g/kg) whenever OC saves CONCENTRATION (text "SORBATE")
    flopy.mf6.ModflowGwtmst(gwt, porosity=THETA, sorbate_filerecord=f"{GWT}.sorb", **mst_column(mode, variant))
    # PITFALL (P10): CENTRAL at high grid Pe undershoots below 0; MF6 does not decay C < 0, so the decay removes
    # more mass than exists. Use TVD and grid Pe <= 2 (gwt-builder P3, P4).
    flopy.mf6.ModflowGwtadv(gwt, scheme="CENTRAL" if variant == "central" else "TVD")   # variant: P10
    alh = 0.002 if variant == "central" else ALPHA_L
    # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
    # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
    # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
    flopy.mf6.ModflowGwtdsp(gwt, alh=alh, ath1=alh / 10, diffc=DIFFC)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION")])
    _gwt_oc(gwt, GWT)
    _exchange(sim, GWT)
    return sim


# ================================================================ batch reactors
def _batch_flow(sim, ncell: int):
    """No-flow 'batch' flow model: closed cells of 1 m3, heads fixed by CHD (no water moves)."""
    dis = dict(nlay=1, nrow=1, ncol=ncell, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    gwf = _gwf(sim, dis)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, j), 1.0] for j in range(ncell)], pname="CHD-1")
    return dis


def build_zero(ws: Path, exe: str, variant: str = "none") -> flopy.mf6.MFSimulation:
    sim = _sim(ws, exe, [(ZERO_PERLEN, int(round(ZERO_PERLEN / ZERO_DT)), 1.0)])
    dis = _batch_flow(sim, len(ZERO_CASES))
    gwt = _gwt(sim, GWT, dis)
    # PITFALL (P14): IC strt is the AQUEOUS C; the sorbed phase starts in equilibrium, S = Kd strt, so the
    # initial mass is (theta + rho_b Kd) C V, not theta C V.
    flopy.mf6.ModflowGwtic(gwt, strt=ZERO_C0)
    kd = [c[1] for c in ZERO_CASES]
    dec = [c[2] for c in ZERO_CASES]
    decs = [c[3] for c in ZERO_CASES]
    if variant == "gs_volumetric":
        # P9: the sorbed rate typed in the aqueous units (g/m3/d) instead of g/kg/d: rho_b times too fast
        decs = [0.05 if d > 0 else 0.0 for d in decs]
    # PITFALL (P9): zero-order decay is g/m3/d (aqueous, per pore water) but decay_sorbed is g/kg/d
    # (per kg of solid). MF6 stops a decaying cell at C = 0 (mass conserved); negative decay = production.
    flopy.mf6.ModflowGwtmst(gwt, porosity=THETA, sorption="linear", bulk_density=RHOB, distcoef=kd,
                            zero_order_decay=True, decay=dec, decay_sorbed=decs, sorbate_filerecord=f"{GWT}.sorb")
    flopy.mf6.ModflowGwtssm(gwt)
    _gwt_oc(gwt, GWT)
    _exchange(sim, GWT)
    return sim


def build_langmuir(ws: Path, exe: str, variant: str = "none") -> flopy.mf6.MFSimulation:
    sim = _sim(ws, exe, [(L_PERLEN, int(round(L_PERLEN / L_DT)), 1.0)])
    dis = _batch_flow(sim, 1)
    gwt = _gwt(sim, GWT, dis, nonlinear=True)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    kl, sbar = KL, SBAR
    if variant == "sp2_swap":                # P4: Langmuir constants swapped (distcoef = capacity)
        kl, sbar = SBAR, KL
    if variant == "sbar_mgkg":               # P3: capacity 10 mg/kg typed as 10 with S in g/kg
        sbar = SBAR * 1000.0
    # PITFALL (P4): Langmuir: distcoef = KL (L3/M, here m3/g), sp2 = SBAR the capacity (M/M, here g/kg).
    flopy.mf6.ModflowGwtmst(gwt, porosity=THETA, sorption="langmuir", bulk_density=RHOB, distcoef=kl, sp2=sbar,
                            sorbate_filerecord=f"{GWT}.sorb")
    flopy.mf6.ModflowGwtssm(gwt)
    # SRC: a known mass rate (g/d) into the closed cell; the isotherm partitions it (ist-builder P9, P10)
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[[(0, 0, 0), L_MDOT]], pname="SRC-1", save_flows=True)
    _gwt_oc(gwt, GWT)
    _exchange(sim, GWT)
    return sim


# ================================================================ decay chain A -> B
def _chain_mst(kd, lam):
    # both phases decay (radioactive chain): decay_sorbed = decay (P5)
    return dict(porosity=THETA, sorption="linear", bulk_density=RHOB, distcoef=kd,
                first_order_decay=True, decay=lam, decay_sorbed=lam)


def build_chain(ws: Path, exe: str, src_rates=None, dt: float = CH_DT, with_b: bool = True):
    """Batch reactor (1 cell of 1 m3), parent A and daughter B as two GWT models (MF6 has no reaction
    network). B's SRC rate in stress period n and cell j = src_rates[n, j] (g/d); ONE time step per period.
    The same code serves a column or a 2D grid: one SRC entry per cell where A decays."""
    nper = int(round(CH_PERLEN / dt))
    ncell = 1
    sim = _sim(ws, exe, [(dt, 1, 1.0)] * nper)
    dis = _batch_flow(sim, ncell)
    for name, kd, lam, strt in ((GWT_A, CH_KD_A, CH_LAM_A, CH_CA0), (GWT_B, CH_KD_B, CH_LAM_B, 0.0)):
        if name == GWT_B and not with_b:
            continue
        gwt = _gwt(sim, name, dis)       # solutions are solved in creation order: GWF, A, B (needed by the API)
        flopy.mf6.ModflowGwtic(gwt, strt=strt)
        flopy.mf6.ModflowGwtmst(gwt, **_chain_mst(kd, lam))
        flopy.mf6.ModflowGwtssm(gwt)
        if name == GWT_B:
            rates = np.zeros((nper, ncell)) if src_rates is None else np.asarray(src_rates, float).reshape(nper, -1)
            # PITFALL (P11): SRC is constant over a stress period: one time step per period, and the rate of
            # period n must be A's decay of the SAME step n (not n - 1).
            spd = {k: [[(0, 0, j), float(rates[k, j])] for j in range(rates.shape[1])] for k in range(nper)}
            flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=spd, pname="SRC-1", save_flows=True)
        _gwt_oc(gwt, name)
        _exchange(sim, name)
    return sim


def parent_decay_rates(ws: Path, name: str = GWT_A, texts=("DECAY-AQUEOUS", "DECAY-SORBED")) -> np.ndarray:
    """Mass decayed per unit time (g/d, > 0) per time step and cell, of BOTH phases: DECAY-AQUEOUS +
    DECAY-SORBED from the parent's budget file (MST save_flows + OC BUDGET ALL). Shape (nsteps, ncells)."""
    cbc = flopy.utils.CellBudgetFile(str(ws / f"{name}.cbc"), precision="double")
    out = []
    for kk in cbc.get_kstpkper():
        tot = 0.0
        for text in texts:
            rec = cbc.get_data(kstpkper=kk, text=text)
            if rec:
                tot = tot + np.asarray(rec[0], float).ravel()
        out.append(-tot)               # budget: decay leaves the model (negative)
    return np.array(out)


def run_chain_two_pass(ws: Path, exe: str, variant: str = "none", dt: float = CH_DT):
    """Pass 1: A alone. Pass 2: A + B with B's SRC = yield x A's decay (same step, per cell). A does not depend
    on B, so pass 2 reproduces pass 1 for A exactly; the coupling is exact for the implicit (backward Euler)
    step. A longer chain A -> B -> C: one more pass per species."""
    p1 = ws / "_pass1"
    _run(build_chain(p1, exe, dt=dt, with_b=False))
    # PITFALL (P12): the daughter is born from BOTH phases of the parent (DECAY-AQUEOUS + DECAY-SORBED)
    dec = parent_decay_rates(p1, texts=("DECAY-AQUEOUS",) if variant == "no_sorbed_source" else
                             ("DECAY-AQUEOUS", "DECAY-SORBED"))
    shutil.rmtree(p1, ignore_errors=True)    # pass 1 is not a result (check_all would find it as a simulation)
    rates = CH_YIELD * dec
    if variant == "lag":                     # P11: B's source from A's decay of the PREVIOUS step
        k_a = CH_LAM_A * THETA + CH_LAM_A * RHOB * CH_KD_A     # decay rate per (g/m3) per m3 at t = 0
        rates = np.vstack([np.full((1, rates.shape[1]), CH_YIELD * k_a * CH_CA0 * 1.0), rates[:-1]])
    _run(build_chain(ws, exe, src_rates=rates, dt=dt))
    return rates.sum(axis=1)


# ---------------------------------------------------------------- chain through the MF6 API (libmf6)
class _Lib:
    """Minimal ctypes wrapper of the libmf6 BMI/XMI calls used here (no xmipy/modflowapi needed)."""

    def __init__(self, path: str):
        self.lib = ctypes.CDLL(path)
        self.lenaddr = ctypes.c_int.in_dll(self.lib, "BMI_LENVARADDRESS").value

    def call(self, fn, *args):
        if getattr(self.lib, fn)(*args) != 0:
            raise RuntimeError(f"libmf6 {fn} failed (see mfsim.lst)")

    def addr(self, comp, var, sub=""):
        buf = ctypes.create_string_buffer(self.lenaddr)
        self.call("get_var_address", ctypes.c_char_p(comp.upper().encode()), ctypes.c_char_p(sub.upper().encode()),
                  ctypes.c_char_p(var.upper().encode()), buf)
        return buf.value

    def ptr(self, address: bytes) -> np.ndarray:
        rank = ctypes.c_int()
        self.call("get_var_rank", ctypes.c_char_p(address), ctypes.byref(rank))
        shape = np.zeros(max(rank.value, 1), dtype=np.int32)
        if rank.value:
            self.call("get_var_shape", ctypes.c_char_p(address), shape.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
        shp = tuple(shape[::-1]) if rank.value else (1,)
        arr = np.ctypeslib.ndpointer(dtype=np.float64, ndim=len(shp), shape=shp, flags="C")()
        self.call("get_value_ptr_double", ctypes.c_char_p(address), ctypes.byref(arr))
        return arr.contents

    def dbl(self, fn):
        v = ctypes.c_double()
        self.call(fn, ctypes.byref(v))
        return v.value


def find_libmf6(exe: str) -> str:
    here = Path(exe).resolve().parent
    for p in [here / "libmf6.so", *sorted(here.glob("*/libmf6.so")), *sorted(here.glob("*/*/libmf6.so"))]:
        if p.exists():
            return str(p)
    raise FileNotFoundError(f"libmf6.so not found next to {exe}: pass --lib")


def run_chain_api(ws: Path, exe: str, lib: str | None = None, dt: float = CH_DT, variant: str = "none"):
    """One simulation GWF + A + B, three solutions solved in mfsim.nam order. In every time step: solve GWF,
    solve A, set B's SRC rate = yield x A's decay of this step (from A's new C), solve B. Then the applied
    rates are written back into B's SRC input so the workspace documents (and re-runs) what was simulated."""
    sim = build_chain(ws, exe, dt=dt)
    sim.write_simulation(silent=True)
    L = _Lib(lib or find_libmf6(exe))
    k_a = CH_LAM_A * THETA + CH_LAM_A * RHOB * CH_KD_A      # linear isotherm: decay rate per g/m3 per m3
    vol = 1.0
    applied = []
    cwd = os.getcwd()
    os.chdir(ws)
    try:
        L.call("initialize", ctypes.c_char_p(b"mfsim.nam"))
        xa = L.ptr(L.addr(GWT_A, "X"))
        smr = L.ptr(L.addr(GWT_B, "SMASSRATE", "SRC-1"))      # the rate SRC uses in its fc/cf
        nsol = ctypes.c_int()
        L.call("get_subcomponent_count", ctypes.byref(nsol))
        t_end = L.dbl("get_end_time")
        while L.dbl("get_current_time") < t_end - 1e-9:
            L.call("prepare_time_step", ctypes.byref(ctypes.c_double(L.dbl("get_time_step"))))
            for isol in range(1, nsol.value + 1):
                if isol == 3:                    # solution 3 = B: set its source from A's C of THIS step
                    # PITFALL (P11): set it here, after A is solved; setting it before (at prepare_time_step) uses
                    # A's previous step = the lag variant. Batch: SRC entry i is cell i (linear isotherm).
                    rate = CH_YIELD * k_a * np.maximum(np.asarray(xa, float)[: len(smr)], 0.0) * vol
                    smr[:] = rate
                    applied.append(rate.copy())
                sid = ctypes.c_int(isol)
                L.call("prepare_solve", ctypes.byref(sid))
                conv = ctypes.c_int(0)
                for _ in range(200):
                    L.call("solve", ctypes.byref(sid), ctypes.byref(conv))
                    if conv.value:
                        break
                if not conv.value:
                    raise RuntimeError(f"solution {isol} did not converge")
                L.call("finalize_solve", ctypes.byref(sid))
            L.call("finalize_time_step")
        L.call("finalize")
    finally:
        os.chdir(cwd)
    # PITFALL (P13): rates set through the API are not in the input files: write them back
    if variant == "no_writeback":
        return np.array(applied).sum(axis=1)
    gwt_b = sim.get_model(GWT_B)
    gwt_b.get_package("SRC-1").stress_period_data.set_data(
        {k: [[(0, 0, j), float(r[j])] for j in range(len(r))] for k, r in enumerate(applied)})
    gwt_b.get_package("SRC-1").write()
    return np.array(applied).sum(axis=1)


# ================================================================ run + report
def _run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # never swallow this; the error is at the end of mfsim.lst / buff
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


def _ucn(ws: Path, name: str = GWT):
    hf = flopy.utils.HeadFile(str(ws / f"{name}.ucn"), text="CONCENTRATION")
    return np.array(hf.get_times()), hf.get_alldata()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="linear", choices=["linear", "decay_both", "decay_aq", "freundlich", "zero",
                                                         "langmuir", "chain", "chain_api"])
    ap.add_argument("--ws", default="reactive_ws")
    ap.add_argument("--exe", default="mf6")
    ap.add_argument("--lib", default=None, help="libmf6.so for chain_api (default: searched next to --exe)")
    ap.add_argument("--dt", type=float, default=CH_DT, help="chain time step = stress-period length (d)")
    ap.add_argument("--variant", default="none",
                    choices=["none", "particle_density", "kd_lkg", "inv_halflife", "both_keywords", "no_keyword",
                             "central", "big_dt", "few_outer", "gs_volumetric", "sp2_swap", "sbar_mgkg", "lag",
                             "no_sorbed_source", "no_writeback"],
                    help="reproduce a pitfall (details.md); 'none' for real use")
    a = ap.parse_args()
    ws = Path(a.ws).resolve()
    tag = f"mode={a.mode} variant={a.variant}"
    if a.mode in ("linear", "decay_both", "decay_aq", "freundlich"):
        _run(build_column(ws, a.exe, a.mode, a.variant))
        t, c = _ucn(ws)
        j = int(round(5.0 / DELR))                       # x = 5.05 m
        bt = c[:, 0, 0, j]
        t50 = float(np.interp(0.5 * C0, bt, t)) if bt.max() >= 0.5 * C0 and np.all(np.diff(bt) >= -1e-12) \
            else (float(t[np.argmax(bt >= 0.5 * C0)]) if bt.max() >= 0.5 * C0 else float("nan"))
        print(f"{tag}  t50(x=5.05 m)={t50:.3f} d  C(5.05 m, t_end)={bt[-1]:.4f}  Cmin={c.min():.3g}")
    elif a.mode == "zero":
        _run(build_zero(ws, a.exe, a.variant))
        t, c = _ucn(ws)
        i2, i10 = int(np.argmin(np.abs(t - 2.0))), int(np.argmin(np.abs(t - 10.0)))
        print(f"{tag}  C(2 d)=" + " ".join(f"{v:.4f}" for v in c[i2, 0, 0]) +
              "  C(10 d)=" + " ".join(f"{v:.4f}" for v in c[i10, 0, 0]) +
              "  C(t_end)=" + " ".join(f"{v:.4g}" for v in c[-1, 0, 0]))
    elif a.mode == "langmuir":
        _run(build_langmuir(ws, a.exe, a.variant))
        t, c = _ucn(ws)
        i10 = int(np.argmin(np.abs(t - 10.0)))
        print(f"{tag}  C(10 d)={c[i10, 0, 0, 0]:.4f}  C(t_end)={c[-1, 0, 0, 0]:.4f} g/m3")
    else:
        rates = run_chain_two_pass(ws, a.exe, a.variant, a.dt) if a.mode == "chain" else run_chain_api(ws, a.exe, a.lib, a.dt, a.variant)
        t, cb = _ucn(ws, GWT_B)
        _, ca = _ucn(ws, GWT_A)
        cb = cb[:, 0, 0, 0]
        ib = int(np.argmax(cb))
        print(f"{tag} dt={a.dt:g}  C_A(t_end)={ca[-1, 0, 0, 0]:.5f}  C_B peak={cb[ib]:.5f} at t={t[ib]:.2f} d  "
              f"C_B(t_end)={cb[-1]:.5f}  B source total={np.sum(rates) * a.dt:.5f} g")


if __name__ == "__main__":
    main()
