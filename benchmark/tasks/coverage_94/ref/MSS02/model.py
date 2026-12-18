"""MSS02 reference (benchmark 5, special_sites).

Concrete gravity dam on two foundation units, one-row cross-section (920 columns x 160 layers of 0.5 ft), steady state.
Upper unit: horizontally bedded silty sand (Kh, Kv).  Lower unit: foreset-bedded sand whose bedding dips 25 degrees
downstream; its conductivity tensor is rotated (ANGLE2 = -25, with ANGLE1 = ANGLE3 = 0) and the XT3D option is on,
because MF6 uses the full rotated tensor only with XT3D.  Leaky sheet-pile cutoff at the heel = HFB with
HYDCHR = K / thickness in the 40 layers above the pile toe.  The pile ends inside the upper unit: HFB next to cells
with a rotated tensor is not accurate under XT3D (see evidence/hfb_xt3d_findings.txt), so the design keeps them apart.

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys starting with "_")
Run as a script: writes answer.json and prints the wall time.  Model units: feet and days."""
import sys, json, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, REF, scratch, run_mf6  # noqa: E402

TID = "MSS02"
KEYS = ["seepage_gpm_per_100ft", "uplift_head_p1_ft", "uplift_force_kip_per_ft"]
CMS_TO_FTD = 86400.0 / 30.48          # cm/s -> ft/d
FT3D_TO_GPM = 7.48052 / 1440.0        # ft3/d -> US gal/min
GAMMA_W = 62.4                        # lb/ft3

# ---- what the text states ------------------------------------------------------------------------------------
P = dict(
    L=460.0, x_heel=200.0, x_toe=260.0,              # section length, heel and toe of the dam base [ft]
    z_bed=500.0, z_unit=475.0, z_base=420.0,         # river bed = dam base level, unit contact, top of bedrock [ft]
    d=0.5,                                           # cell size in x and z [ft]
    hw=532.0, tw=506.0,                              # headwater and tailwater levels [ft]
    kh_up=2.0e-3, kv_up=5.0e-4,                      # upper unit [cm/s]
    kpar_low=1.0e-2, knorm_low=5.0e-4,               # lower unit: along and across the bedding [cm/s]
    dip_deg=25.0,                                    # bedding dips 25 degrees below horizontal toward downstream (+x)
    z_pile_toe=480.0, k_pile=2.0e-6, t_pile_in=0.5,  # sheet pile at the heel: toe level [ft], K [cm/s], thickness [in]
    x_p1=205.25,                                     # piezometer P1 under the base, 5.25 ft downstream of the pile [ft]
    x_exit=262.25, z_exit_hi=498.25, z_exit_lo=495.25,   # diagnostic only: vertical gradient downstream of the toe
)


def solve(variant=None, ws=None):
    v = dict(variant or {})
    p = dict(P); p.update(v.get("params", {}))
    ws = Path(ws) if ws else scratch(TID, "ref")
    rf = v.get("refine", 1)
    d = p["d"] / rf
    ncol = int(round(p["L"] / d)); nlay = int(round((p["z_bed"] - p["z_base"]) / d))
    delc = v.get("delc", 1.0)
    if rf == 1 and not v.get("params"):
        assert (nlay, ncol) == (160, 920)
    xc = (np.arange(ncol) + 0.5) * d
    zc = p["z_bed"] - (np.arange(nlay) + 0.5) * d
    botm = [p["z_bed"] - (k + 1) * d for k in range(nlay)]

    sim = flopy.mf6.MFSimulation(sim_name=TID.lower(), sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    if v.get("ims_kwargs") is not None:
        flopy.mf6.ModflowIms(sim, **v["ims_kwargs"])
    elif v.get("ims_default"):
        flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    else:
        flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-8,
                             outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="dam", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=nlay, nrow=1, ncol=ncol, delr=d, delc=delc,
                            top=p["z_bed"], botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5 * (p["hw"] + p["tw"]))

    upper = zc > p["z_unit"]                          # layers of the upper unit
    if rf == 1 and not v.get("params"):
        assert upper.sum() == 50
    k11 = np.where(upper, p["kh_up"], p["kpar_low"]) * CMS_TO_FTD
    k33 = np.where(upper, p["kv_up"], p["knorm_low"]) * CMS_TO_FTD
    # MF6: ANGLE2 > 0 lifts the K11 axis toward +x.  Bedding that dips toward +x (downstream) needs a negative angle.
    ang2 = np.where(upper, 0.0, -p["dip_deg"] * v.get("dip_sign", 1.0))
    kw = dict(icelltype=0, k=[float(x) for x in k11], k33=[float(x) for x in k33], save_specific_discharge=True)
    if not v.get("no_angles"):
        kw.update(angle1=0.0, angle2=[float(x) for x in ang2], angle3=0.0)
    if v.get("k22"):
        kw["k22"] = [float(x) for x in k11]
    if v.get("xt3d", True):
        kw["xt3doptions"] = [("RHS",)] if v.get("xt3d_rhs") else [()]
    flopy.mf6.ModflowGwfnpf(gwf, **kw)

    jup = np.where(xc < p["x_heel"])[0]; jdn = np.where(xc > p["x_toe"])[0]
    jbase = np.where((xc > p["x_heel"]) & (xc < p["x_toe"]))[0]
    if rf == 1 and not v.get("params"):
        assert (len(jup), len(jbase), len(jdn)) == (400, 120, 400)
    assert abs(len(jbase) * d - (p["x_toe"] - p["x_heel"])) < 1e-9
    if v.get("bed_ghb"):          # alternative: the river level acts on the bed surface (top face of the cells)
        ghb = [((0, 0, int(j)), p["hw"], k33[0] * d * delc / (0.5 * d)) for j in jup] + \
              [((0, 0, int(j)), p["tw"], k33[0] * d * delc / (0.5 * d)) for j in jdn]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    else:
        chd = [((0, 0, int(j)), p["hw"]) for j in jup] + [((0, 0, int(j)), p["tw"]) for j in jdn]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    # sheet pile on the face between the last upstream column and the first column under the base
    jw = int(jup[-1])
    assert abs((jw + 1) * d - p["x_heel"]) < 1e-9
    kpile_layers = [k for k in range(nlay) if botm[k] >= p["z_pile_toe"] - 1e-9]
    if rf == 1 and not v.get("params"):
        assert kpile_layers == list(range(40))
    # the pile must stay inside the unit whose tensor is not rotated (see the module docstring)
    assert v.get("allow_pile_in_rotated_unit") or p["z_pile_toe"] > p["z_unit"]
    kpile_layers = v.get("pile_layers", kpile_layers)
    t_ft = p["t_pile_in"] / 12.0
    hydchr = p["k_pile"] * CMS_TO_FTD / t_ft          # K / thickness [1/d]
    hydchr = v.get("hydchr", hydchr) * v.get("hydchr_factor", 1.0)
    if not v.get("no_pile"):
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[((k, 0, jw), (k, 0, jw + 1), hydchr) for k in kpile_layers])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="dam.hds", budget_filerecord="dam.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    rt = run_mf6(ws)

    h = flopy.utils.HeadFile(str(ws / "dam.hds")).get_data()[:, 0, :]
    cbc = flopy.utils.CellBudgetFile(str(ws / "dam.cbc"), precision="double")
    bq = cbc.get_data(text="GHB" if v.get("bed_ghb") else "CHD")[0]
    qin = float(bq["q"][bq["q"] > 0].sum()) / delc     # ft3/d per ft of dam
    qout = float(-bq["q"][bq["q"] < 0].sum()) / delc

    def at(x, z):
        """Head at a point: the cell whose centre it is; on evenly refined grids the mean of the 4 cells around it."""
        j = int(x // d); k = int((p["z_bed"] - z) // d)
        if abs(xc[j] - x) < 1e-9 and abs(zc[k] - z) < 1e-9:
            return float(h[k, j])
        return float(h[k - 1:k + 1, j - 1:j + 1].mean())

    def base_head(x):
        """Head in the top layer under the base at x (cell centre) or the mean of the two cells next to x."""
        j = int(x // d)
        return float(h[0, j]) if abs(xc[j] - x) < 1e-9 else float(h[0, j - 1:j + 1].mean())

    uplift = float(((h[0, jbase] - p["z_bed"]) * d).sum()) * GAMMA_W / 1000.0     # kip per ft of dam
    lst = (ws / "dam.lst").read_text()
    pd = float(lst[lst.rfind("PERCENT DISCREPANCY"):].split("=")[1].split()[0])
    out = {
        "seepage_gpm_per_100ft": qin * 100.0 * FT3D_TO_GPM,
        "uplift_head_p1_ft": base_head(p["x_p1"]),
        "uplift_force_kip_per_ft": uplift,
        "_exit_gradient_toe": (at(p["x_exit"], p["z_exit_lo"]) - at(p["x_exit"], p["z_exit_hi"]))
                             / (p["z_exit_hi"] - p["z_exit_lo"]),
        "_q_in_ft3_per_d_per_ft": qin, "_q_out_ft3_per_d_per_ft": qout, "_budget_pct": pd, "_mf6_s": rt,
        "_hydchr_per_d": hydchr, "_pile_layers": [int(kpile_layers[0]) + 1, int(kpile_layers[-1]) + 1],
        "_head_min": float(h.min()), "_head_max": float(h.max()),
        "_base_heads": [float(x) for x in h[0, jbase]],
        "_head_drop_across_pile_top": float(h[0, jw] - h[0, jw + 1]),
        "_head_upstream_of_pile_at_toe_level": float(h[kpile_layers[-1], jw]),
        "_head_downstream_of_pile_at_toe_level": float(h[kpile_layers[-1], jw + 1]),
        "_head_first_cell_below_bed_at_toe": float(h[0, jdn[0]]),
    }
    if v.get("return_arrays"):
        out["_h"] = h; out["_xc"] = xc; out["_zc"] = zc; out["_ws"] = str(ws)
    # flow through the pile and below it (per ft), from the face flows of the column upstream of the pile
    try:
        fja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
        grb = flopy.mf6.utils.MfGrdFile(str(ws / "dam.dis.grb"))
        ia, ja = grb.ia, grb.ja
        qface = np.zeros(nlay)
        for k in range(nlay):
            n = k * ncol + jw
            for ip in range(ia[n] + 1, ia[n + 1]):
                if ja[ip] == n + 1:
                    qface[k] = -fja[ip] / delc
        out["_q_through_pile"] = float(qface[kpile_layers].sum())
        out["_q_below_pile"] = float(qface.sum() - qface[kpile_layers].sum())
    except Exception as e:  # diagnostics only
        out["_q_through_pile"] = str(e)
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    ans = {k: a[k] for k in KEYS}
    assert abs(a["_q_in_ft3_per_d_per_ft"] - a["_q_out_ft3_per_d_per_ft"]) < 1e-5 * a["_q_in_ft3_per_d_per_ft"]
    assert P["tw"] - 1e-6 <= a["_head_min"] and a["_head_max"] <= P["hw"] + 1e-6      # no over- or undershoot
    (REF / TID / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps({k: v for k, v in a.items() if k != "_base_heads"}, indent=1))
    print("wall time s:", round(time.time() - t0, 1))
