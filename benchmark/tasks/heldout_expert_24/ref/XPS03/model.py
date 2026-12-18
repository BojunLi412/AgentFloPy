"""XPS03 reference: extensometer-site compaction with CSUB (head-based, delay + no-delay interbeds).

Units: feet and days.  1-D column (one 100 ft x 100 ft cell per layer):
  L1        upper aquifer 120 -> 20 ft amsl, constant water table 100 ft (CHD)
  L2..L7    confining clay 20 -> -40 ft, 6 x 10 ft layers, each fully occupied by a no-delay interbed
  L8        lower aquifer system -40 -> -400 ft: no-delay 72 ft, 4 delay beds x 25 ft, coarse 188 ft
  L9        lower aquifer system -400 -> -520 ft: no-delay 24 ft, 1 delay bed x 25 ft, coarse 71 ft
Lower-aquifer head (L8, L9) follows the hydrograph via a high-conductance GHB (CHD would switch CSUB off in
those cells).  Extensometer anchored at -400 ft measures compaction of L1..L8.

run_case(ws, **opts) options (defaults = reference):
  bc          'ghb' | 'chd'                  how the hydrograph is imposed in L8/L9
  head_based  True | False                   constant Ss (HEAD_BASED) vs MF6 default effective-stress form
  pcs_mode    'relative' (pcs0=-30 head offset) | 'abs_as_offset' (pcs0=70 entered without SPECIFIED option)
              | 'es_offset' (pcs0=+30 for the effective-stress formulation)
  units_fix   True (hydrograph metres -> feet) | False (use file values as feet)
  delay_geom  'per_bed' (thick 25, rnb n) | 'lumped' (thick n*25, rnb 1)
  ts_method   'linearend' | 'linear'
  nstp        time steps per annual stress period
  nclay       number of model layers for the confining clay
  ndelay      NDELAYCELLS
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "..", "inputs", "XPS03")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
LS = 120.0
H_UPPER = 100.0
PCH_ABS = 70.0

DEFAULTS = dict(bc="ghb", head_based=True, pcs_mode="relative", units_fix=True, delay_geom="per_bed",
                ts_method="linearend", nstp=12, nclay=6, ndelay=19, si_water=False)


def load():
    hy = pd.read_csv(os.path.join(INP, "hydrograph.csv"))
    inv = pd.read_csv(os.path.join(INP, "interbeds.csv")).set_index("unit")
    return hy, inv


def run_case(ws, **opts):
    o = dict(DEFAULTS)
    o.update(opts)
    hy, inv = load()
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    dates = pd.to_datetime(hy["date"])
    dtw = hy["depth_to_water_ft"].values.astype(float)
    if o["units_fix"]:
        dtw = dtw / FT                       # the column is metres despite its label
    head = LS - dtw
    t0 = dates.iloc[0]
    tts = (dates - t0).dt.days.values.astype(float)
    # annual stress periods 1 Oct -> 1 Oct
    perlen = np.diff(tts)
    tdis = [(float(p), o["nstp"], 1.0) for p in perlen]

    # layering
    nclay = o["nclay"]
    clay_top, clay_bot = 20.0, -40.0
    dz = (clay_top - clay_bot) / nclay
    botm = [20.0] + [clay_top - dz * (i + 1) for i in range(nclay)] + [-400.0, -520.0]
    nlay = len(botm)
    L8, L9 = nlay - 2, nlay - 1

    sim = flopy.mf6.MFSimulation(sim_name="xps03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                               outer_maximum=500, inner_maximum=500, linear_acceleration="bicgstab")
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=1, delr=100.0, delc=100.0, top=LS, botm=botm,
                            length_units="feet")
    kh = [50.0] + [1e-3] * nclay + [30.0, 30.0]
    kv = [5.0] + [inv.loc["confining_clay", "Kv_ft_per_d"]] * nclay + [3.0, 3.0]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1] + [0] * (nlay - 1), k=kh, k33=kv)
    flopy.mf6.ModflowGwfic(gwf, strt=H_UPPER)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1] + [0] * (nlay - 1), ss=0.0, sy=[0.2] + [0.0] * (nlay - 1),
                            transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), H_UPPER]], pname="CHD-UP")
    ts = [(float(t), float(h)) for t, h in zip(tts, head)]
    tsmeth = o["ts_method"]
    if o["bc"] == "ghb":
        p = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [[(L8, 0, 0), "hlow", 1.0e4],
                                                                 [(L9, 0, 0), "hlow", 1.0e4]]}, pname="GHB-LOW")
    else:
        p = flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(L8, 0, 0), "hlow"], [(L9, 0, 0), "hlow"]]},
                                    pname="CHD-LOW")
    p.ts.initialize(filename="hlow.ts", timeseries=ts, time_series_namerecord=["hlow"],
                    interpolation_methodrecord=[tsmeth])

    # CSUB
    c = inv
    if o["pcs_mode"] == "relative":
        pcs0 = -(H_UPPER - PCH_ABS)          # head offset, negative = overconsolidated (head-based)
    elif o["pcs_mode"] == "abs_as_offset":
        pcs0 = PCH_ABS                        # absolute head typed in without SPECIFIED_INITIAL_* option
    elif o["pcs_mode"] == "es_offset":
        pcs0 = +(H_UPPER - PCH_ABS)          # stress offset, positive = overconsolidated (effective stress)
    elif o["pcs_mode"] in ("abs_state_h0zero", "abs_state_h0abs"):
        pcs0 = PCH_ABS                        # absolute head with SPECIFIED_INITIAL_INTERBED_STATE
    pd_ = []
    ib = 0
    for k in range(1, 1 + nclay):
        pd_.append([ib, (k, 0, 0), "nodelay", pcs0, dz, 1.0, c.loc["confining_clay", "Skv_per_ft"],
                    c.loc["confining_clay", "Ske_per_ft"], 0.40, 0.0, 0.0, f"clay{k}"])
        ib += 1

    def add(kk, nd_unit, d_unit, tag):
        nonlocal ib
        pd_.append([ib, (kk, 0, 0), "nodelay", pcs0, c.loc[nd_unit, "total_thickness_ft"], 1.0,
                    c.loc[nd_unit, "Skv_per_ft"], c.loc[nd_unit, "Ske_per_ft"], 0.40, 0.0, 0.0, tag + "_nd"])
        ib += 1
        n = c.loc[d_unit, "number_of_beds"]
        b = c.loc[d_unit, "thickness_each_ft"]
        if o["delay_geom"] == "per_bed":
            thick, rnb = b, n
        else:
            thick, rnb = b * n, 1.0
        h0 = H_UPPER if o["pcs_mode"] == "abs_state_h0abs" else 0.0
        pd_.append([ib, (kk, 0, 0), "delay", pcs0, thick, rnb, c.loc[d_unit, "Skv_per_ft"],
                    c.loc[d_unit, "Ske_per_ft"], 0.40, c.loc[d_unit, "Kv_ft_per_d"], h0, tag + "_d"])
        ib += 1

    add(L8, "lower_upper_nodelay", "lower_upper_delay", "lu")
    add(L9, "lower_lower_nodelay", "lower_lower_delay", "ll")
    cg = np.zeros(nlay)
    cg[0] = 3e-6
    cg[L8] = 3e-6
    cg[L9] = 3e-6
    wat = {} if o["si_water"] else dict(gammaw=62.43, beta=2.227e-8)
    kw = dict(boundnames=True, ndelaycells=o["ndelay"], **wat,
              compaction_filerecord="csub.cmp", zdisplacement_filerecord="csub.zdis",
              compaction_inelastic_filerecord="csub.inel", compaction_coarse_filerecord="csub.cg",
              compaction_interbed_filerecord="csub.ib")
    if o["head_based"]:
        kw["head_based"] = True
    if o["pcs_mode"] in ("abs_state_h0zero", "abs_state_h0abs"):
        kw["specified_initial_interbed_state"] = True
    csub = flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=len(pd_), cg_ske_cr=cg, cg_theta=0.30, packagedata=pd_, **kw)
    ids = {r[-1]: r[0] + 1 for r in pd_}  # boundname -> 1-based interbed number (flopy does not shift obs IDs)
    csub.obs.initialize(filename="csub.obs", continuous={"csub_obs.csv": [
        ("lu_nd", "interbed-compaction", ids["lu_nd"]), ("ll_nd", "interbed-compaction", ids["ll_nd"]),
        ("cg8", "coarse-compaction", (L8, 0, 0)), ("cg9", "coarse-compaction", (L9, 0, 0))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, "\n".join(out[-15:])
    return post(ws, tts, dates, L8, L9, nclay)


def _at(f, t):
    times = np.array(f.get_times())
    i = int(np.argmin(np.abs(times - t)))
    assert abs(times[i] - t) < 1e-6, (times[i], t)
    return f.get_data(totim=times[i]).ravel()


def post(ws, tts, dates, L8, L9, nclay):
    zf = flopy.utils.HeadFile(os.path.join(ws, "csub.zdis"), text="CSUB-ZDISPLACE")
    inel = flopy.utils.HeadFile(os.path.join(ws, "csub.inel"), text="CSUB-INELASTIC")
    cmp_ = flopy.utils.HeadFile(os.path.join(ws, "csub.cmp"), text="CSUB-COMPACTION")
    hd = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    tidx = {d.year: t for d, t in zip(dates, tts)}
    t2012, t2016, t2020 = tidx[2012], tidx[2016], tidx[2020]
    z2020 = _at(zf, t2020)
    z2012 = _at(zf, t2012)
    z2016 = _at(zf, t2016)
    ext = lambda z: z[0] - z[L9]           # compaction of L1..L8 (anchor at top of L9 = -400 ft)
    c2020 = _at(cmp_, t2020)
    inel2020 = _at(inel, t2020)
    h2020 = _at(hd, t2020)
    ans = {
        "ext_compaction_1950_2020_ft": round(float(ext(z2020)), 4),
        "subsidence_1950_2020_ft": round(float(z2020[0]), 4),
        "ext_compaction_2012_2016_ft": round(float(ext(z2016) - ext(z2012)), 4),
        "ext_compaction_2016_2020_ft": round(float(ext(z2020) - ext(z2016)), 4),
        "clay_compaction_1950_2020_ft": round(float(c2020[1:1 + nclay].sum()), 4),
    }
    ans["_diag"] = {"head_L8_2020": float(h2020[L8]), "cmp_by_layer_2020": [round(float(v), 4) for v in c2020],
                    "inelastic_fraction_2020": round(float(inel2020.sum() / z2020[0]), 4)}
    return ans


if __name__ == "__main__":
    ans = run_case(os.path.join(HERE, "work", "ref"))
    diag = ans.pop("_diag")
    print(json.dumps(ans, indent=1), diag)
    out = dict(ans)
    out["verified"] = True
    out["issues"] = ["hydrograph.csv: depth_to_water_ft column is in metres (1950 value 6.10 = 20 ft, consistent "
                     "with the stated 1950 head of 100 ft amsl); converted to feet"]
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(out, f, indent=1)
