"""HSP02 reference: 30-year pumping history (annual volumes, stepwise time series) in a layered basin; CSUB with the
effective-stress formulation, compression indices, unit weights -> specific gravities, delay lenses + no-delay aquitard."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
AF = 1233.48184                       # m3 per acre-foot
YR = 365.25
N, D = 31, 250.0
TOP, BOTM = 50.0, [25.0, 5.0, -55.0]
KH, KV = [20.0, 0.01, 2.5], [2.0, 0.0004, 0.25]
SY1 = 0.15
H1, H3 = 45.0, 44.0
GAMMA_W = 9.80665                     # kN/m3
UW_MOIST, UW_SAT = 18.0, 20.5         # kN/m3
SGM, SGS = UW_MOIST / GAMMA_W, UW_SAT / GAMMA_W
PCS_KPA = 40.0
LENS = dict(n=8, b=3.0, cc=0.35, cr=0.035, e0=0.9, kv=4.0e-6)       # kv m/d
AQT = dict(b=18.0, cc=0.25, cr=0.025, e0=0.8)
CG_CR, CG_THETA = 0.005, 0.30
PUMP_AF = [1400, 1520, 1640, 1760, 1880, 2000, 2080, 2160, 2240, 2320, 2400, 2440, 2480, 2520, 2560,
           2600, 2600, 2640, 2640, 2680] + [1000] * 10          # 1995 ... 2024, acre-ft/yr (whole field)
WELLS = [(15, 13), (15, 17)]          # two production wells 1 km apart, each half the field total
BENCH = (15, 15)                      # benchmark midway between the wells


def run(ws, sgm=SGM, sgs=SGS, pcs0=PCS_KPA / GAMMA_W, nlens=LENS["n"], blens=LENS["b"], steps_per_yr=12,
        output="total", ndelay=19):
    sim = flopy.mf6.MFSimulation(sim_name="hsp02", sim_ws=ws, exe_name=MF6)
    nyr = len(PUMP_AF)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (nyr * YR, nyr * steps_per_yr, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=[1, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=[H1, H3, H3])
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=0.0, sy=[SY1, 0.0, 0.0], steady_state={0: True},
                            transient={1: True})
    chd = []
    for i in range(N):
        for j in range(N):
            if i in (0, N - 1) or j in (0, N - 1):
                chd += [[(0, i, j), H1], [(2, i, j), H3]]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[(2, *w), "pump"] for w in WELLS]})
    ts = [(1.0 + y * YR, -PUMP_AF[y] * AF / YR / len(WELLS)) for y in range(nyr)] + [(1.0 + nyr * YR, 0.0)]
    ts = [(0.0, ts[0][1])] + ts
    wel.ts.initialize(filename="pump.ts", timeseries=ts, time_series_namerecord="pump",
                      interpolation_methodrecord="stepwise")
    pd, ib = [], 0
    for i in range(1, N - 1):
        for j in range(1, N - 1):
            pd.append([ib, (1, i, j), "nodelay", pcs0, AQT["b"], 1.0, AQT["cc"], AQT["cr"],
                       AQT["e0"] / (1 + AQT["e0"]), 0.0, 0.0]); ib += 1
            pd.append([ib, (2, i, j), "delay", pcs0, blens, float(nlens), LENS["cc"], LENS["cr"],
                       LENS["e0"] / (1 + LENS["e0"]), LENS["kv"], 0.0]); ib += 1
    flopy.mf6.ModflowGwfcsub(gwf, compression_indices=True, ndelaycells=ndelay, ninterbeds=len(pd),
                             cg_ske_cr=CG_CR, cg_theta=CG_THETA, sgm=sgm, sgs=sgs, packagedata=pd,
                             compaction_filerecord="csub.cmp", compaction_interbed_filerecord="csub_ib.cmp")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    txt = "CSUB-COMPACTION" if output == "total" else "CSUB-INTERBED"
    f = flopy.utils.HeadFile(os.path.join(ws, "csub.cmp" if output == "total" else "csub_ib.cmp"), text=txt)
    out = {}
    ftimes = np.array(f.get_times())
    near = lambda t: float(ftimes[np.argmin(np.abs(ftimes - t))])
    for yr_end, key in ((20, "subsidence_end2014_m"), (30, "subsidence_end2024_m")):
        c = f.get_data(totim=near(1.0 + yr_end * YR))
        out[key] = float(c[:, BENCH[0], BENCH[1]].sum() if output == "total" else c[2, BENCH[0], BENCH[1]])
    h = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    out["_dd3_2014"] = H3 - float(h.get_data(totim=near(1.0 + 20 * YR))[2, BENCH[0], BENCH[1]])
    out["_dd1_2014"] = H1 - float(h.get_data(totim=near(1.0 + 20 * YR))[0, BENCH[0], BENCH[1]])
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
