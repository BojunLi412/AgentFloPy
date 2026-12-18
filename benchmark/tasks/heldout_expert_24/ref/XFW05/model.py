"""XFW05 reference model: conversion of a legacy MODFLOW-USG (DISU, LPF) wellfield model to MODFLOW 6 with the
legacy LPF formulation preserved (VARIABLECV, SS_CONFINED_ONLY, VKA as Kh/Kv ratio).  Feet / days.
Writes answer.json."""
import os, sys, json, csv, argparse, shutil
import numpy as np
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XFW05"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 0.133680556 * 1440.0
CFS = 86400.0
L = 12500.0

CFG = dict(
    variablecv=True,          # LPF: CV from the saturated thickness of a water-table cell
    ss_confined_only=True,    # LPF: Ss only when a convertible cell is fully saturated
    vka_ratio=True,           # LAYVKA = 1: VKA is Kh/Kv  (trap: Kv = HK * VKA)
    ihc_from_ivc=True,        # IHC = 1 - IVC (trap: IVC copied into IHC)
    ss_first=True, strt=(962.0, 961.0),
    nstp=(30, 30), tsmult=(1.1, 1.05),
    newton=False,
    grid=None,                # alternative grid dict (verification)
    obs_drawdown=False,       # trap: drawdown from MF6 OBS 'drawdown' (STRT - h)
)


def read_inputs():
    g = json.load(open(os.path.join(INP, "legacy_disu_grid.json")))
    lpf = list(csv.DictReader(open(os.path.join(INP, "legacy_lpf_layers.csv"))))
    wells = list(csv.DictReader(open(os.path.join(INP, "wells_and_piezometers.csv"))))
    return g, lpf, wells


def node_at(g, x, y, layer):
    ncpl = g["nodelay"][0]
    best = None
    for n in range((layer - 1) * ncpl, layer * ncpl):
        a = g["area"][n]
        h = 0.5 * np.sqrt(a)       # square cells
        if abs(g["xc"][n] - x) <= h + 1e-6 and abs(g["yc"][n] - y) <= h + 1e-6:
            best = n
            break
    if best is None:
        raise ValueError("point not in grid")
    return best


def build(ws, cfg):
    cfg = dict(CFG, **cfg)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    g, lpf, wells = read_inputs()
    if cfg["grid"] is not None:
        g = cfg["grid"]
    nodes, ncpl = g["nodes"], g["nodelay"][0]
    ja = [m - 1 for m in g["ja"]]
    ivc = g["ivc"]
    ihc = [(1 - v) if cfg["ihc_from_ivc"] else v for v in ivc]
    # diagonal entries are placeholders
    p = 0
    for n in range(nodes):
        ihc[p] = 1
        p += g["iac"][n]
    sim = flopy.mf6.MFSimulation(sim_name="xfw05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, time_units="days",
                          perioddata=[(1.0, 1, 1.0), (90.0, cfg["nstp"][0], cfg["tsmult"][0]),
                                      (640.0, cfg["nstp"][1], cfg["tsmult"][1])])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xfw05", save_flows=True,
                               newtonoptions="newton under_relaxation" if cfg["newton"] else None)
    flopy.mf6.ModflowGwfdisu(gwf, length_units="feet", nodes=nodes, nja=len(ja), top=g["top"], bot=g["bot"],
                             area=g["area"], iac=g["iac"], ja=ja, ihc=ihc, cl12=g["cl12"], hwva=g["fahl"])
    hk = np.array([float(lpf[0]["HK_ft_per_d"])] * ncpl + [float(lpf[1]["HK_ft_per_d"])] * ncpl)
    vka = np.array([float(lpf[0]["VKA"])] * ncpl + [float(lpf[1]["VKA"])] * ncpl)
    kv = hk / vka if cfg["vka_ratio"] else hk * vka
    icell = [int(lpf[0]["LAYTYP"])] * ncpl + [int(lpf[1]["LAYTYP"])] * ncpl
    npfkw = {"cvoptions": [(True, None)]} if cfg["variablecv"] else {}
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icell, k=hk, k33=kv, **npfkw)
    strt = [cfg["strt"][0]] * ncpl + [cfg["strt"][1]] * ncpl
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    ss = [float(lpf[0]["Ss_per_ft"])] * ncpl + [float(lpf[1]["Ss_per_ft"])] * ncpl
    sy = [float(lpf[0]["Sy"])] * ncpl + [float(lpf[1]["Sy"])] * ncpl
    stokw = dict(steady_state={0: True}, transient={1: True}) if cfg["ss_first"] else dict(transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=icell, ss=ss, sy=sy, ss_confined_only=cfg["ss_confined_only"], **stokw)
    # perimeter GHB in layer 2: 6 ft2/d per ft of boundary edge
    ghb = []
    for n in range(ncpl, 2 * ncpl):
        h = 0.5 * np.sqrt(g["area"][n])
        x, y = g["xc"][n], g["yc"][n]
        edge = 0.0
        for d_ in (x - h, L - (x + h), y - h, L - (y + h)):
            if abs(d_) < 1e-6:
                edge += 2 * h
        if edge > 0:
            ghb.append(((n,), 960.0, 6.0 * edge))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((n,), 5.0 / 12.0 / 365.25) for n in range(ncpl)])
    wel = [((node_at(g, float(w["x_ft"]), float(w["y_ft"]), int(w["layer"])),), -float(w["rate_gpm"]) * GPM)
           for w in wells if w["type"] == "pumping well"]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: wel})
    obs = {w["id"]: node_at(g, float(w["x_ft"]), float(w["y_ft"]), int(w["layer"]))
           for w in wells if w["type"] == "observation"}
    flopy.mf6.ModflowUtlobs(gwf, continuous={"xfw05.obs.csv": [("pz1_dd", "drawdown", (obs["PZ-1S"],))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xfw05.hds", budget_filerecord="xfw05.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gwf, dict(g=g, obs=obs, ncpl=ncpl, cfg=cfg)


def extract(ws, gwf, info):
    hds = gwf.output.head()
    kk = hds.get_kstpkper()
    h0, h90, h2 = (hds.get_data(kstpkper=k).ravel() for k in (kk[0], kk[1], kk[2]))
    pz = info["obs"]["PZ-1S"]
    pzd = info["obs"]["PZ-1D"]
    # downward leakage from layer 1 to layer 2 at the end (sum over vertical connections)
    g = info["g"]
    cbc = gwf.output.budget()
    fja = cbc.get_data(text="FLOW-JA-FACE", kstpkper=kk[2])[0].ravel()
    ncpl = info["ncpl"]
    leak = 0.0
    p = 0
    for n in range(ncpl):
        for q in range(p + 1, p + g["iac"][n]):
            m = g["ja"][q] - 1
            if m == n + ncpl:                       # vertical connection to the cell below
                leak += -fja[q]                     # flowja(n->m) < 0 means flow out of n into m
        p += g["iac"][n]
    dd90, dd2 = float(h0[pz] - h90[pz]), float(h0[pz] - h2[pz])
    if info["cfg"]["obs_drawdown"]:
        o = np.atleast_1d(np.genfromtxt(os.path.join(ws, "xfw05.obs.csv"), delimiter=",", names=True))
        t = o["time"]
        dd90 = float(o["PZ1_DD"][np.argmin(abs(t - 91.0))])
        dd2 = float(o["PZ1_DD"][-1])
    return {"pz1_dh_ss_ft": round(float(h0[pz] - h0[pzd]), 4), "pz1_dd_90d_ft": round(dd90, 4),
            "pz1_dd_2yr_ft": round(dd2, 4), "_leakage_2yr_cfs": round(leak / CFS, 5)}


def run(ws, cfg=None):
    sim, gwf, info = build(ws, cfg or {})
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))
    return extract(ws, gwf, info)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default=os.path.join(HERE, "run"))
    ap.add_argument("--out", default=os.path.join(HERE, "answer.json"))
    a = ap.parse_args()
    ans = run(a.ws)
    json.dump(ans, open(a.out, "w"), indent=2)
    print(json.dumps(ans, indent=2))
