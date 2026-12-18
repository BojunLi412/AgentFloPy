"""HFL06 reference: rotated valley model (DIS rotated in map space) with along-valley anisotropy,
a partial fault barrier and wells given in map (UTM) coordinates.

run(ws, angle1=0.0, azimuth_trap=False, rot_dir_trap=False, hydchr_trap=False)
  angle1        : ANGLE1 used in NPF (reference 0 - the anisotropy is aligned with the rotated grid)
  azimuth_trap  : grid rotation taken as the azimuth 55 deg instead of 90-55 = 35 deg
  rot_dir_trap  : map->model transform rotated the wrong way
  hydchr_trap   : gouge K used as HYDCHR
  fja_sign_trap : FLOW-JA-FACE taken as positive out of cell n
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
D, NCOL, NROW = 25.0, 120, 60            # model x along the valley (3000 m), y across (1500 m)
X0, Y0 = 612000.0, 4255000.0             # map coordinates of the grid's lower-left corner
AZ = 55.0                                # azimuth of the model +x axis (deg clockwise from north)
K_ALONG, K_ACROSS = 40.0, 8.0
TOP, BOT = 30.0, 0.0
H_UP, H_DOWN = 62.0, 50.0
KF, WF = 0.02, 0.4
RCH = 0.100 / 365.0


def model_to_map(xm, ym, ang):
    a = np.radians(ang)
    return X0 + xm * np.cos(a) - ym * np.sin(a), Y0 + xm * np.sin(a) + ym * np.cos(a)


def map_to_model(X, Y, ang):
    a = np.radians(ang)
    dx, dy = X - X0, Y - Y0
    return dx * np.cos(a) + dy * np.sin(a), -dx * np.sin(a) + dy * np.cos(a)


ANG_TRUE = 90.0 - AZ
# features defined in model space, published in map space (rounded to 0.1 m)
_W1 = model_to_map(1312.5, 712.5, ANG_TRUE)
_W2 = model_to_map(2187.5, 437.5, ANG_TRUE)
_OB = model_to_map(1987.5, 1062.5, ANG_TRUE)
_F0 = model_to_map(1800.0, 0.0, ANG_TRUE)
_F1 = model_to_map(1800.0, 1100.0, ANG_TRUE)
WELLS = [((round(_W1[0], 1), round(_W1[1], 1)), -15.0), ((round(_W2[0], 1), round(_W2[1], 1)), -10.0)]  # L/s
OBS = (round(_OB[0], 1), round(_OB[1], 1))
FAULT = ((round(_F0[0], 1), round(_F0[1], 1)), (round(_F1[0], 1), round(_F1[1], 1)))


def cell(xm, ym):
    i, j = int((NROW * D - ym) // D), int(xm // D)
    return min(max(i, 0), NROW - 1), min(max(j, 0), NCOL - 1)


def run(ws, angle1=0.0, azimuth_trap=False, rot_dir_trap=False, hydchr_trap=False, fja_sign_trap=False):
    ang = AZ if azimuth_trap else ANG_TRUE
    if rot_dir_trap:
        ang = -ang
    tf = lambda X, Y: map_to_model(X, Y, ang)
    sim = flopy.mf6.MFSimulation(sim_name="hfl06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab", inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT,
                            xorigin=X0, yorigin=Y0, angrot=ang)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K_ALONG, k22=K_ACROSS, angle1=angle1,
                            xt3doptions=("xt3d" if angle1 != 0.0 else None))
    flopy.mf6.ModflowGwfic(gwf, strt=55.0)
    chd = [[(0, i, 0), H_UP] for i in range(NROW)] + [[(0, i, NCOL - 1), H_DOWN] for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    wel = []
    for (X, Y), q in WELLS:
        i, j = cell(*tf(X, Y))
        wel.append([(0, i, j), q * 86.4])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    # fault: barrier on the column faces crossed by the fault segment (model space)
    (fx0, fy0), (fx1, fy1) = tf(*FAULT[0]), tf(*FAULT[1])
    pairs = []
    for i in range(NROW):
        yc = NROW * D - (i + 0.5) * D
        lo, hi = min(fy0, fy1), max(fy0, fy1)
        if not (lo < yc < hi):
            continue
        t = (yc - fy0) / (fy1 - fy0) if fy1 != fy0 else 0.0
        xf = fx0 + t * (fx1 - fx0)
        j = int(round(xf / D))                    # nearest column face
        if 1 <= j <= NCOL - 1:
            pairs.append(((0, i, j - 1), (0, i, j)))
    hc = KF if hydchr_trap else KF / WF
    if pairs:
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[a, b, hc] for a, b in pairs])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()[0]
    oi, oj = cell(*tf(*OBS))
    # flow through the barrier faces, positive down-valley (from column j-1 into column j)
    fja = gwf.output.budget().get_data(text="FLOW-JA-FACE")[0].ravel()
    grb = flopy.mf6.utils.MfGrdFile(os.path.join(ws, "gwf.dis.grb"))
    ia, ja = grb.ia, grb.ja
    qf = 0.0
    for (_, i, j0), (_, _, j1) in pairs:
        n, m = i * NCOL + j0, i * NCOL + j1
        for p in range(ia[n] + 1, ia[n + 1]):
            if ja[p] == m:
                qf += fja[p] if fja_sign_trap else -fja[p]   # flow-ja-face > 0 is into n; n -> m is down-valley
    return {"h_obs_m": float(h[oi, oj]), "q_fault_m3_per_d": float(qf), "_nbarrier": len(pairs)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans, WELLS, OBS, FAULT)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
