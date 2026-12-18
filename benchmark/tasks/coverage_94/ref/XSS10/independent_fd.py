"""XSS10: independent check of the graded numbers without MODFLOW and without flopy's Lgr.

The same two-grid system is assembled by hand as a conductance network (numpy / scipy sparse):
  * valley cells (12 m) outside the child block and child cells (4 m; the three upper valley layers split in two),
    K from the delivered arrays, K22 = 0.3 K for links in the north-south direction, K33 = 0.5 K for vertical links,
    harmonic conductance between cell centres;
  * links across the block faces: width of the child cell x thickness of the child cell / (6 m / K_valley + 2 m / K_child)
    (K22 on the north and south faces), and A / (18 m / K33_valley + 6 m / K33_child) at the base of the block;
    no ghost-node correction (its effect in the reference is 0.06 % of the gallery inflow);
  * reservoir and tailwater cells with prescribed head, abutment cells with their general-head boundary,
    drains (2e-6 m2/s per child cell, level 271 m) on the drain line, grouted cells isotropic with Lugeon x 1.3e-7;
  * steady state without curtain (day 0) and with the complete curtain (days 45 and 50 are at that state to within
    0.01 m), then the flood from day 52 with backward Euler and the step lengths of the request.
It reads the delivered model files with plain text parsing of the arrays through flopy's loader only for the input
arrays (K, ratios, Ss, idomain, boundary lists); geometry, exchange and solution are its own.

    python independent_fd.py   -> prints the numbers
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import model as M


def build(curtain: bool):
    panels, levels = M.read_inputs()
    P = M.load_parent()
    nlp, nrp, ncp = 4, 36, 40
    dxp, dxc = 12.0, 4.0
    ztp = np.array([270.0, 258.0, 240.0, 216.0]); zbp = np.array([258.0, 240.0, 216.0, 180.0])
    ztc = np.array([270.0, 264.0, 258.0, 249.0, 240.0, 228.0]); zbc = np.array([264.0, 258.0, 249.0, 240.0, 228.0, 216.0])
    kp_of = [0, 0, 1, 1, 2, 2]
    r0, r1, c0, c1 = 14, 22, 8, 32                       # 0-based slices of the block in the valley grid
    nlc, nrc, ncc = 6, (r1 - r0) * 3, (c1 - c0) * 3
    act = P["idomain"] == 1
    inblk = np.zeros_like(act); inblk[0:3, r0:r1, c0:c1] = True
    pact = act & ~inblk
    pid = -np.ones(act.shape, dtype=int); pid[pact] = np.arange(pact.sum())
    npar = int(pact.sum())
    cid = npar + np.arange(nlc * nrc * ncc).reshape(nlc, nrc, ncc)
    n = npar + nlc * nrc * ncc
    kx_p, r22, r33 = P["k"], P["k22"], P["k33"]
    kx_c = np.array([np.repeat(np.repeat(kx_p[kp_of[k], r0:r1, c0:c1], 3, 0), 3, 1) for k in range(nlc)])
    ky_p, kz_p = kx_p * r22, kx_p * r33
    ky_c = np.array([np.repeat(np.repeat(ky_p[kp_of[k], r0:r1, c0:c1], 3, 0), 3, 1) for k in range(nlc)])
    kz_c = np.array([np.repeat(np.repeat(kz_p[kp_of[k], r0:r1, c0:c1], 3, 0), 3, 1) for k in range(nlc)])
    ss_c = np.array([np.repeat(np.repeat(P["ss"][kp_of[k], r0:r1, c0:c1], 3, 0), 3, 1) for k in range(nlc)])
    # child coordinates
    xll, ytop = 2000.0 + c0 * dxp, 5000.0 + (nrp - r0) * dxp
    xc = xll + (np.arange(ncc) + 0.5) * dxc
    yc = ytop - (np.arange(nrc) + 0.5) * dxc
    zc = 0.5 * (ztc + zbc)
    if curtain:
        for p in panels:
            kg = p["residual_lugeon"] * M.LU
            jj = np.where((xc > p["east_from_m"]) & (xc < p["east_to_m"]))[0]
            ii = np.where((yc > M.N_CURTAIN[0]) & (yc < M.N_CURTAIN[1]))[0]
            kk = np.where((zc > p["bottom_elev_m"]) & (zc < p["top_elev_m"]))[0]
            for a in (kx_c, ky_c, kz_c):
                a[np.ix_(kk, ii, jj)] = kg
    I, J, V = [], [], []

    def link(a, b, c):
        a, b, c = np.ravel(a), np.ravel(b), np.ravel(c)
        ok = (a >= 0) & (b >= 0)
        a, b, c = a[ok], b[ok], c[ok]
        I.extend([a, b, a, b]); J.extend([b, a, a, b]); V.extend([c, c, -c, -c])

    harm = lambda a, b: 2.0 * a * b / (a + b)
    # valley grid
    bp = (ztp - zbp)[:, None, None] * np.ones((1, nrp, ncp))
    link(pid[:, :, :-1], pid[:, :, 1:], bp[:, :, :-1] * harm(kx_p[:, :, :-1], kx_p[:, :, 1:]))
    link(pid[:, :-1, :], pid[:, 1:, :], bp[:, :-1, :] * harm(ky_p[:, :-1, :], ky_p[:, 1:, :]))
    link(pid[:-1], pid[1:], dxp * dxp / (0.5 * bp[:-1] / kz_p[:-1] + 0.5 * bp[1:] / kz_p[1:]))
    # child grid
    bc = (ztc - zbc)[:, None, None] * np.ones((1, nrc, ncc))
    link(cid[:, :, :-1], cid[:, :, 1:], bc[:, :, :-1] * harm(kx_c[:, :, :-1], kx_c[:, :, 1:]))
    link(cid[:, :-1, :], cid[:, 1:, :], bc[:, :-1, :] * harm(ky_c[:, :-1, :], ky_c[:, 1:, :]))
    link(cid[:-1], cid[1:], dxc * dxc / (0.5 * bc[:-1] / kz_c[:-1] + 0.5 * bc[1:] / kz_c[1:]))
    # faces of the block
    nex = 0
    for k in range(nlc):
        kp = kp_of[k]
        for i in range(nrc):
            ip = r0 + i // 3
            for jc, jp, in ((0, c0 - 1), (ncc - 1, c1)):                       # west and east faces (x direction)
                c = dxc * bc[k, i, jc] / (6.0 / kx_p[kp, ip, jp] + 2.0 / kx_c[k, i, jc])
                link([pid[kp, ip, jp]], [cid[k, i, jc]], [c]); nex += 1
        for j in range(ncc):
            jp = c0 + j // 3
            for ic, ip in ((0, r0 - 1), (nrc - 1, r1)):                        # north and south faces (y direction)
                c = dxc * bc[k, ic, j] / (6.0 / ky_p[kp, ip, jp] + 2.0 / ky_c[k, ic, j])
                link([pid[kp, ip, jp]], [cid[k, ic, j]], [c]); nex += 1
    for i in range(nrc):
        for j in range(ncc):                                                   # base of the block
            ip, jp = r0 + i // 3, c0 + j // 3
            c = dxc * dxc / (18.0 / kz_p[3, ip, jp] + 6.0 / kz_c[5, i, j])
            link([pid[3, ip, jp]], [cid[5, i, j]], [c]); nex += 1
    assert nex == 2880
    A = sp.coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(n, n)).tocsr()
    diag_extra, rhs_extra = np.zeros(n), np.zeros(n)
    for r in P["ghb"]:
        a = pid[tuple(r["cellid"])]
        diag_extra[a] += r["cond"]; rhs_extra[a] += r["cond"] * r["bhead"]
    idr = np.where((yc > M.N_DRAIN - 2.0) & (yc < M.N_DRAIN + 2.0))[0]
    jdr = np.where((xc > M.E_DRAIN[0]) & (xc < M.E_DRAIN[1]))[0]
    kdr = np.where((zc > M.Z_DRAIN[1]) & (zc < M.Z_DRAIN[0]))[0]
    drn = cid[np.ix_(kdr, idr, jdr)].ravel()
    assert len(drn) == 132
    res = np.array([pid[tuple(r["cellid"])] for r in P["res"]])
    tw = np.array([pid[tuple(r["cellid"])] for r in P["tw"]])
    twh = np.array([r["head"] for r in P["tw"]])
    stor = np.zeros(n)
    stor[pid[pact]] = (P["ss"] * bp * dxp * dxp)[pact]
    stor[cid.ravel()] = (ss_c * bc * dxc * dxc).ravel()
    ia = cid[0, int((ytop - M.PZ_A[1]) // dxc), int((M.PZ_A[0] - xll) // dxc)]
    ib = cid[0, int((ytop - M.PZ_B[1]) // dxc), int((M.PZ_B[0] - xll) // dxc)]
    return dict(A=A, de=diag_extra, re=rhs_extra, drn=drn, res=res, tw=tw, twh=twh, stor=stor, ia=ia, ib=ib, n=n,
                levels=levels)


def solve_step(S, hres, hold=None, dt=None, drn_on=None):
    n = S["n"]
    fixed = np.zeros(n, bool); fixed[S["res"]] = True; fixed[S["tw"]] = True
    x = np.zeros(n); x[S["res"]] = hres; x[S["tw"]] = S["twh"]
    on = np.ones(len(S["drn"]), bool) if drn_on is None else drn_on
    for _ in range(10):
        d = S["de"].copy(); r = -S["re"].copy()
        d[S["drn"]] += M.DRAIN_COND * on
        r[S["drn"]] -= M.DRAIN_COND * on * M.DRAIN_LEVEL
        if dt is not None:
            d += S["stor"] / dt; r -= S["stor"] / dt * hold
        Am = (S["A"] - sp.diags(d)).tocsr()
        free = ~fixed
        x[free] = spla.spsolve(Am[free][:, free].tocsc(), r[free] - Am[free][:, fixed] @ x[fixed])
        new = x[S["drn"]] > M.DRAIN_LEVEL
        if (new == on).all():
            break
        on = new
    q = float(np.sum(M.DRAIN_COND * on * (x[S["drn"]] - M.DRAIN_LEVEL))) * 60000.0
    return x, q, on


def run():
    S0 = build(False)
    h0, q0, _ = solve_step(S0, 300.0)
    S1 = build(True)
    h1, q1, on = solve_step(S1, 300.0)
    out = {"pza_head_before_m": float(h0[S0["ia"]]), "pza_head_day45_m": float(h1[S1["ia"]]),
           "gallery_inflow_day50_L_per_min": q1, "_pzb_before": float(h0[S0["ib"]]), "_pzb_after": float(h1[S1["ib"]]),
           "_gallery_before": q0, "_drains_flowing": int(on.sum())}
    # flood: days 52-56 (steps 600 s doubling to 1800 s), then 56-60 (doubling to 21600 s)
    lv_t = np.array([d for d, _ in S1["levels"]]) * M.DAY
    lv_h = np.array([l for _, l in S1["levels"]])

    def steps(t0, t1, dmax):
        o, t, d = [], t0, M.DT0
        while t < t1 - 1e-6:
            d = min(d, dmax, t1 - t); o.append(d); t += d; d *= M.DTADJ
        return o
    t, h, peak, tpk = 52.0 * M.DAY, h1, -1e30, None
    for dt in steps(52.0 * M.DAY, 56.0 * M.DAY, M.DTMAX_FLOOD) + steps(56.0 * M.DAY, 60.0 * M.DAY, M.DTMAX_AFTER):
        t += dt
        h, q, on = solve_step(S1, float(np.interp(t, lv_t, lv_h)), hold=h, dt=dt, drn_on=on)
        if h[S1["ib"]] > peak:
            peak, tpk = float(h[S1["ib"]]), t / M.DAY
    out["pzb_peak_flood_m"] = peak
    out["_day_pzb_peak"] = tpk
    out["day_pza_below_280_m"] = None if out["pza_head_day45_m"] > M.TARGET_A else -1.0
    return out


if __name__ == "__main__":
    import json, time
    t0 = time.time()
    print(json.dumps(run(), indent=1), f"\n{time.time() - t0:.0f} s")
