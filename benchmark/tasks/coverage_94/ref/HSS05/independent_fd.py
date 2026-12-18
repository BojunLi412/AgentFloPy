"""HSS05: independent check of the head, flow and volume keys without MODFLOW.

A plain finite-difference solver (numpy / scipy sparse, backward Euler) for the same request: confined flow in the
8-layer sand, harmonic conductances between cell centres, the river as prescribed head in column 1 of layers 1-4
(linear in time between the hydrograph records), and each relief well as one extra unknown (the water level in the
well) tied to its four screened cells by the radial-flow (Thiem) conductance 2 pi Kh b / ln(r_e / r_w) with the
effective radius of a square cell r_e = sqrt(dx dy / (8 pi)) (MF6 6.8.1 MAW; Peaceman's 0.14 sqrt(dx^2 + dy^2)
differs by 0.7 %), and to its outlet by the stated loss (250 gpm per ft), active only while the well level is above
the outlet.  It shares no code with model.py except the constants of the request and the input files.

    python independent_fd.py  ->  prints the four numbers (the stage by Manning's formula for the rectangular section)
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

import model as M


def run(dt_first=0.25, dt_later=2.0):
    hydro, wells = M.read_inputs()
    nlay, nrow, ncol, dx = 8, M.NROW, M.NCOL, M.DELR
    top = np.array(M.ELEV[:-1]); bot = np.array(M.ELEV[1:]); b = top - bot
    xc = (np.arange(ncol) + 0.5) * dx
    yc = M.LY - (np.arange(nrow) + 0.5) * dx
    kh = np.zeros((nlay, nrow, ncol))
    for k in range(nlay):
        kh[k] = M.KH_FT_D[k]
    ch = np.outer((yc > M.CH_Y[0]) & (yc < M.CH_Y[1]), (xc > M.CH_X[0]) & (xc < M.CH_X[1]))
    for k in range(4):
        kh[k][ch] = M.CH_KH_FT_D
    kh /= 24.0
    kv = kh / M.ANISO
    N = nlay * nrow * ncol
    idx = np.arange(N).reshape(nlay, nrow, ncol)
    rows, cols, vals = [], [], []

    def link(a, c, cond):
        a, c, cond = a.ravel(), c.ravel(), cond.ravel()
        rows.extend([a, c, a, c]); cols.extend([c, a, a, c]); vals.extend([cond, cond, -cond, -cond])

    bb = b[:, None, None] * np.ones((1, nrow, ncol))
    hx = bb[:, :, :-1] * 2 * kh[:, :, :-1] * kh[:, :, 1:] / (kh[:, :, :-1] + kh[:, :, 1:])      # width = length = dx
    link(idx[:, :, :-1], idx[:, :, 1:], hx)
    hy = bb[:, :-1, :] * 2 * kh[:, :-1, :] * kh[:, 1:, :] / (kh[:, :-1, :] + kh[:, 1:, :])
    link(idx[:, :-1, :], idx[:, 1:, :], hy)
    vz = dx * dx / (0.5 * bb[:-1] / kv[:-1] + 0.5 * bb[1:] / kv[1:])
    link(idx[:-1], idx[1:], vz)
    # wells
    act = [w for w in wells if w["status"] == "in service"]
    nw = len(act)
    re = np.sqrt(dx * dx / (8 * np.pi))
    fw = M.LOSS_GPM_PER_FT * M.GPM
    wconn = []
    for n, w in enumerate(act):
        i, j = int((M.LY - w["y_ft"]) // dx), int(w["x_ft"] // dx)
        for k in range(nlay):
            if top[k] <= w["screen_top_elev_ft"] + 1e-9 and bot[k] >= w["screen_bottom_elev_ft"] - 1e-9:
                c = 2 * np.pi * kh[k, i, j] * b[k] / np.log(re / M.WELL_RADIUS)
                a, wn = idx[k, i, j], N + n
                rows.extend([[a], [wn], [a], [wn]]); cols.extend([[wn], [a], [a], [wn]]); vals.extend([[c], [c], [-c], [-c]])
                wconn.append((n, a, c))
    A0 = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N + nw, N + nw)).tocsr()
    stor = np.concatenate([(M.SS * bb * dx * dx).ravel(), np.zeros(nw)])
    riv = idx[:4, :, 0].ravel()
    fixed = np.zeros(N + nw, bool); fixed[riv] = True
    free = ~fixed
    zout = np.array([w["outlet_elev_ft"] for w in act])
    # time steps: 0.05, 0.1, 0.2 then dt_first up to 48 h (the last one cut), then the same ramp up to dt_later
    def steps(t0, t1, dmax):
        out, t, d = [], t0, M.DT0
        while t < t1 - 1e-9:
            d = min(d, dmax, t1 - t)
            out.append(d); t += d; d *= M.DTADJ
        return out
    dts = steps(0.0, M.T_SPLIT, dt_first) + steps(M.T_SPLIT, M.T_END, dt_later)
    h = np.full(N + nw, M.H0)
    t, vol, rec = 0.0, 0.0, []
    on = np.zeros(nw, bool)
    ih, jh = int((M.LY - M.HEAD_XY[1]) // dx), int(M.HEAD_XY[0] // dx)
    for dt in dts:
        t += dt
        hriv = M.stage_at(hydro, t)
        for _ in range(20):
            d = stor / dt
            d[N:] += fw * on
            A = (A0 - sp.diags(d)).tocsr()
            rhs = -stor / dt * h
            rhs[N:] -= fw * on * zout
            x = h.copy(); x[riv] = hriv
            rhs_f = rhs[free] - A[free][:, fixed] @ x[fixed]
            x[free] = spla.spsolve(A[free][:, free].tocsc(), rhs_f)
            new = x[N:] > zout
            if (new == on).all():
                break
            on = new
        h = x
        q = float(np.sum(fw * on * (h[N:] - zout)))
        vol += q * dt
        rec.append((t, h[idx[0, ih, jh]], q))
    rec = np.array(rec)
    qpk = rec[:, 2].max()
    w_, n_, s_ = M.DITCH_W, M.DITCH_N, M.DITCH_S
    qcfs = qpk / 3600.0
    dpk = brentq(lambda d: 1.486 / n_ * w_ * d * (w_ * d / (w_ + 2 * d)) ** (2 / 3) * s_ ** 0.5 - qcfs, 1e-3, 10)
    stage = M.DITCH_INV_OUT + M.DITCH_S * (M.GAUGE_Y - M.Y_OUT) + dpk
    return {"peak_head_rw4_ft": float(rec[:, 1].max()), "peak_relief_flow_gpm": float(qpk / M.GPM),
            "peak_channel_stage_ft": float(stage), "relief_volume_acre_ft": float(vol / M.ACFT), "_nstep": len(dts)}


if __name__ == "__main__":
    import json, time
    t0 = time.time()
    print(json.dumps(run(), indent=1), f"\n{time.time() - t0:.0f} s")
