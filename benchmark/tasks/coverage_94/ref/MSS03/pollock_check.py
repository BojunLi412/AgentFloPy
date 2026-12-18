"""Independent check of the MSS03 travel times: Pollock's semi-analytical particle tracking written in Python, fed with
the cell-by-cell flows, heads and recharge of the reference GWF run (not with anything the PRT model wrote).

Assumptions (the same physics the task text describes): velocity = face flow / (porosity x saturated face area),
linear in each direction inside a cell; recharge enters through the top face of the top cells; the top of a
water-table cell is the water table; a particle stops when it enters a cell from which no water leaves through a
face (the well cell, the brook cells).

    track(ws, geo, p) -> (travel time [yr], destination) per release point"""
import sys
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS03")
from model import YEAR


def _exit(v1, v2, x, L):
    """Time to leave [0, L] from x when the velocity varies linearly from v1 (at 0) to v2 (at L); (time, side)."""
    A = (v2 - v1) / L
    vp = v1 + A * x
    tiny = 1e-14 * max(abs(v1), abs(v2), 1e-30)
    if abs(vp) <= tiny:
        # on a face with zero velocity: can still leave if the velocity grows away from it
        if x <= 1e-12 * L and v2 > tiny and abs(v1) <= tiny:
            return np.inf, 0
        if x >= L * (1 - 1e-12) and v1 < -tiny and abs(v2) <= tiny:
            return np.inf, 0
        return np.inf, 0
    if vp > 0:
        if v2 <= tiny:
            return np.inf, 0
        return ((L - x) / vp if abs(A) < 1e-30 or abs(v2 - vp) < 1e-14 * abs(vp) else np.log(v2 / vp) / A), 2
    if v1 >= -tiny:
        return np.inf, 0
    return (x / -vp if abs(A) < 1e-30 or abs(v1 - vp) < 1e-14 * abs(vp) else np.log(v1 / vp) / A), 1


def _move(v1, v2, x, L, t):
    A = (v2 - v1) / L
    vp = v1 + A * x
    if abs(A) < 1e-30:
        return x + vp * t
    return (vp * np.exp(A * t) - v1) / A


def track(ws, geo, p):
    nlay, nrow, ncol, dx = geo["nlay"], geo["nrow"], geo["ncol"], geo["dx"]
    h = flopy.utils.HeadFile(f"{ws}/gwf.hds").get_data()
    cbc = flopy.utils.CellBudgetFile(f"{ws}/gwf.cbc", precision="double")
    fja = cbc.get_data(text="FLOW-JA-FACE")[0]
    frf, fff, flf = flopy.mf6.utils.get_structured_faceflows(fja, grb_file=f"{ws}/gwf.dis.grb")
    # frf: flow to the cell on the right (+x); fff: flow to the cell in front (next row, -y); flf: flow to the cell below
    top = np.empty((nlay, nrow, ncol)); bot = np.empty((nlay, nrow, ncol))
    for k in range(nlay):
        bot[k] = geo["botm"][k]; top[k] = p["top"] if k == 0 else geo["botm"][k - 1]
    top[0] = np.minimum(top[0], h[0])                 # water table
    thick = top - bot
    por = np.array([p["por"][u] for u in geo["lay_of"]])
    rch = geo["rech"] * dx * dx                       # recharge through the top face of every top cell [m3/d]
    kgrav, iw, jw = geo["well"]
    out_t, out_d = [], []
    for (x0, y0, i, j) in geo["rel"]:
        k = 0
        # local coordinates: x east from the west face, s south from the north face, d down from the cell top
        x = x0 - j * dx; s = (p["Ly"] - y0) - i * dx; d = 0.0
        t = 0.0; dest = 0
        for _ in range(100000):
            n_ = por[k]; b = thick[k, i, j]
            qw = frf[k, i, j - 1] if j > 0 else 0.0; qe = frf[k, i, j]
            qn = fff[k, i - 1, j] if i > 0 else 0.0; qs = fff[k, i, j]
            qt = (flf[k - 1, i, j] if k > 0 else rch); qb = flf[k, i, j] if k < nlay - 1 else 0.0
            if qw >= 0 and qe <= 0 and qn >= 0 and qs <= 0 and qt >= 0 and qb <= 0:      # nothing leaves: a strong sink
                if k in kgrav and (i, j) == (iw, jw):
                    dest = 1
                elif geo["lay_of"][k] == 0 and j >= geo["jb"]:
                    dest = 2
                break
            vx1, vx2 = qw / (n_ * dx * b), qe / (n_ * dx * b)
            vs1, vs2 = qn / (n_ * dx * b), qs / (n_ * dx * b)
            vd1, vd2 = qt / (n_ * dx * dx), qb / (n_ * dx * dx)
            (tx, fx), (ts, fs), (td, fd) = _exit(vx1, vx2, x, dx), _exit(vs1, vs2, s, dx), _exit(vd1, vd2, d, b)
            te = min(tx, ts, td)
            if not np.isfinite(te):
                dest = 0; t = np.nan; break
            xn, sn, dn = _move(vx1, vx2, x, dx, te), _move(vs1, vs2, s, dx, te), _move(vd1, vd2, d, b, te)
            t += te
            z = top[k, i, j] - dn                    # absolute elevation
            if te == tx:
                j = j + 1 if fx == 2 else j - 1
                x = 0.0 if fx == 2 else dx; s = min(max(sn, 0.0), dx)
                d = min(max(top[k, i, j] - z, 0.0), thick[k, i, j])
            elif te == ts:
                i = i + 1 if fs == 2 else i - 1
                s = 0.0 if fs == 2 else dx; x = min(max(xn, 0.0), dx)
                d = min(max(top[k, i, j] - z, 0.0), thick[k, i, j])
            else:
                k = k + 1 if fd == 2 else k - 1
                d = 0.0 if fd == 2 else thick[k, i, j]
                x = min(max(xn, 0.0), dx); s = min(max(sn, 0.0), dx)
        out_t.append(t / YEAR); out_d.append(dest)
    return np.array(out_t), np.array(out_d)
