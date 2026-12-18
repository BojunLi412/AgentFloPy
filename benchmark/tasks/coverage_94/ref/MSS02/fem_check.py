"""Independent check of MSS02: a small finite-element solution (bilinear squares, full conductivity tensor) of the same
boundary-value problem, written without MODFLOW.  The river levels are imposed on the bed surface (z = 500 ft); the
sheet pile is an internal interface with leakance K/thickness (doubled nodes, linear interface elements), single node
at the pile toe.

    fem(d) -> dict(seepage_gpm_per_100ft, uplift_head_p1_ft, uplift_force_kip_per_ft)   with node spacing d [ft]
The heads for P1 and for the uplift force are read 0.25 ft below the base, where the reference model has the centres
of its top cells."""
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS02")
from model import P, CMS_TO_FTD, FT3D_TO_GPM, GAMMA_W


def ke_square(K):
    """4x4 stiffness of a bilinear square element (any side length: in 2-D it does not depend on the size)."""
    g = 1.0 / np.sqrt(3.0)
    ke = np.zeros((4, 4))
    for xi in (-g, g):
        for eta in (-g, g):
            # nodes: 0 (-1,-1), 1 (1,-1), 2 (1,1), 3 (-1,1); derivatives with respect to xi, eta (J = a/2 * I)
            dN = 0.25 * np.array([[-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)],
                                  [-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)]])
            ke += dN.T @ K @ dN       # (2/a)^2 from the gradients cancels (a/2)^2 from the area element
    return ke


def fem(d, p=None, dip_sign=1.0):
    p = dict(P, **(p or {}))
    nx = int(round(p["L"] / d)) + 1
    nz = int(round((p["z_bed"] - p["z_base"]) / d)) + 1
    x = np.arange(nx) * d
    z = p["z_base"] + np.arange(nz) * d
    nid = lambda i, j: i * nz + j
    # doubled nodes on the pile (x = heel, z above the toe): right-hand copies get new numbers
    iw = int(round(p["x_heel"] / d))
    jtoe = int(round((p["z_pile_toe"] - p["z_base"]) / d))
    right = {j: nx * nz + (j - jtoe - 1) for j in range(jtoe + 1, nz)}
    ntot = nx * nz + len(right)
    th = np.radians(-p["dip_deg"] * dip_sign)        # K11 axis descends toward +x
    kp, kn = p["kpar_low"] * CMS_TO_FTD, p["knorm_low"] * CMS_TO_FTD
    c, s = np.cos(th), np.sin(th)
    K_low = np.array([[kp * c * c + kn * s * s, (kp - kn) * s * c], [(kp - kn) * s * c, kp * s * s + kn * c * c]])
    K_up = np.diag([p["kh_up"] * CMS_TO_FTD, p["kv_up"] * CMS_TO_FTD])
    ke_low, ke_up = ke_square(K_low), ke_square(K_up)
    rows, cols, vals = [], [], []
    ie, je = np.meshgrid(np.arange(nx - 1), np.arange(nz - 1), indexing="ij")
    ie, je = ie.ravel(), je.ravel()
    n0, n1, n2, n3 = nid(ie, je), nid(ie + 1, je), nid(ie + 1, je + 1), nid(ie, je + 1)
    # elements just right of the pile use the right-hand copies of the pile nodes
    for arr, jj in ((n0, je), (n3, je + 1)):
        m = (ie == iw) & (jj > jtoe)
        arr[m] = np.array([right[j] for j in jj[m]])
    conn = np.stack([n0, n1, n2, n3], axis=1)
    zmid = z[je] + 0.5 * d
    for ke, m in ((ke_up, zmid > p["z_unit"]), (ke_low, zmid < p["z_unit"])):
        cm = conn[m]
        rows.append(np.repeat(cm, 4, axis=1).ravel()); cols.append(np.tile(cm, (1, 4)).ravel())
        vals.append(np.tile(ke.ravel(), len(cm)))
    # interface (leaky pile): segments from the toe node (single) up to the bed
    cl = p["k_pile"] * CMS_TO_FTD / (p["t_pile_in"] / 12.0)
    m2 = cl * d * np.array([[1 / 3, 1 / 6], [1 / 6, 1 / 3]])
    for j in range(jtoe, nz - 1):
        La, Lb = nid(iw, j), nid(iw, j + 1)
        Ra, Rb = right.get(j, La), right[j + 1]
        dof = [La, Ra, Lb, Rb]; sg = [1.0, -1.0, 1.0, -1.0]; jj = [0, 0, 1, 1]
        for a in range(4):
            for b in range(4):
                rows.append([dof[a]]); cols.append([dof[b]]); vals.append([sg[a] * sg[b] * m2[jj[a], jj[b]]])
    A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ntot, ntot)).tocsr()
    # fixed heads on the bed surface
    top = nz - 1
    fixed = {}
    for i in range(nx):
        if x[i] <= p["x_heel"] + 1e-9:
            fixed[nid(i, top)] = p["hw"]              # includes the upstream copy of the pile head
        elif x[i] >= p["x_toe"] - 1e-9:
            fixed[nid(i, top)] = p["tw"]
    fid = np.array(sorted(fixed)); fval = np.array([fixed[k] for k in fid])
    free = np.setdiff1d(np.arange(ntot), fid)
    h = np.zeros(ntot); h[fid] = fval
    rhs = -A[free][:, fid] @ fval
    h[free] = spla.spsolve(A[free][:, free].tocsc(), rhs)
    react = A[fid] @ h
    q_in = float(react[fval == p["hw"]].sum())        # ft3/d per ft
    q_out = float(-react[fval == p["tw"]].sum())

    def head(xp, zp, side="R"):
        """bilinear interpolation (points under the base are on the downstream side of the pile)"""
        i = min(int(xp // d), nx - 2); j = min(int((zp - p["z_base"]) // d), nz - 2)
        tx, tz = (xp - x[i]) / d, (zp - z[j]) / d
        ids = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
        if i == iw and side == "R":
            ids[0] = right.get(j, ids[0]); ids[3] = right.get(j + 1, ids[3])
        w = [(1 - tx) * (1 - tz), tx * (1 - tz), tx * tz, (1 - tx) * tz]
        return float(sum(wi * h[k] for wi, k in zip(w, ids)))
    dref = P["d"]
    zc = p["z_bed"] - 0.5 * dref
    xb = np.arange(p["x_heel"] + 0.5 * dref, p["x_toe"], dref)
    assert len(xb) == 120
    uplift = sum((head(xx, zc) - p["z_bed"]) * dref for xx in xb) * GAMMA_W / 1000.0
    return {"seepage_gpm_per_100ft": q_in * 100 * FT3D_TO_GPM, "uplift_head_p1_ft": head(p["x_p1"], zc),
            "uplift_force_kip_per_ft": uplift, "_q_out_gpm_per_100ft": q_out * 100 * FT3D_TO_GPM,
            "_head_p1_at_base_level": head(p["x_p1"], p["z_bed"]), "_hmin": float(h.min()), "_hmax": float(h.max()),
            "_nodes": ntot}


if __name__ == "__main__":
    for d in (2.0, 1.0, 0.5):
        print(d, fem(d), flush=True)
