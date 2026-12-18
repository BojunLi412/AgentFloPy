"""XSS14: generator of the Alkali Flat basin flow model (steady GWF on a DISU grid with pinched-out layers).

Own code for the unstructured grid: node numbering, IAC/JA/IHC/CL12/HWVA/ANGLDEGX, vertices and cell2d.
Used by make_inputs.py (the delivered model, nref = vref = 1) and by verify.py (refined grids).

Units: metres and years.  x east, y north, origin at the south-west corner of the 36 km x 24 km frame.

Hydrogeologic units (nominal layers, top to bottom); a unit that does not exist at a place has no cell there:
  1 UF   upper basin fill (water table)             present where the bedrock is below 1225 m
  2 CLAY playa clay lens                            centre of the basin only
  3 LF1  lower basin fill, upper half               where the fill below UF (and the clay) is at least 40 m thick
  4 LF2  lower basin fill, lower half               where that fill is at least 160 m thick
  5 CU   carbonate aquifer, upper 250 m             west of the termination line x = xcarb(y); crops out in the ranges
  6 CD   carbonate aquifer, lower 250 m             same
Cells are connected horizontally within a nominal layer and vertically to the next existing cell below
(so UF sits directly on CU where clay and lower fill are absent, etc.).
"""
from __future__ import annotations
import numpy as np

LX, LY = 36000.0, 24000.0
UNITS = {1: "upper_fill", 2: "playa_clay", 3: "lower_fill", 4: "lower_fill", 5: "carbonate", 6: "carbonate"}
LAYNAME = {1: "UF", 2: "CLAY", 3: "LF1", 4: "LF2", 5: "CU", 6: "CD"}
OUTLINE_KM = [(1.5, 3.0), (4.0, 0.5), (12.0, 0.0), (24.0, 0.0), (31.0, 2.0), (35.5, 7.0), (36.0, 14.0), (33.0, 20.0),
              (27.0, 23.5), (18.0, 24.0), (8.0, 24.0), (3.0, 21.0), (0.5, 15.0), (0.0, 8.0)]
PLAYA = (24.0, 10.0, 4.5, 4.5)          # centre x, y, semi-axes (km)
CLAYL = (25.0, 10.0, 8.0, 6.5)          # clay lens
WELLS_KM = [("IW-1", 14.5, 8.5), ("IW-2", 15.5, 10.5), ("IW-3", 16.5, 12.5), ("IW-4", 15.5, 13.5), ("IW-5", 17.5, 9.5),
            ("IW-6", 13.5, 11.5)]
# tunable numbers of the flow system (m, yr)
P = dict(k_uf_west=1100.0, k_uf_floor=300.0, k_uf_east=450.0, k_clay=4.0, k33_clay=1.0, k_lf1=180.0, k_lf2=30.0,
         k_cu=1200.0, k_cd=400.0, k_fault=400.0, k33_fault=120.0,
         playa_rate=0.40, playa_ext=4.0, phr_rate=0.25, phr_ext=5.0, phr_land_max=1262.0,
         ghb_in_head=1305.0, ghb_in_len=15000.0, ghb_out_head=1260.0, ghb_out_len=20000.0,
         drn_ws=3.0, drn_seep=1.0)
WELL_Q = {"IW-1": 620000.0, "IW-2": 710000.0, "IW-3": 540000.0, "IW-4": 480000.0, "IW-5": 650000.0, "IW-6": 400000.0}


# ---------------------------------------------------------------- surfaces (x, y in km; elevations in m)
def land(x, y):
    z = 1250.0 + 300.0 * np.clip((20.0 - x) / 20.0, 0, None) ** 1.4 + 90.0 * np.clip((x - 31.0) / 5.0, 0, None) ** 1.6
    r = np.sqrt(((x - PLAYA[0]) / PLAYA[2]) ** 2 + ((y - PLAYA[1]) / PLAYA[3]) ** 2)      # 1 at the playa edge
    z = z + 14.0 * np.clip(r - 1.0, 0, None) ** 1.3                                         # the floor rises away from the playa
    return z + 2.5 * np.clip(np.abs(y - 10.0) - 4.5, 0, None) ** 1.2


def fill_depth(x, y):
    yy = ((y - 11.0) / 13.0) ** 2
    s = np.where(x < 22.0, 1.0 - ((x - 22.0) / 21.0) ** 2 - yy, 1.0 - ((x - 22.0) / 14.0) ** 2 - yy)
    return 40.0 + 900.0 * np.clip(s, 0, None)


def xcarb(y):
    return 23.0 + 1.5 * np.sin(y / 4.0)


def ell(x, y, e):
    return ((x - e[0]) / e[2]) ** 2 + ((y - e[1]) / e[3]) ** 2


def clay_thickness(x, y):
    g = np.clip(1.0 - ell(x, y, CLAYL), 0, None)
    return 50.0 * g ** 0.7


def in_polygon(x, y, poly):
    x, y = np.asarray(x, float), np.asarray(y, float)
    inside = np.zeros(x.shape, bool)
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        cond = ((y1 > y) != (y2 > y))
        with np.errstate(divide="ignore", invalid="ignore"):
            xin = (x2 - x1) * (y - y1) / (y2 - y1) + x1
        inside ^= cond & (x < xin)
    return inside


def hetero(x, y, seed, amp):
    """Smooth multiplicative heterogeneity (sum of sines with seeded phases), a function of position only."""
    rng = np.random.default_rng(seed)
    f = np.zeros_like(np.asarray(x, float))
    for _ in range(7):
        kx, ky = rng.uniform(-0.9, 0.9, 2)
        ph = rng.uniform(0, 2 * np.pi)
        f = f + rng.uniform(0.5, 1.0) * np.sin(kx * x + ky * y + ph)
    return np.exp(amp * f / 2.0)


# ---------------------------------------------------------------- grid
def build_grid(nref=1, vref=1):
    """Return a dict with every array of the DISU grid and of the packages (all per node, 0-based node index)."""
    dx = 1000.0 / nref
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xe = np.linspace(0.0, LX, ncol + 1)
    ye = np.linspace(LY, 0.0, nrow + 1)          # rows count from the north
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = 0.5 * (ye[:-1] + ye[1:])
    X, Y = np.meshgrid(xc, yc)                    # (nrow, ncol), metres
    xk, yk = X / 1000.0, Y / 1000.0
    zl = np.round(land(xk, yk), 2)
    zb = np.round(zl - fill_depth(xk, yk), 2)     # base of the basin fill = top of bedrock
    inside = in_polygon(xk, yk, OUTLINE_KM)
    carb = xk < xcarb(yk)
    tcl = np.round(clay_thickness(xk, yk), 2)

    # cells of every column: (nominal layer, top, bot)
    top = np.full((6, nrow, ncol), np.nan)
    bot = np.full((6, nrow, ncol), np.nan)
    for i in range(nrow):
        for j in range(ncol):
            if not inside[i, j]:
                continue
            has_uf = zb[i, j] <= 1225.0
            if not has_uf and not carb[i, j]:
                continue                                    # basement at or above the water table: no cell
            z = zl[i, j]
            if has_uf:
                ufb = max(zb[i, j], min(zl[i, j] - 150.0, 1225.0))
                tc = tcl[i, j] if tcl[i, j] >= 12.0 else 0.0
                tlf = ufb - tc - zb[i, j]
                if tlf < 40.0:                              # too little fill below: the upper fill takes it all
                    ufb, tc, tlf = zb[i, j], 0.0, 0.0
                top[0, i, j], bot[0, i, j] = z, ufb
                z = ufb
                if tc > 0:
                    top[1, i, j], bot[1, i, j] = z, z - tc
                    z = z - tc
                if tlf > 0:
                    if tlf >= 160.0:
                        mid = round(z - 0.5 * tlf, 2)
                        top[2, i, j], bot[2, i, j] = z, mid
                        top[3, i, j], bot[3, i, j] = mid, zb[i, j]
                    else:
                        top[2, i, j], bot[2, i, j] = z, zb[i, j]
                    z = zb[i, j]
            if carb[i, j]:
                cub = min(zb[i, j] - 250.0, 1180.0)
                top[4, i, j], bot[4, i, j] = z, cub        # z = land surface where the carbonate crops out
                top[5, i, j], bot[5, i, j] = cub, cub - 250.0
    exists = ~np.isnan(top)

    # vertical refinement (verification only): every cell except the uppermost one of a column (the water-table cell)
    # is split into vref equal parts (sub index s = 0 top .. vref-1)
    # node numbering: nominal layer by nominal layer (and sub-layer), rows from the north, columns from the west
    nsub = np.zeros((6, nrow, ncol), int)
    for i in range(nrow):
        for j in range(ncol):
            first = True
            for k in range(6):
                if exists[k, i, j]:
                    nsub[k, i, j] = 1 if first else vref
                    first = False
    node = -np.ones((6, vref, nrow, ncol), int)
    n = 0
    lay_l, sub_l, row_l, col_l, top_l, bot_l = [], [], [], [], [], []
    for k in range(6):
        for s in range(vref):
            for i in range(nrow):
                for j in range(ncol):
                    if s < nsub[k, i, j]:
                        node[k, s, i, j] = n
                        n += 1
                        t, b, ns = top[k, i, j], bot[k, i, j], nsub[k, i, j]
                        lay_l.append(k + 1); sub_l.append(s); row_l.append(i); col_l.append(j)
                        top_l.append(round(t - (t - b) * s / ns, 4)); bot_l.append(round(t - (t - b) * (s + 1) / ns, 4))
    nodes = n
    lay, sub, row, col = map(np.array, (lay_l, sub_l, row_l, col_l))
    ntop, nbot = np.array(top_l), np.array(bot_l)
    area = np.full(nodes, dx * dx)

    # connections: horizontal within a nominal layer; if two neighbours are split differently (refined grids only),
    # every pair of sub-cells that overlap vertically is connected as a vertically staggered connection (IHC = 2)
    con = [dict() for _ in range(nodes)]            # con[n][m] = (ihc, cl_n, hwva, angle)
    for k in range(6):
        for i in range(nrow):
            for j in range(ncol):
                A = [node[k, s, i, j] for s in range(nsub[k, i, j])]
                if not A:
                    continue
                for di, dj, ang in ((0, 1, 0.0), (-1, 0, 90.0), (0, -1, 180.0), (1, 0, 270.0)):   # E, N, W, S
                    ii, jj = i + di, j + dj
                    if not (0 <= ii < nrow and 0 <= jj < ncol):
                        continue
                    B = [node[k, s, ii, jj] for s in range(nsub[k, ii, jj])]
                    if not B:
                        continue
                    if len(A) == len(B):
                        for a, b in zip(A, B):
                            con[a][b] = (1, 0.5 * dx, dx, ang)
                    else:
                        for a in A:
                            for b in B:
                                if min(ntop[a], ntop[b]) - max(nbot[a], nbot[b]) > 1e-6:
                                    con[a][b] = (2, 0.5 * dx, dx, ang)
    for i in range(nrow):
        for j in range(ncol):
            stack = [node[k, s, i, j] for k in range(6) for s in range(vref) if node[k, s, i, j] >= 0]
            for a, b in zip(stack[:-1], stack[1:]):
                assert a < b and abs(nbot[a] - ntop[b]) < 1e-6, (a, b, nbot[a], ntop[b])
                con[a][b] = (0, 0.5 * (ntop[a] - nbot[a]), dx * dx, 0.0)
                con[b][a] = (0, 0.5 * (ntop[b] - nbot[b]), dx * dx, 0.0)
    iac, ja, ihc, cl12, hwva, angx = [], [], [], [], [], []
    for a in range(nodes):
        ms = sorted(con[a])
        iac.append(len(ms) + 1)
        ja.append(a); ihc.append(1); cl12.append(0.0); hwva.append(0.0); angx.append(0.0)
        for m in ms:
            h, c, w, g = con[a][m]
            ja.append(m); ihc.append(h); cl12.append(c); hwva.append(w); angx.append(g)
    iac, ja, ihc = np.array(iac), np.array(ja), np.array(ihc)
    cl12, hwva, angx = np.array(cl12), np.array(hwva), np.array(angx)

    # vertices (only those used) and cell2d (one entry per node, vertices clockwise from the north-west corner)
    vid = -np.ones((nrow + 1, ncol + 1), int)
    used = np.zeros((nrow + 1, ncol + 1), bool)
    colex = exists.any(axis=0)
    for i in range(nrow):
        for j in range(ncol):
            if colex[i, j]:
                used[i:i + 2, j:j + 2] = True
    verts = []
    for i in range(nrow + 1):
        for j in range(ncol + 1):
            if used[i, j]:
                vid[i, j] = len(verts)
                verts.append([len(verts), float(xe[j]), float(ye[i])])
    cell2d = []
    for a in range(nodes):
        i, j = row[a], col[a]
        cell2d.append([a, float(xc[j]), float(yc[i]), 4, int(vid[i, j]), int(vid[i, j + 1]), int(vid[i + 1, j + 1]),
                       int(vid[i + 1, j])])

    g = dict(nref=nref, vref=vref, dx=dx, nrow=nrow, ncol=ncol, nodes=nodes, nja=int(iac.sum()), lay=lay, sub=sub,
             row=row, col=col, top=ntop, bot=nbot, area=area, iac=iac, ja=ja, ihc=ihc, cl12=cl12, hwva=hwva,
             angldegx=angx, vertices=verts, cell2d=cell2d, x=xc[col], y=yc[row], node=node, land=zl, zb=zb,
             colex=colex, xc=xc, yc=yc)
    # the uppermost node of each column
    topnode = -np.ones((nrow, ncol), int)
    for i in range(nrow):
        for j in range(ncol):
            st = [node[k, 0, i, j] for k in range(6) if node[k, 0, i, j] >= 0]
            if st:
                topnode[i, j] = st[0]
    g["topnode"] = topnode
    return g


# ---------------------------------------------------------------- properties and stresses
def properties(g):
    x, y, lay = g["x"] / 1000.0, g["y"] / 1000.0, g["lay"]
    f_fill, f_carb = hetero(x, y, 11, 0.55), hetero(x, y, 23, 0.45)
    k = np.zeros(g["nodes"])
    k33 = np.zeros(g["nodes"])
    uf = lay == 1
    kuf = np.where(x < 22.0, P["k_uf_floor"] + (P["k_uf_west"] - P["k_uf_floor"]) * np.clip((20.0 - x) / 20.0, 0, 1),
                   P["k_uf_floor"] + (P["k_uf_east"] - P["k_uf_floor"]) * np.clip((x - 30.0) / 5.0, 0, 1))
    k[uf] = (kuf * f_fill)[uf]; k33[uf] = k[uf] / 20.0
    cl = lay == 2
    k[cl] = P["k_clay"]; k33[cl] = P["k33_clay"]
    for L, kb in ((3, P["k_lf1"]), (4, P["k_lf2"])):
        m = lay == L
        k[m] = (kb * f_fill)[m]; k33[m] = k[m] / 100.0
    for L, kb in ((5, P["k_cu"]), (6, P["k_cd"])):
        m = lay == L
        k[m] = (kb * f_carb)[m]; k33[m] = k[m] / 5.0
    # fault zone at the carbonate termination below Warm Springs: a vertical conduit through the fill
    fz = spring_zone(x, y) & (lay <= 4)
    k[fz] = P["k_fault"]; k33[fz] = P["k33_fault"]
    sig = lambda a: np.array([float(f"{v:.4g}") for v in a])
    return sig(k), sig(k33), fz


def spring_zone(x, y):
    """Warm Springs: the 1 km wide strip along the western (carbonate) side of the termination, 14 km < y < 17 km
    (the fault zone at the north-western margin of the playa)."""
    return (x >= xcarb(y) - 1.0) & (x < xcarb(y)) & (y > 14.0) & (y < 17.0)


def meadow_zone(x, y):
    """Phreatophyte meadows: the valley floor above and just east of the carbonate aquifer (artesian discharge area)."""
    return x < xcarb(y) + 2.0


def stresses(g):
    """Lists of package entries (0-based nodes).  Willow Seeps: two cells at the south-western edge of the playa."""
    x, y, lay, sub = g["x"] / 1000.0, g["y"] / 1000.0, g["lay"], g["sub"]
    nodes, dx, area = g["nodes"], g["dx"], g["area"]
    k, k33, fz = properties(g)
    thick = g["top"] - g["bot"]
    istop = np.zeros(nodes, bool)
    istop[g["topnode"][g["topnode"] >= 0]] = True
    zland = g["land"][g["row"], g["col"]]
    out = {}
    # recharge: carbonate ranges (cells where the carbonate crops out), rate increasing with elevation; low eastern hills
    rch = []
    for n in np.where(istop)[0]:
        if lay[n] == 5:
            r = float(np.clip(0.010 + 0.00016 * (zland[n] - 1280.0), 0.006, 0.070))
            rch.append((int(n), round(r, 4), "mountain_front"))
        elif x[n] > 31.5:
            rch.append((int(n), 0.008, "eastern_hills"))
    out["rch"] = rch
    # evapotranspiration: playa (bare, shallow extinction) and the phreatophyte ring around it and at the springs
    evt = []
    sz = spring_zone(x, y)
    for n in np.where(istop)[0]:
        if ell(x[n], y[n], PLAYA) < 1.0:
            evt.append((int(n), float(zland[n]), P["playa_rate"], P["playa_ext"], "playa"))
        elif zland[n] <= P["phr_land_max"] and meadow_zone(x[n], y[n]):   # meadows along the fault zone
            evt.append((int(n), float(round(zland[n] - 0.5, 2)), P["phr_rate"], P["phr_ext"], "phreatophytes"))
    out["evt"] = evt
    # springs: Warm Springs (fault zone) and Willow Seeps at the southern sill
    drn = []
    for n in np.where(istop & sz)[0]:
        drn.append((int(n), float(round(zland[n] - 4.0, 2)), float(P["drn_ws"] * area[n]), "warm_springs"))
    for n in np.where(istop & (y > 5.0) & (y < 7.0) & (x > 20.0) & (x < 21.0))[0]:
        drn.append((int(n), float(round(zland[n] - 3.8, 2)), float(P["drn_seep"] * area[n]), "willow_seeps"))
    out["drn"] = drn
    # head-dependent boundaries of the carbonate aquifer: inflow from the valley to the north, outflow to the south
    ghb = []
    ymax, ymin = y.max(), y.min()
    for n in np.where((lay >= 5) & (y > ymax - 1e-6) & (x > 6.0) & (x < 16.0))[0]:
        ghb.append((int(n), P["ghb_in_head"], float(f"{k[n] * dx * thick[n] / P['ghb_in_len']:.4g}"), "underflow_in"))
    for n in np.where((lay >= 5) & (y < ymin + 1e-6) & (x > 14.0) & (x < 24.0))[0]:
        ghb.append((int(n), P["ghb_out_head"], float(f"{k[n] * dx * thick[n] / P['ghb_out_len']:.4g}"), "underflow_out"))
    out["ghb"] = ghb
    # irrigation wells (present day): screened in the upper fill and the upper half of the lower fill
    wel = []
    for name, wx, wy in WELLS_KM:
        col_ = np.where((np.abs(x - wx) < dx / 2000.0 + 1e-9) & (np.abs(y - wy) < dx / 2000.0 + 1e-9) & np.isin(lay, (1, 3)))[0]
        # one plan cell (the one that contains the well); split the rate by transmissivity of the screened cells
        d2 = (x[col_] - wx) ** 2 + (y[col_] - wy) ** 2
        col_ = col_[d2 < d2.min() + 1e-9]
        rc = np.unique(np.stack([g["row"][col_], g["col"][col_]], 1), axis=0)
        col_ = col_[(g["row"][col_] == rc[0, 0]) & (g["col"][col_] == rc[0, 1])]
        t = k[col_] * thick[col_]
        for n, tt in zip(col_, t):
            wel.append((int(n), -round(WELL_Q[name] * tt / t.sum(), 1), name))
    out["wel"] = wel
    return out, k, k33


def write_gwf(ws, g, strt, wells=True, ims="tight", name="alkali", newton=True):
    """Write a complete steady GWF simulation (text files) with flopy; returns (sim, stresses)."""
    import flopy
    st, k, k33 = stresses(g)
    sim = flopy.mf6.MFSimulation(sim_name="alkali_flat", sim_ws=str(ws), exe_name="mf6")
    sim.simulation_data.float_precision = 10
    flopy.mf6.ModflowTdis(sim, time_units="years", nper=1, perioddata=[(1.0, 1, 1.0)])
    if ims == "tight":
        flopy.mf6.ModflowIms(sim, print_option="summary", outer_dvclose=1e-8, outer_maximum=500, inner_maximum=300,
                             inner_dvclose=1e-10, rcloserecord=[1e-4, "strict"], linear_acceleration="bicgstab",
                             under_relaxation="dbd", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
                             under_relaxation_gamma=0.2, under_relaxation_momentum=0.0,
                             relaxation_factor=0.97, filename=f"{name}.ims")
    else:
        flopy.mf6.ModflowIms(sim, print_option="summary", filename=f"{name}.ims", **ims)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True, newtonoptions="newton" if newton else None)
    flopy.mf6.ModflowGwfdisu(gwf, length_units="meters", nodes=g["nodes"], nja=g["nja"], nvert=len(g["vertices"]),
                             top=g["top"], bot=g["bot"], area=g["area"], iac=g["iac"], ja=g["ja"], ihc=g["ihc"],
                             cl12=g["cl12"], hwva=g["hwva"], angldegx=g["angldegx"], vertices=g["vertices"],
                             cell2d=g["cell2d"])
    flopy.mf6.ModflowGwfnpf(gwf, save_flows=True, save_specific_discharge=True, save_saturation=True, icelltype=1,
                            k=k, k33=k33)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfrch(gwf, pname="rch", save_flows=True, boundnames=True, maxbound=len(st["rch"]),
                            stress_period_data={0: [(n, r, b) for n, r, b in st["rch"]]})
    flopy.mf6.ModflowGwfevt(gwf, pname="evt", save_flows=True, boundnames=True, maxbound=len(st["evt"]), nseg=1,
                            stress_period_data={0: [(n, s, r, d, b) for n, s, r, d, b in st["evt"]]})
    flopy.mf6.ModflowGwfdrn(gwf, pname="drn", save_flows=True, boundnames=True, maxbound=len(st["drn"]),
                            stress_period_data={0: [(n, e, c, b) for n, e, c, b in st["drn"]]})
    flopy.mf6.ModflowGwfghb(gwf, pname="ghb", save_flows=True, boundnames=True, maxbound=len(st["ghb"]),
                            stress_period_data={0: [(n, h, c, b) for n, h, c, b in st["ghb"]]})
    if wells:
        flopy.mf6.ModflowGwfwel(gwf, pname="wel", save_flows=True, boundnames=True, maxbound=len(st["wel"]),
                                stress_period_data={0: [(n, q, b) for n, q, b in st["wel"]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    return sim, st
