"""Generate XFW05 inputs: the legacy MODFLOW-USG nested DISU grid (USG conventions: 1-based JA, IVC = 1 for
vertical connections), the legacy LPF layer settings, and the well / piezometer list.
Grid: 12,500 ft square, 500-ft base cells, the 2,500-ft wellfield block refined 4x4 to 125-ft cells, 2 layers."""
import os, json, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XFW05")
L = 12500.0
TOP, BOT1, BOT2 = 1000.0, 940.0, 860.0


def nested_cells(base=500.0, refine=4, block=(5000.0, 7500.0, 5000.0, 7500.0)):
    """Rectangles (x0, x1, y0, y1) of one layer: base cells outside the block, refined cells inside;
    ordered by row of decreasing y (top edge), then x."""
    cells = []
    nb = int(round(L / base))
    for i in range(nb):
        for j in range(nb):
            x0, x1 = j * base, (j + 1) * base
            y1, y0 = L - i * base, L - (i + 1) * base
            inside = block[0] <= x0 and x1 <= block[1] and block[2] <= y0 and y1 <= block[3]
            if not inside:
                cells.append((x0, x1, y0, y1))
            else:
                f = base / refine
                for a in range(refine):
                    for b in range(refine):
                        cells.append((x0 + b * f, x0 + (b + 1) * f, y1 - (a + 1) * f, y1 - a * f))
    cells.sort(key=lambda c: (-round(c[3], 6), -round(0.5 * (c[2] + c[3]), 6), round(c[0], 6)))
    return cells


def build_disu(cells, nlay=2, tops=(TOP, BOT1), bots=(BOT1, BOT2)):
    ncpl = len(cells)
    nodes = ncpl * nlay
    # horizontal neighbours within a layer
    nbr = [[] for _ in range(ncpl)]
    xs0 = {}
    for n, (x0, x1, y0, y1) in enumerate(cells):
        xs0.setdefault(round(x0, 6), []).append(n)
    ys0 = {}
    for n, (x0, x1, y0, y1) in enumerate(cells):
        ys0.setdefault(round(y0, 6), []).append(n)
    for n, (x0, x1, y0, y1) in enumerate(cells):
        for m in xs0.get(round(x1, 6), []):             # east neighbours share x = x1
            mx0, mx1, my0, my1 = cells[m]
            ov = min(y1, my1) - max(y0, my0)
            if ov > 1e-6:
                nbr[n].append((m, 0.5 * (x1 - x0), 0.5 * (mx1 - mx0), ov))
                nbr[m].append((n, 0.5 * (mx1 - mx0), 0.5 * (x1 - x0), ov))
        for m in ys0.get(round(y1, 6), []):             # north neighbours share y = y1
            mx0, mx1, my0, my1 = cells[m]
            ov = min(x1, mx1) - max(x0, mx0)
            if ov > 1e-6:
                nbr[n].append((m, 0.5 * (y1 - y0), 0.5 * (my1 - my0), ov))
                nbr[m].append((n, 0.5 * (my1 - my0), 0.5 * (y1 - y0), ov))
    iac, ja, ivc, cl12, fahl = [], [], [], [], []
    area = [(c[1] - c[0]) * (c[3] - c[2]) for c in cells]
    for k in range(nlay):
        for n in range(ncpl):
            node = k * ncpl + n
            row = [(node, 0, 0.0, 0.0)]
            if k > 0:
                row.append((node - ncpl, 1, 0.5 * (tops[k] - bots[k]), area[n]))
            for m, cln, clm, ov in sorted(nbr[n]):
                row.append((k * ncpl + m, 0, cln, ov))
            if k < nlay - 1:
                row.append((node + ncpl, 1, 0.5 * (tops[k] - bots[k]), area[n]))
            iac.append(len(row))
            for m, v, c, fa in row:
                ja.append(m)
                ivc.append(v)
                cl12.append(c)
                fahl.append(fa)
    top = [tops[k] for k in range(nlay) for _ in range(ncpl)]
    bot = [bots[k] for k in range(nlay) for _ in range(ncpl)]
    xc = [0.5 * (c[0] + c[1]) for c in cells] * nlay
    yc = [0.5 * (c[2] + c[3]) for c in cells] * nlay
    return dict(nodes=nodes, nlay=nlay, nodelay=[ncpl] * nlay, top=top, bot=bot, area=area * nlay,
                xc=xc, yc=yc, iac=iac, ja=ja, ivc=ivc, cl12=cl12, fahl=fahl, cells=cells)


WELLS = [("PW-1", 6062.5, 6437.5, 2, 250.0), ("PW-2", 6437.5, 6437.5, 2, 250.0),
         ("PW-3", 6062.5, 6062.5, 2, 250.0), ("PW-4", 6437.5, 6062.5, 2, 250.0)]
PIEZO = [("PZ-1S", 7062.5, 6187.5, 1), ("PZ-1D", 7062.5, 6187.5, 2), ("DW-7", 9250.0, 6250.0, 2)]


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    g = build_disu(nested_cells())
    usg = {k: g[k] for k in ("nodes", "nlay", "nodelay", "top", "bot", "area", "xc", "yc", "iac")}
    usg["ja"] = [m + 1 for m in g["ja"]]
    usg["ivc"] = g["ivc"]
    usg["cl12"] = [round(v, 4) for v in g["cl12"]]
    usg["fahl"] = [round(v, 4) for v in g["fahl"]]
    usg["description"] = ("Legacy MODFLOW-USG DISU grid (feet). Nodes are numbered layer by layer (layer 1 first). "
                          "JA lists 1-based node numbers; the first entry of each node's list is the node itself. "
                          "IVC = 1 marks a vertical connection, IVC = 0 a horizontal one (USG convention). CL12 = "
                          "distance from the node's centre to the shared face; FAHL = width of the shared face for "
                          "horizontal connections, horizontal area for vertical connections. Diagonal entries "
                          "(node to itself) carry zeros. xc, yc = cell-centre coordinates.")
    json.dump(usg, open(os.path.join(OUT, "legacy_disu_grid.json"), "w"))
    with open(os.path.join(OUT, "legacy_lpf_layers.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["layer", "unit", "LAYTYP", "LAYAVG", "CHANI", "LAYVKA", "HK_ft_per_d", "VKA", "Ss_per_ft", "Sy"])
        w.writerow([1, "soft organic silt (water-table unit)", 1, 0, 1.0, 1, 2.0, 200.0, 1.0e-3, 0.04])
        w.writerow([2, "outwash sand and gravel", 0, 0, 1.0, 1, 70.0, 10.0, 3.0e-6, 0.20])
    with open(os.path.join(OUT, "wells_and_piezometers.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "type", "x_ft", "y_ft", "layer", "rate_gpm"])
        for wid, x, y, lay, q in WELLS:
            w.writerow([wid, "pumping well", x, y, lay, q])
        for wid, x, y, lay in PIEZO:
            w.writerow([wid, "observation", x, y, lay, ""])
    print("nodes", g["nodes"], "per layer", len(g["cells"]), "nja", len(g["ja"]))
