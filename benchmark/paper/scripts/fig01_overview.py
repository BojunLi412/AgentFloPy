"""Fig. 1: overview of AgentFloPy (drawn by code; units are millimetres on the page).

Left to right: the request, the agent (six steps between the skills library and the tools), the result.
Everything shown is Case 1 (development task HTR01, Section 4.4.1):
  request     the wording of the task
  plume       paper/data/example1_fields.npz (reference model of the task, cis-DCE in layer 1)
  values      paper/data/example1_runs.json, run of the agent with Opus 5.5
  FACTS       read from that run folder (bench3_runs/opus_abl_full/HTR01): the four skills the request selected,
              the length of the FloPy script the agent wrote, the MODFLOW 6 input files of its model; time and cost
              as in Section 4.4.1
"""
import json
import math

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.patches import Circle, PathPatch, Polygon
from matplotlib.path import Path
from matplotlib.transforms import Affine2D

import figstyle as S

FACTS = {"skills_used": ["flow", "solute", "wells", "reactions"], "script_lines": 104, "input_files": 44,
         "minutes": 17, "usd": 1.39}

S.setup()
H = 98.0
fig, ax = S.canvas(S.W2, H * S.MM, xmax=190)
fig.set_dpi(300)                                           # measure text at the resolution of the saved file
R = fig.canvas.get_renderer()
EC = "#bdbcb7"
BLUE_E, AQUA_E = "#a9c8ee", "#9fd9c3"
TOP, BOT = 85.0, 3.0
C1, C2, C3 = (2.0, 39.5), (46.5, 138.0), (145.0, 188.0)
YF = 49.0                                                   # height of the flow line
NB = " "


def text_w(s, fs, weight="normal", style="normal"):
    """Width of a text in millimetres (the axis spans the page width)."""
    t = ax.text(0, 0, s, fontsize=fs, fontweight=weight, fontstyle=style)
    w = t.get_window_extent(renderer=R).width / fig.dpi * 25.4
    t.remove()
    return w


def wrap(s, width, fs, **kw):
    lines, cur = [], ""
    for word in s.split(" "):                                # a no-break space keeps two words together
        new = f"{cur} {word}".strip()
        if cur and text_w(new, fs, **kw) > width:
            lines.append(cur)
            cur = word
        else:
            cur = new
    return "\n".join(lines + [cur])


def pills(x, y, xmax, names, ec, total=None, marked=(), fc_marked=S.BLUE, fs=6.0, h=4.3, gap=1.3, pad=1.3):
    """A row of name tags. With `total`, the tags that do not fit are counted in a closing note."""
    shown = 0
    for i, name in enumerate(names):
        w = text_w(name, fs) + 2 * pad
        room = text_w(f"and {total - i - 1} more", fs, style="italic") + gap + 0.6 if total else 0.0
        if x + w + room > xmax:
            assert total and name not in marked, f"tag does not fit: {name}"
            break
        on = name in marked
        S.box(ax, x, y, w, h, fc=fc_marked if on else "white", ec=fc_marked if on else ec, lw=0.6, r=1.0)
        S.label(ax, x + w / 2, y + h / 2 - 0.72, name, va="baseline", fs=fs, color="white" if on else S.INK2,
                weight="bold" if on else "normal")
        x += w + gap
        shown += 1
    if total:
        S.label(ax, x + 0.6, y + h / 2 - 0.72, f"and {total - shown} more", va="baseline", fs=fs, color=S.INK2, ha="left", style="italic")


def chevron(x0, x1, y, color=S.INK2):
    """A filled block arrow between two columns."""
    xm = x1 - 3.0
    ax.add_patch(Polygon([(x0, y - 1.25), (xm, y - 1.25), (xm, y - 2.9), (x1, y), (xm, y + 2.9), (xm, y + 1.25), (x0, y + 1.25)],
                         closed=True, fc=color, ec="none", zorder=6))


def tick(x, y, color=S.AQUA):
    ax.plot([x, x + 0.9, x + 2.5], [y, y - 1.0, y + 1.3], color=color, lw=1.3, solid_capstyle="round", solid_joinstyle="round", zorder=6)


# ------------------------------------------------------------------ column headers
for (x0, x1), title, sub in ((C1, "Request", "a problem in natural language"),
                             (C2, "AgentFloPy", "one LLM session in a sandbox builds, runs and checks the model"),
                             (C3, "Result", "a checked model and the values")):
    assert text_w(sub, 6.3) < x1 - x0, sub
    S.label(ax, x0 + 0.3, 93.4, title, ha="left", va="baseline", weight="bold", fs=8.8, color=S.INK)
    S.label(ax, x0 + 0.3, 89.2, sub, ha="left", va="baseline", fs=6.3, color=S.INK2)

# ------------------------------------------------------------------ request
S.box(ax, C1[0], 27.5, C1[1] - C1[0], TOP - 27.5, fc="white", r=1.6)
quote = (f"“A dry-cleaning solvent leak has fed PCE to a two-layer aquifer for decades{NB}… A supply well{NB}… pumps 150{NB}US{NB}gpm, "
         f"35{NB}% from layer{NB}1 and 65{NB}% from layer{NB}2{NB}… At steady state, what is the cis-DCE concentration in the water the "
         "supply well delivers, and at what rate is TCE discharged from the aquifer into the creek?”")
QFS = 6.6
ax.text(C1[0] + 2.6, TOP - 3.4, wrap(quote, C1[1] - C1[0] - 5.2, QFS, style="italic"), ha="left", va="top", fontsize=QFS,
        fontstyle="italic", color=S.INK, linespacing=1.4, zorder=5)
S.label(ax, C1[0] + 2.6, 30.6, "from the request of Case 1", ha="left", fs=6.0, color=S.MUTED)
S.label(ax, (C1[0] + C1[1]) / 2, 24.2, "+", fs=9, color=S.INK2)
S.box(ax, C1[0], BOT, C1[1] - C1[0], 17.5, fc="white", r=1.6)
S.label(ax, C1[0] + 2.6, 16.9, "Optional", ha="left", weight="bold", fs=6.8, color=S.INK)
S.label(ax, C1[0] + 2.6, 13.4, "the files of an existing\nMODFLOW 6 model", ha="left", va="top", fs=6.3, color=S.INK2)

# ------------------------------------------------------------------ the agent
S.box(ax, C2[0], BOT, C2[1] - C2[0], TOP - BOT, fc="#fbfaf8", ec=EC, lw=0.9, r=2)
bx0, bx1 = C2[0] + 3, C2[1] - 3

# skills library (knowledge)
S.box(ax, bx0, 66.0, bx1 - bx0, 16.0, fc=S.BLUE_T, ec=BLUE_E, r=1.4)
S.label(ax, bx0 + 2.6, 77.5, "Skills library", ha="left", va="baseline", weight="bold", fs=7.6, color=S.INK)
S.label(ax, bx0 + 2.6 + text_w("Skills library", 7.6, "bold") + 2.0, 77.5, "modeling knowledge tested by simulation", ha="left",
        va="baseline", fs=6.3, color=S.INK2)
pills(bx0 + 2.6, 68.4, bx1 - 2.0, FACTS["skills_used"] + ["heat", "particles", "density", "subsidence", "streams", "lakes"], BLUE_E,
      total=25, marked=FACTS["skills_used"])

# tools (checks)
S.box(ax, bx0, 6.0, bx1 - bx0, 16.0, fc=S.AQUA_T, ec=AQUA_E, r=1.4)
S.label(ax, bx0 + 2.6, 17.5, "Tools", ha="left", va="baseline", weight="bold", fs=7.6, color=S.INK)
S.label(ax, bx0 + 2.6 + text_w("Tools", 7.6, "bold") + 2.0, 17.5, "fixed programs for the steps an LLM should not improvise", ha="left",
        va="baseline", fs=6.3, color=S.INK2)
pills(bx0 + 2.6, 8.4, bx1 - 2.0, ["convert units", "build model parts", "check the model", "read the answer"], AQUA_E, pad=1.05, gap=1.1)

# the six steps
steps = [("Plan the\nmodel", "processes,\npackages", S.INK),
         ("Load\nskills", "for the parts\ninvolved", S.BLUE),
         ("Write the\nmodel", "FloPy script,\nright units", S.INK),
         ("Run and\ncheck", "MODFLOW 6\nfix failures", S.INK),
         ("Read the\nanswer", "from the\noutput", S.INK),
         ("Final\ncheck", "mandatory\nat the end", S.AQUA)]
xs = np.linspace(C2[0] + 8.6, C2[1] - 8.6, len(steps))
rad = 2.75
ax.plot([C2[0] + 0.5, xs[0] - rad], [YF, YF], color=S.INK2, lw=0.9, zorder=4)
ax.plot([xs[-1] + rad, C2[1] - 0.5], [YF, YF], color=S.INK2, lw=0.9, zorder=4)
for i, (x, (title, sub, col)) in enumerate(zip(xs, steps)):
    ax.add_patch(Circle((x, YF), rad, fc=col, ec="none", zorder=5))
    S.label(ax, x, YF - 0.05, str(i + 1), fs=7.2, color="white", weight="bold", z=6)
    for k, line in enumerate(title.split("\n")):
        S.label(ax, x, YF - 6.5 - 2.95 * k, line, va="baseline", fs=6.7, weight="bold", color=S.INK)
    for k, line in enumerate(sub.split("\n")):
        assert text_w(line, 6.0) < xs[1] - xs[0] - 0.9, line
        S.label(ax, x, YF - 12.7 - 2.6 * k, line, va="baseline", fs=6.0, color=S.INK2)
    if i:
        S.arrow(ax, (xs[i - 1] + rad + 0.5, YF), (x - rad - 0.5, YF), lw=0.9, ms=6)

# knowledge comes in at step 2, the tools are called from step 3 on
S.arrow(ax, (xs[1], 65.7), (xs[1], YF + rad + 0.6), color=S.BLUE, lw=1.1, ms=7)
S.label(ax, xs[1] - 1.3, 59.6, f"{len(FACTS['skills_used'])} skills\nselected", ha="right", fs=6.0, color=S.INK2, style="italic")
for x in xs[2:]:
    S.arrow(ax, (x, 22.3), (x, YF - 17.3), color=S.AQUA, lw=1.1, ms=7)
# a failed final check sends the session back
y0, y1, rc = YF + rad + 0.5, YF + 9.4, 2.2
verts = [(xs[5], y0), (xs[5], y1 - rc), (xs[5], y1), (xs[5] - rc, y1), (xs[2] + rc, y1), (xs[2], y1), (xs[2], y1 - rc), (xs[2], y0 + 1.7)]
codes = [Path.MOVETO, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.LINETO]
ax.add_patch(PathPatch(Path(verts, codes), fc="none", ec=S.INK2, lw=0.9, ls=(0, (3.2, 2.2)), zorder=4))
ax.add_patch(Polygon([(xs[2] - 1.0, y0 + 1.9), (xs[2] + 1.0, y0 + 1.9), (xs[2], y0)], closed=True, fc=S.INK2, ec="none", zorder=4))
S.label(ax, (xs[2] + xs[5]) / 2, (y0 + y1) / 2 + 0.2, "a check fails: fix and run again", fs=6.0, color=S.INK2, style="italic")

chevron(C1[1] + 1.0, C2[0] - 0.8, YF)
chevron(C2[1] + 1.0, C3[0] - 0.8, YF)
S.label(ax, (C2[1] + C3[0]) / 2 + 0.2, YF + 5.0, "pass", fs=6.0, color=S.INK2, style="italic")

# ------------------------------------------------------------------ result
S.box(ax, C3[0], BOT, C3[1] - C3[0], TOP - BOT, fc="white", r=1.6)
ex = json.loads((S.DATA / "example1.json").read_text())
runs = json.loads((S.DATA / "example1_runs.json").read_text())["opus:full"]
F = np.load(S.DATA / "example1_fields.npz")
g = ex["grid"]
tx, tr = C3[0] + 2.6, C3[1] - 2.6

# the model as a block: the top face carries the simulated plume, the faces show the two layers
ANG, KY, VZ = math.radians(40), 0.80, 10.5                 # direction and shortening of the y axis, vertical exaggeration
SX, SY = KY * math.cos(ANG), KY * math.sin(ANG)
sc = (tr - tx) / (g["LX"] + SX * g["LY"])                  # millimetres per metre
block_h = sc * (SY * g["LY"] + VZ * g["top"])
BX, BY = tx, TOP - 5.6 - block_h


def P(x, y, z):
    return BX + sc * (x + SX * y), BY + sc * (SY * y + VZ * z)


LX, LY, zt, zm = g["LX"], g["LY"], g["top"], g["mid"]
for z0, z1, front, side in ((zm, zt, "#efebe1", "#e4dfd2"), (0.0, zm, "#e0d9c9", "#d3cbb8")):
    ax.add_patch(Polygon([P(0, 0, z0), P(LX, 0, z0), P(LX, 0, z1), P(0, 0, z1)], closed=True, fc=front, ec=S.MUTED, lw=0.45, zorder=3))
    ax.add_patch(Polygon([P(LX, 0, z0), P(LX, LY, z0), P(LX, LY, z1), P(LX, 0, z1)], closed=True, fc=side, ec=S.MUTED, lw=0.45, zorder=3))
S.label(ax, P(0, 0, (zm + zt) / 2)[0] + 1.2, P(0, 0, (zm + zt) / 2)[1] - 0.05, "layer 1", ha="left", fs=5.6, color=S.INK2)
S.label(ax, P(0, 0, zm / 2)[0] + 1.2, P(0, 0, zm / 2)[1] - 0.05, "layer 2", ha="left", fs=5.6, color=S.INK2)
cmap = LinearSegmentedColormap.from_list("seq", ["#f3f7fc", "#cfe0f6", "#8fb9ec", "#4a90de", "#1f5fb4", "#0f3a78"])
x00, y00 = P(0, 0, zt)
im = ax.imshow(np.clip(F["set_dce"][0] * 1000.0, 3, None), extent=[0, LX, 0, LY], origin="upper", cmap=cmap, norm=LogNorm(3, 3000),
               interpolation="nearest", aspect="auto", zorder=3)
im.set_transform(Affine2D.from_values(sc, 0, sc * SX, sc * SY, x00, y00) + ax.transData)
ax.set_xlim(0, 190); ax.set_ylim(0, H)
for x in np.arange(0, LX + 1, 75.0):                       # every fifth cell line
    ax.plot(*zip(P(x, 0, zt), P(x, LY, zt)), color="#9fb2c8", lw=0.2, alpha=0.7, zorder=4)
for y in np.arange(0, LY + 1, 75.0):
    ax.plot(*zip(P(0, y, zt), P(LX, y, zt)), color="#9fb2c8", lw=0.2, alpha=0.7, zorder=4)
ax.add_patch(Polygon([P(0, 0, zt), P(LX, 0, zt), P(LX, LY, zt), P(0, LY, zt)], closed=True, fc="none", ec=S.MUTED, lw=0.5, zorder=5))
ax.plot(*zip(P(g["creek_x"], 0, zt), P(g["creek_x"], LY, zt)), color=S.INK2, lw=0.9, ls=(0, (3, 1.6)), zorder=5)
cx, cy = P(g["creek_x"], LY, zt)
S.label(ax, cx + 0.4, cy + 1.5, "creek", fs=5.8, color=S.INK)
lx, ly = P(*g["leak_xy"], zt)
ax.plot([lx], [ly], marker="^", ms=4.0, mfc="white", mec=S.INK, mew=0.8, ls="none", zorder=7)
S.label(ax, lx - 1.6, ly + 0.1, "leak", ha="right", fs=5.8, color=S.INK)
wx, wy = P(*g["well_xy"], zt)
ax.plot([wx, wx], [wy, wy + 4.4], color=S.INK, lw=0.9, zorder=6, solid_capstyle="butt")
ax.plot([wx], [wy], marker="o", ms=3.8, mfc="white", mec=S.INK, mew=0.8, ls="none", zorder=7)
S.label(ax, wx, wy + 5.9, "supply well", fs=5.8, color=S.INK)
S.label(ax, tx, BY - 2.5, "the model and its cis-DCE plume", ha="left", fs=5.9, color=S.MUTED)

y = BY - 8.0
ax.plot([tx, tr], [y + 2.6, y + 2.6], color=S.GRID, lw=0.7)
S.label(ax, tx, y - 0.6, "Requested values", ha="left", weight="bold", fs=6.8, color=S.INK)
for val, what in ((f"{runs['cis_dce_supply_well_ug_per_L']:.1f} µg/L", "cis-DCE in the supply well"),
                  (f"{runs['tce_to_creek_kg_per_yr']:.2f} kg/yr", "TCE discharged to the creek")):
    y -= 6.3
    S.label(ax, tx, y, val, ha="left", weight="bold", fs=8.6, color=S.INK)
    S.label(ax, tx, y - 3.4, what, ha="left", fs=6.1, color=S.INK2)
    y -= 3.1
y -= 4.7
ax.plot([tx, tr], [y + 2.6, y + 2.6], color=S.GRID, lw=0.7)
S.label(ax, tx, y - 0.6, "Delivered with", ha="left", weight="bold", fs=6.8, color=S.INK)
for item, detail in (("MODFLOW 6 model", f"{FACTS['input_files']} files"), ("FloPy script", f"{FACTS['script_lines']} lines"),
                     ("source of every value", ""), ("report of the checks", "passed")):
    y -= 4.2
    tick(tx + 0.2, y - 0.1)
    S.label(ax, tx + 4.2, y - 0.78, item, ha="left", va="baseline", fs=6.3, color=S.INK2)
    if detail:
        assert tx + 4.2 + text_w(item, 6.3) + 1.5 + text_w(detail, 6.0) < tr, item
        S.label(ax, tr, y - 0.78, detail, ha="right", va="baseline", fs=6.0, color=S.MUTED)
y -= 5.6
ax.plot([tx, tr], [y + 2.9, y + 2.9], color=S.GRID, lw=0.7)
S.label(ax, tx, y - 0.75, "time and cost", ha="left", va="baseline", fs=6.0, color=S.INK2)
S.label(ax, tr, y - 0.75, f"{FACTS['minutes']} min, US${FACTS['usd']:.2f}", ha="right", va="baseline", fs=6.0, weight="bold", color=S.INK)
assert y > BOT + 1.8, y
print(S.save(fig, "fig01_overview"), "last text line at y =", round(y, 1), "block height", round(block_h, 1))
