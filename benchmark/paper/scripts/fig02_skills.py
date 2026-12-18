"""Fig. 2: the skills library and the inside of one skill (drawn by code).

(a) the 25 skills by what they cover, with the MODFLOW 6 model type or package they belong to; the four skills
    that the request of Fig. 1 selected are marked (the list is checked against the skill folders of the toolkit);
(b) the four components of a skill and one rule with the pair of model runs behind it: the two concentration
    fields are computed by paper/scripts/run_rule_evidence.py, which reruns the toolkit's own experiment for the rule.
"""
import json
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, PowerNorm

import figstyle as S

S.setup()
TOOLKIT = Path(sys.argv[1]) if len(sys.argv) > 1 else S.PAPER.parents[1] / "toolkit"
# folder name -> (name shown, model type or package)
SKILLS = {"gwf": ("Groundwater\nflow", "GWF"), "gwt": ("Solute\ntransport", "GWT"), "gwe": ("Heat\ntransport", "GWE"),
          "prt": ("Particle\ntracking", "PRT"), "chf": ("Channel\nflow", "CHF"), "olf": ("Overland\nflow", "OLF"),
          "maw": ("Multiaquifer\nwells", "MAW"), "sfr": ("Streams", "SFR"), "lak": ("Lakes", "LAK"),
          "uzf": ("Unsaturated\nzone", "UZF"), "mvr": ("Water\nmover", "MVR"),
          "buy": ("Variable\ndensity", "BUY"), "csub": ("Subsidence", "CSUB"), "hfb": ("Flow\nbarriers", "HFB"),
          "ist": ("Dual domain\ntransport", "IST"), "reactive": ("Reactions", "MST"),
          "gwe-adv": ("Stream and\nlake heat", "SFE, LKE"), "props": ("Varying\nproperties", "TVK, TVS"),
          "timeseries": ("Time series\ninput", "TS, TAS"),
          "disv": ("Vertex\ngrids", "DISV"), "disu": ("Unstructured\ngrids", "DISU"), "exchange": ("Coupled\nmodels", "exchanges"),
          "iterate": ("Search and\nfitting", "repeated runs"), "api": ("Run\ncontrol", "API"),
          "recipes": ("Combined\npackages", "worked cases")}
GROUPS = [("Model types", ["gwf", "gwt", "gwe", "prt", "chf", "olf"]),
          ("Advanced stress packages", ["maw", "sfr", "lak", "uzf", "mvr"]),
          ("Processes and properties", ["buy", "csub", "hfb", "ist", "reactive", "gwe-adv", "props", "timeseries"])]
LAST_ROW = [("Grids and model coupling", ["disv", "disu", "exchange"]), ("Workflows", ["iterate", "api", "recipes"])]
SELECTED = {"gwf", "gwt", "maw", "reactive"}                  # the request of Fig. 1 (Case 1)
folders = {f.parent.name.replace("-builder", "") for f in (TOOLKIT / "skills_v2").glob("*-builder/SKILL.md")}
assert folders == set(SKILLS) and len(folders) == 25, folders ^ set(SKILLS)

H = 98.0
fig, ax = S.canvas(S.W2, H * S.MM, xmax=190)
fig.set_dpi(300)
R = fig.canvas.get_renderer()
BLUE_E = "#a9c8ee"


def text_w(s, fs, weight="normal", style="normal"):
    t = ax.text(0, 0, s, fontsize=fs, fontweight=weight, fontstyle=style)
    w = t.get_window_extent(renderer=R).width / fig.dpi * 25.4
    t.remove()
    return w


def wrap(s, width, fs, **kw):
    lines, cur = [], ""
    for word in s.split(" "):
        new = f"{cur} {word}".strip()
        if cur and text_w(new, fs, **kw) > width:
            lines.append(cur)
            cur = word
        else:
            cur = new
    return "\n".join(lines + [cur])


# ------------------------------------------------------------------ (a) the library
CW, CHT, GX = 19.5, 11.0, 1.3


def card(x, y, key):
    """One skill: its name and, smaller, the model type or package of MODFLOW 6."""
    name, code = SKILLS[key]
    on = key in SELECTED
    S.box(ax, x, y - CHT, CW, CHT, fc=S.BLUE if on else S.BLUE_T, ec=S.BLUE if on else BLUE_E, r=1.0)
    for k, line in enumerate(name.split("\n")):
        assert text_w(line, 6.2, "bold") < CW - 2.6, line
        S.label(ax, x + 1.4, y - 2.9 - 2.55 * k, line, ha="left", va="baseline", fs=6.2, weight="bold", color="white" if on else S.INK)
    S.label(ax, x + CW - 1.3, y - CHT + 1.25, code, ha="right", va="baseline", fs=5.4, color="#dce9fb" if on else S.MUTED)


S.label(ax, 2, H - 3.2, "(a) The 25 skills of the library", ha="left", va="baseline", weight="bold", fs=8.5, color=S.INK)
y = H - 8.6
for name, items in GROUPS:
    S.label(ax, 2, y, name, ha="left", va="baseline", fs=6.8, color=S.INK2)
    y -= 1.6
    for k, it in enumerate(items):
        if k and k % 6 == 0:
            y -= CHT + GX
        card(2 + (k % 6) * (CW + GX), y, it)
    y -= CHT + 5.4
for g, (name, items) in enumerate(LAST_ROW):
    x0 = 2 + g * 3 * (CW + GX)
    S.label(ax, x0, y, name, ha="left", va="baseline", fs=6.8, color=S.INK2)
    for k, it in enumerate(items):
        card(x0 + k * (CW + GX), y - 1.6, it)
y -= 1.6 + CHT + 3.4
S.box(ax, 2, y - 1.3, 3.6, 2.6, fc=S.BLUE, ec=S.BLUE, r=0.6)
S.label(ax, 7.0, y - 0.75, "selected for the request of Fig. 1", ha="left", va="baseline", fs=6.2, color=S.INK2)
assert y > 2.0, y

# ------------------------------------------------------------------ (b) inside one skill
X0, X1 = 127.5, 188.0
S.label(ax, X0, H - 3.2, "(b) Inside one skill: solute transport", ha="left", va="baseline", weight="bold", fs=8.5, color=S.INK)
S.box(ax, X0, 2.0, X1 - X0, H - 8.4, fc="#fbfaf8", r=2)
bx, bw = X0 + 2.5, X1 - X0 - 5.0
parts = [("Summary", "scope, procedure and the rules, one line each"),
         ("Evidence", "for each rule, the pair of runs that shows it"),
         ("Reference template", "a script that runs, retested with every release"),
         ("Check scripts", "tests of a completed model")]
yy = H - 9.0
RH = 8.4
for name, what in parts:
    assert text_w(what, 6.0) < bw - 3.6, what
    S.box(ax, bx, yy - RH, bw, RH, fc="white", r=0.9)
    S.label(ax, bx + 1.8, yy - 3.2, name, ha="left", va="baseline", fs=6.7, weight="bold", color=S.INK)
    S.label(ax, bx + 1.8, yy - 6.5, what, ha="left", va="baseline", fs=6.0, color=S.INK2)
    yy -= RH + 1.2

# one rule and the two runs that show it
rule_top = yy - 0.3
S.box(ax, bx, 4.3, bw, rule_top - 4.3, fc=S.BLUE_T, ec=BLUE_E, r=1.0)
S.label(ax, bx + 1.8, rule_top - 3.2, "One rule and the pair of runs behind it", ha="left", va="baseline", fs=6.7, weight="bold",
        color=S.INK)
rule = ("A vertical transverse dispersivity of a plume in horizontal flow is the option ATH2, not ATV. "
        "When ATH2 is omitted, MODFLOW 6 uses ATH1 in its place and gives no message.")
txt = wrap(rule, bw - 3.8, 6.0)
ax.text(bx + 1.8, rule_top - 4.7, txt, ha="left", va="top", fontsize=6.0, color=S.INK, linespacing=1.3, zorder=5)
y_sec = rule_top - 4.7 - 2.75 * (txt.count("\n") + 1) - 1.0

F = np.load(S.DATA / "rule_ath2.npz")
meta = json.loads((S.DATA / "rule_ath2.json").read_text())
g, vals = meta["geometry"], meta["values"]
LX, LZ = g["ncol"] * g["dx"], g["nlay"] * g["dz"]
cmap = LinearSegmentedColormap.from_list("seq", ["#f3f7fc", "#cfe0f6", "#8fb9ec", "#4a90de", "#1f5fb4", "#0f3a78"])
sw, sh = bw - 3.6, 7.6
px = g["probe_x_m"]
pz = LZ - (g["probe_layer"] - 0.5) * g["dz"]
sz = LZ - (sum(g["source_layers"]) / 2 - 0.5) * g["dz"]
sx = (g["source_col"] - 0.5) * g["dx"]
for case, title in (("atv_only", "ATH2 omitted: taken as ATH1 = 1 m"), ("ath2", "ATH2 set to 0.1 m")):
    S.label(ax, bx + 1.8, y_sec - 1.9, title, ha="left", va="baseline", fs=6.0, color=S.INK2)
    y_ax = y_sec - 3.1 - sh
    a = fig.add_axes([(bx + 1.8) / 190, y_ax / H, sw / 190, sh / H])
    a.imshow(F[case], extent=[0, LX, 0, LZ], origin="upper", aspect="auto", cmap=cmap, norm=PowerNorm(0.6, 0, 1), interpolation="nearest")
    a.plot([sx], [sz], marker="s", ms=2.6, mfc=S.INK, mec="none", ls="none")
    a.plot([px], [pz], marker="o", ms=3.4, mfc="white", mec=S.INK, mew=0.8, ls="none")
    a.annotate(f"C = {vals[case]['c_5m_above']:.2f}", (px, pz), xytext=(5, -0.4), textcoords="offset points", fontsize=6.2, color=S.INK,
               fontweight="bold", va="center", bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    a.set_xticks([]); a.set_yticks([]); a.grid(False)
    for sp in a.spines.values():
        sp.set_visible(True); sp.set_color("#bdbcb7"); sp.set_linewidth(0.6)
    y_sec = y_ax - 0.9
for k, line in enumerate((f"vertical sections, {LX:.0f} m by {LZ:.0f} m; square: the source",
                          "C: relative concentration 5 m above the source level")):
    assert text_w(line, 5.6) < sw, line
    S.label(ax, bx + 1.8, y_sec - 1.3 - 2.2 * k, line, ha="left", va="baseline", fs=5.6, color=S.MUTED)
assert y_sec - 3.5 > 5.0, y_sec
print(S.save(fig, "fig02_skills"))
