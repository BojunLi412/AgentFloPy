"""Fig. 9: Example 1 (development task HTR01). A dispersivity default that MODFLOW 6 accepts without a message.

Fields: paper/data/example1_fields.npz (run_example1.py). Run answers: read once from the run folders and kept in
paper/data/example1_runs.json.
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm

import figstyle as S

S.setup()
ex = json.loads((S.DATA / "example1.json").read_text())
F = np.load(S.DATA / "example1_fields.npz")
runs_file = S.DATA / "example1_runs.json"
if not runs_file.exists():
    runs = {}
    root = S.PAPER.parents[1] / "bench3_runs"
    for m in S.LLM:
        for arm in ("full", "bare"):
            f = root / f"{m}_abl_{arm}" / "HTR01" / "answer.json"
            runs[f"{m}:{arm}"] = json.loads(f.read_text())
    runs_file.write_text(json.dumps(runs, indent=1))
runs = json.loads(runs_file.read_text())

g = ex["grid"]
ext = [0, g["LX"], 0, g["LY"]]
cmap = LinearSegmentedColormap.from_list("seq", ["#f3f7fc", "#cfe0f6", "#8fb9ec", "#4a90de", "#1f5fb4", "#0f3a78"])
norm = LogNorm(3, 3000)
fig = plt.figure(figsize=(S.W2, 110 * S.MM))
gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 0.16, 0.92], wspace=0.10, hspace=0.50, left=0.058, right=0.915, top=0.90, bottom=0.17)
cases = [("set", "Specified vertical transverse dispersivity (ATH2 = 0.05 m)"), ("default", "ATH2 omitted (defaults to ATH1 = 1.0 m)")]
k = 0
for i, (name, title) in enumerate(cases):
    c = F[f"{name}_dce"] * 1000.0
    for lay in range(2):
        ax = fig.add_subplot(gs[i, lay])
        im = ax.imshow(np.clip(c[lay], 3, None), extent=ext, origin="upper", cmap=cmap, norm=norm, interpolation="nearest")
        # the PCE leak and the creek are in layer 1; in the layer 2 panels their plan positions are drawn in light gray
        plan = "#b9b8b2"
        ax.axvline(g["creek_x"], color=S.INK2 if lay == 0 else plan, lw=1.0, ls=(0, (4, 2)))
        ax.plot(*g["leak_xy"], marker="^", ms=5.5, mfc="white", mec=S.INK if lay == 0 else plan, mew=0.9, ls="none")
        ax.plot(*g["well_xy"], marker="o", ms=5.5, mfc="white", mec=S.INK, mew=0.9, ls="none")
        rw, cw = ex["well_row_col"]
        ax.annotate(f"{c[lay, rw, cw]:.0f} µg/L", g["well_xy"], xytext=(14, 12), textcoords="offset points", fontsize=7,
                    color=S.INK, arrowprops=dict(arrowstyle="-", lw=0.5, color=S.INK2, shrinkB=3),
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
        ax.grid(False)
        ax.set_aspect("equal")
        ax.set_xticks([0, 300, 600, 900])
        ax.set_yticks([0, 200, 400, 600])
        ax.set_title(f"({'abcd'[k]}) Layer {lay + 1}", fontsize=8)
        k += 1
        if lay == 0:
            ax.set_ylabel("y (m)")
            ax.text(0, 1.20, title, transform=ax.transAxes, fontsize=8, color=S.INK, va="bottom", ha="left")
        else:
            ax.tick_params(labelleft=False)
        if i == 1:
            ax.set_xlabel("x (m)")
        else:
            ax.tick_params(labelbottom=False)
        if i == 0 and lay == 0:
            ax.text(g["leak_xy"][0], g["leak_xy"][1] - 55, "PCE leak", fontsize=6.8, ha="center", va="top", color=S.INK)
            ax.text(g["well_xy"][0] - 12, g["well_xy"][1] + 22, "supply well", fontsize=6.8, ha="right", va="bottom", color=S.INK)
            ax.text(g["creek_x"] + 12, 40, "creek", fontsize=6.8, ha="left", va="bottom", color=S.INK, rotation=90)
cax = fig.add_axes([0.058, 0.065, 0.50, 0.018])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="min", ticks=[3, 10, 30, 100, 300, 1000, 3000])
cb.ax.set_xticklabels(["3", "10", "30", "100", "300", "1000", "3000"])
cb.ax.minorticks_off()
cb.set_label("Steady cis-DCE concentration (µg/L)", fontsize=7.5)
cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=7)

ref = ex["set"]["answer"]
trap = ex["default"]["answer"]
keys = [("cis_dce_supply_well_ug_per_L", "cis-DCE in the pumped water (µg/L)", (0, 160)),
        ("tce_to_creek_kg_per_yr", "TCE discharged to the creek (kg/yr)", (0, 85))]
for i, (key, lab, lim) in enumerate(keys):
    ax = fig.add_subplot(gs[i, 3])
    r = ref[key]
    ax.axhspan(0.95 * r, 1.05 * r, color="#d9d8d3", lw=0, zorder=1)
    ax.axhline(r, color=S.INK, lw=0.9, zorder=2)
    ax.axhline(trap[key], color=S.INK2, lw=0.8, ls=(0, (3, 2)), zorder=2)
    for j, m in enumerate(S.LLM):
        ax.plot(j - 0.13, runs[f"{m}:full"][key], "o", ms=6.5, color=S.AGENT, mec="white", mew=0.8, zorder=4, clip_on=False)
        ax.plot(j + 0.13, runs[f"{m}:bare"][key], "o", ms=6.5, color=S.BARE, mec="white", mew=0.8, zorder=4, clip_on=False)
    ax.set_xlim(-0.6, 2.6)
    ax.set_ylim(*lim)
    ax.set_xticks(range(3), [v.replace(" 5.5", "") for v in S.LLM.values()])
    ax.set_title(f"({'ef'[i]}) {lab}", fontsize=8)
    ax.text(2.68, r, "reference\n± 5 %", fontsize=6.5, color=S.INK, va="center", ha="left", clip_on=False)
    ax.text(2.68, trap[key], "ATH2\nomitted", fontsize=6.5, color=S.INK2, va="center" if i == 0 else "bottom", ha="left", clip_on=False)
    if i == 0:
        ax.tick_params(labelbottom=False)
h = [plt.Line2D([], [], marker="o", ls="none", ms=6.5, color=S.AGENT, mec="white"),
     plt.Line2D([], [], marker="o", ls="none", ms=6.5, color=S.BARE, mec="white")]
fig.legend(h, ["AgentFloPy", "General coding agent"], loc="lower right", bbox_to_anchor=(0.93, 0.03), ncol=2,
           handletextpad=0.2, columnspacing=1.0)
print(S.save(fig, "fig09_example1"))
