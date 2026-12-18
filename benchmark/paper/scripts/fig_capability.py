"""Capability figure: successful runs of AgentFloPy and of the general coding agent on the 181 test problems.

Same format as the results figure of the AGU poster (paper/poster/v2/fig_v4_results.py), in the style of the paper.
The poster sets the three panels in one row; a page of 190 mm is too narrow for that at the type size of the paper, so
(a) and (b) stand one above the other at the left and (c) takes the right.
(a) by LLM, (b) by difficulty tier of the 164 test problems written for the benchmark (the problems on published
models carry no tier), (c) by problem class, sorted by the gain in percentage points, which stands in a column beside
the bars. All three panels show the numbers in the same way: bars carry counts of successful runs, the label of each
group carries its number of runs in parentheses, and the axis gives the percentage.
Data: paper/data/capability.json, scope "test".
"""
import json

import matplotlib.pyplot as plt

import figstyle as S

S.setup()
cap = json.loads((S.DATA / "capability.json").read_text())["test"]
NT = cap["tasks"]
assert NT == 181 and cap["pooled"]["runs"] == 543 and cap["pooled"]["agent"] == 490 and cap["pooled"]["bare"] == 418

WMM, HMM = 190.0, 100.0
fig = plt.figure(figsize=(WMM * S.MM, HMM * S.MM))
B0, B1 = 13.0, 87.0                       # bottom and top of panel (c), mm from the bottom of the figure
FS_BAR, FS_NAME = 6.6, 7.3


def axes(x0, x1, b0=B0, b1=B1):
    return fig.add_axes([x0 / WMM, b0 / HMM, (x1 - x0) / WMM, (b1 - b0) / HMM])


w = 0.30
# ------------------------------------------------------------------ (a) by LLM
ax = axes(12.0, 80.0, 60.0, B1)
groups = [(S.LLM[m].replace(" 5.5", ""), cap["paired"][m]["agent"], cap["paired"][m]["bare"], NT) for m in S.LLM]
groups.append(("All three", cap["pooled"]["agent"], cap["pooled"]["bare"], cap["pooled"]["runs"]))
xs = [0, 1, 2, 3.25]
for x, (name, a_, b_, n) in zip(xs, groups):
    for r, dx, col in ((a_, -w / 2 - 0.045, S.AGENT), (b_, w / 2 + 0.045, S.BARE)):
        ax.bar(x + dx, 100 * r / n, w, color=col, lw=0)
        ax.text(x + dx, 100 * r / n + 1.5, str(r), ha="center", va="bottom", fontsize=FS_BAR, color=S.INK)
ax.set_xticks(xs, [f"{g[0]}\n({g[3]}{' runs' if i == 0 else ''})" for i, g in enumerate(groups)], fontsize=7)
ax.set_xlim(-0.6, 3.85)
ax.set_ylim(0, 112)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("Successful runs (%)")
S.panel(ax, "a", f"By LLM ({NT} problems)")

# ------------------------------------------------------------------ (b) by difficulty tier
ax = axes(12.0, 80.0, B0, 40.0)
TIER = [("S", "Starter"), ("E", "Easy"), ("M", "Medium"), ("H", "Hard"), ("X", "Expert")]
assert sum(cap["by_tier"][t]["tasks"] for t, _ in TIER) == 164 and cap["by_tier"]["P"]["tasks"] == 17
for x, (t, name) in enumerate(TIER):
    r = cap["by_tier"][t]
    n = 3 * r["tasks"]
    for val, dx, col in ((r["full"], -w / 2 - 0.045, S.AGENT), (r["bare"], w / 2 + 0.045, S.BARE)):
        ax.bar(x + dx, 100 * val / n, w, color=col, lw=0)
        ax.text(x + dx, 100 * val / n + 1.5, str(val), ha="center", va="bottom", fontsize=FS_BAR, color=S.INK)
ax.set_xticks(range(len(TIER)), [f"{name}\n({3 * cap['by_tier'][t]['tasks']}{' runs' if t == 'S' else ''})" for t, name in TIER], fontsize=7)
ax.set_xlim(-0.6, 4.6)
ax.set_ylim(0, 112)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("Successful runs (%)")
S.panel(ax, "b", "By difficulty tier (164 problems)")

# ------------------------------------------------------------------ (c) by problem class, sorted by the gain
bc = dict(cap["by_class"])
adv = {k: bc["Multi-aquifer wells"][k] + bc["Streams, lakes, unsaturated zone"][k] for k in ("tasks", "full", "bare")}
rows = [("Groundwater flow", bc["Groundwater flow"]), ("Wells, streams, lakes,\nunsaturated zone", adv),
        ("Land subsidence", bc["Land subsidence"]), ("Solute transport", bc["Solute transport"]),
        ("Particle tracking", bc["Particle tracking"]), ("Heat transport", bc["Heat transport"]),
        ("Variable density flow", bc["Density-dependent flow"]), ("Surface water flow", bc["Surface-water flow"])]
assert sum(r["tasks"] for _, r in rows) == NT and sum(r["full"] for _, r in rows) == 490 and sum(r["bare"] for _, r in rows) == 418
gain = lambda r: 100.0 * (r["full"] - r["bare"]) / (3 * r["tasks"])   # noqa: E731
rows.sort(key=lambda q: -gain(q[1]))
CX0, CX1, GXMM = 131.0, 175.0, 188.5      # bars from CX0 to CX1; right edge of the gain column
XMAX = 108.0
ax = axes(CX0, CX1)
hh = 0.36
GX = XMAX * (GXMM - CX0) / (CX1 - CX0)
labs = []
for i, (name, r) in enumerate(rows):
    y = len(rows) - 1 - i
    n = 3 * r["tasks"]
    for val, dy, col in ((r["full"], hh / 2 + 0.015, S.AGENT), (r["bare"], -hh / 2 - 0.015, S.BARE)):
        ax.barh(y + dy, 100 * val / n, hh, color=col, lw=0)
        ax.text(100 * val / n + 1.2, y + dy, str(val), va="center", ha="left", fontsize=FS_BAR, color=S.INK)
    ax.text(GX, y, f"+{gain(r):.0f}", va="center", ha="right", fontsize=8.0, fontweight="bold", color=S.INK, clip_on=False)
    runs = f"({n} runs)" if i == 0 else f"({n})"
    labs.append(ax.text(-1.6, y, f"{name} {runs}", va="center", ha="right", fontsize=FS_NAME, color=S.INK, linespacing=0.95, clip_on=False))
ax.text(GX, len(rows) - 0.42, "Gain (pp)", va="bottom", ha="right", fontsize=7.0, color=S.INK2, clip_on=False)
ax.set_yticks(range(len(rows)), [""] * len(rows))
ax.set_xlim(0, XMAX)
ax.set_ylim(-0.55, len(rows) - 0.45)
ax.set_xticks([0, 25, 50, 75, 100])
ax.grid(axis="y", visible=False)
ax.grid(axis="x", visible=True)
ax.set_xlabel("Successful runs (%)")
fig.canvas.draw()
MMU = 25.4 / fig.dpi                       # display units to mm
ext = [lab.get_window_extent() for lab in labs]
lab_x0 = min(e.x0 for e in ext) * MMU
gaps = [(ext[i].y0 - ext[i + 1].y1) * MMU for i in range(len(ext) - 1)]
assert min(gaps) > 0.3, f"two labels of panel (c) come too close: {[round(g, 1) for g in gaps]}"
assert lab_x0 > 80.0 + 6.0, f"the labels of panel (c) come too close to panels (a) and (b): {lab_x0:.1f} mm"
fig.text(lab_x0 / WMM, (B1 + 1.5) / HMM, "(c) By problem class, sorted by the gain", fontsize=8.5, fontweight="bold", ha="left", va="bottom", color=S.INK)
print(f"panel (c): labels start at {lab_x0:.1f} mm, smallest gap between labels {min(gaps):.1f} mm")

h = [plt.Rectangle((0, 0), 1, 1, color=S.AGENT), plt.Rectangle((0, 0), 1, 1, color=S.BARE)]
fig.legend(h, ["AgentFloPy", "General coding agent"], loc="upper left", ncol=2, bbox_to_anchor=(12.0 / WMM, 1.0),
           handlelength=1.0, handleheight=0.8, columnspacing=1.6, borderaxespad=0.0)
print(S.save(fig, "fig_capability"))
