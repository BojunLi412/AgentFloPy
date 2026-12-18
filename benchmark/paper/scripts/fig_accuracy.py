"""Accuracy figure (181 test problems, three LLMs together): (a) how large the errors are, (b) how the runs end.
Data: paper/data/capability.json."""
import json

import matplotlib.pyplot as plt
import numpy as np

import figstyle as S

S.setup()
cap = json.loads((S.DATA / "capability.json").read_text())["test"]
acc = cap["accuracy"]
fig = plt.figure(figsize=(S.W2, 72 * S.MM))
gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.30, left=0.07, right=0.985, top=0.86, bottom=0.2)
ax = fig.add_subplot(gs[0, 0])
for arm, col, name in (("bare", S.BARE, "General coding agent"), ("full", S.AGENT, "AgentFloPy")):
    x, y = np.array(acc[arm]["ecdf_x"]), 100 * np.array(acc[arm]["ecdf_y"])
    ax.plot(x, y, color=col, lw=2.0, label=name, zorder=3 if arm == "full" else 2)
    y1 = 100 * acc[arm]["share_within"]["1.0"]
    ax.plot([1], [y1], "o", ms=5.5, color=col, mec="white", mew=0.9, zorder=5)
    ax.text(0.82, y1 + (1.6 if arm == "full" else -1.6), f"{y1:.0f} %", ha="right", va="bottom" if arm == "full" else "top", fontsize=7.2, color=S.INK)
ax.axvline(1, color=S.INK2, lw=0.8, ls=(0, (3, 2)))
ax.text(1.12, 52, "tolerance", fontsize=7, color=S.INK2, rotation=90, va="bottom")
ax.set_xscale("log")
ax.set_xlim(1e-3, 1e2)
ax.set_ylim(50, 100)
ax.set_xticks([1e-3, 1e-2, 1e-1, 1, 10, 100], ["0.001", "0.01", "0.1", "1", "10", "100"])
ax.minorticks_off()
ax.set_xlabel("Error of a requested value, in units of its tolerance")
ax.set_ylabel("Requested values with an error\nup to this size (%)")
h, l = ax.get_legend_handles_labels()
ax.legend(h[::-1], l[::-1], loc="upper left", handlelength=1.6)
n = acc["full"]["values_requested"]
S.panel(ax, "a", f"Size of the errors ({n:,} requested values)")

ax = fig.add_subplot(gs[0, 1])
st = cap["status"]
cats = [("Wrong value", ("WRONG",)), ("No answer", ("MISSING",)), ("No simulation\nor output not read", ("NO_MF6", "NO_OUTPUT_READ"))]
w = 0.30
for i, (name, keys) in enumerate(cats):
    for arm, dx, col in (("full", -w / 2 - 0.02, S.AGENT), ("bare", w / 2 + 0.02, S.BARE)):
        v = sum(st[arm].get(k, 0) for k in keys)
        ax.bar(i + dx, v, w, color=col, lw=0)
        ax.text(i + dx, v + 2, str(v), ha="center", va="bottom", fontsize=7, color=S.INK)
ax.set_xticks(range(len(cats)), [c[0] for c in cats], fontsize=7)
ax.set_ylim(0, 122)
ax.set_ylabel(f"Runs (of {3 * cap['tasks']})")
S.panel(ax, "b", "How the failed runs end")
print(S.save(fig, "fig_accuracy"))
