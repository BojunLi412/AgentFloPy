"""Fig. 4: composition of the benchmark (data: paper/data/benchmark_composition.json, aggregate counts)."""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

import figstyle as S

S.setup()
d = json.loads((S.DATA / "benchmark_composition.json").read_text())
fig = plt.figure(figsize=(S.W2, 128 * S.MM))
gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.72], width_ratios=[1.05, 0.62, 1.0], hspace=0.42, wspace=0.70,
                      left=0.15, right=0.985, top=0.90, bottom=0.085)

# (a) problems by groundwater problem class and part of the benchmark
ax = fig.add_subplot(gs[0, 0])
classes = d["classes"]
parts3 = [("Test", "#2a78d6", ("Held-out", "Published models")), ("Development", "#9fc3ee", ("Development",))]
ys = np.arange(len(classes))[::-1]
left = np.zeros(len(classes))
for part, col, src in parts3:
    v = np.array([sum(d["class_part"][c].get(k, 0) for k in src) for c in classes], float)
    ax.barh(ys, v, 0.55, left=left, color=col, lw=0, label=part)
    left += v
for y, t in zip(ys, left):
    ax.text(t + 1.5, y, f"{int(t)}", va="center", fontsize=7, color=S.INK)
ax.set_yticks(ys, [c.replace("Wells, streams, lakes, unsaturated zone", "Wells, streams, lakes,\nunsaturated zone").replace("Density-dependent", "Variable density").replace("Surface-water", "Surface water") for c in classes], fontsize=7)
ax.tick_params(axis="y", labelcolor=S.INK)
ax.set_xlim(0, 125)
ax.set_xticks([0, 25, 50, 75, 100])
ax.grid(axis="y", visible=False); ax.grid(axis="x", visible=True)
ax.set_xlabel("Problems")
ax.legend(loc="lower right", bbox_to_anchor=(1.04, -0.02), handlelength=1.0, handleheight=0.8, fontsize=6.5, borderaxespad=0.1)
ax.set_title("(a) Problems by class", pad=30)

# (b) model types
ax = fig.add_subplot(gs[0, 1])
mt = ["GWF", "GWT", "GWE", "PRT", "CHF", "OLF"]
names = {"GWF": "GWF flow", "GWT": "GWT solute", "GWE": "GWE heat", "PRT": "PRT particles", "CHF": "CHF channels", "OLF": "OLF overland"}
v = [d["model_type"][m] for m in mt]
ys = np.arange(len(mt))[::-1]
ax.barh(ys, v, 0.5, color=S.BLUE, lw=0)
for y, x in zip(ys, v):
    ax.text(x + 6, y, str(x), va="center", fontsize=7, color=S.INK)
ax.set_yticks(ys, [names[m] for m in mt])
ax.tick_params(axis="y", labelcolor=S.INK)
ax.set_xlim(0, 380)
ax.set_xticks([0, 100, 200, 300])
ax.grid(axis="y", visible=False); ax.grid(axis="x", visible=True)
ax.set_xlabel("Problems")
ax.set_title("(b) Model types", pad=30)

# (c) silent traps
ax = fig.add_subplot(gs[0, 2])
lab = {"unit_conversion": "Unit conversion", "default_values": "Default values", "mf6_behavior": "Simulator behavior",
       "output_extraction": "Reading the output", "storage_setting": "Storage settings",
       "package_geometry": "Package geometry", "time_discretization": "Time discretization",
       "missing_ssm": "Source and sink mixing", "exchange_setup": "Model exchange", "cell_vs_wellbore": "Cell vs. well bore",
       "boundary_type": "Boundary type", "sign_convention": "Sign convention"}
tt = [(lab[k], n) for k, n in d["trap_types"].items() if k in lab]
ys = np.arange(len(tt))[::-1]
ax.barh(ys, [n for _, n in tt], 0.5, color=S.BLUE, lw=0)
for y, (_, n) in zip(ys, tt):
    ax.text(n + 4, y, str(n), va="center", fontsize=7, color=S.INK)
ax.set_yticks(ys, [k for k, _ in tt])
ax.tick_params(axis="y", labelcolor=S.INK, labelsize=7)
ax.set_xlim(0, 235)
ax.grid(axis="y", visible=False); ax.grid(axis="x", visible=True)
ax.set_xlabel("Problems with a trap of this kind")
ax.set_title("(c) Silent traps in the problems", pad=30)

# (d) packages beyond the ones every model has
ax = fig.add_subplot(gs[1, :])
base = {"TDIS", "IMS", "EMS", "DIS", "IC", "NPF", "OC"}
pk = [(k, n) for k, n in d["packages"].items() if k not in base]
xs = np.arange(len(pk))
ax.bar(xs, [n for _, n in pk], 0.55, color=S.BLUE, lw=0)
ax.set_xticks(xs, [k for k, _ in pk], rotation=90, fontsize=6.3)
ax.tick_params(axis="x", labelcolor=S.INK, pad=1)
ax.set_xlim(-0.8, len(pk) - 0.2)
ax.set_ylabel("Problems")
ax.set_title(f"(d) MODFLOW 6 packages used ({len(pk)} besides the base set TDIS, IMS, EMS, DIS, IC, NPF, OC)")
print(S.save(fig, "fig04_benchmark"))
