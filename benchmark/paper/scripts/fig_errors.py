"""Modelling-error figure (held-out problems, three LLMs together): share of failed runs among the problems that
contain a silent trap of a given kind.  Data: paper/data/capability.json."""
import json

import matplotlib.pyplot as plt

import figstyle as S

S.setup()
tr = json.loads((S.DATA / "capability.json").read_text())["held-out"]["traps"]
LAB = {"unit_conversion": "Unit conversion", "default_values": "Default values", "mf6_behavior": "Simulator behavior",
       "output_extraction": "Reading the output", "storage_setting": "Storage settings", "package_geometry": "Package geometry",
       "time_discretization": "Time discretization", "missing_ssm": "Source and sink concentrations",
       "exchange_setup": "Coupling of models", "cell_vs_wellbore": "Cell value against well bore",
       "data_issue": "Flaws in the given data", "existing_model_setting": "Settings of an existing model",
       "boundary_type": "Boundary type", "sign_convention": "Sign convention", "(no trap listed)": "No trap listed"}
items = [(LAB[k], v["tasks"], 100 * v["bare"] / (3 * v["tasks"]), 100 * v["full"] / (3 * v["tasks"])) for k, v in tr.items()]
items.sort(key=lambda r: -r[2])
fig, ax = plt.subplots(figsize=(S.W2 * 0.78, 96 * S.MM))
fig.subplots_adjust(left=0.37, right=0.97, top=0.87, bottom=0.11)
hh = 0.32
for i, (name, n, b, a) in enumerate(items):
    y = len(items) - 1 - i
    ax.barh(y + hh / 2 + 0.02, a, hh, color=S.AGENT, lw=0)
    ax.barh(y - hh / 2 - 0.02, b, hh, color=S.BARE, lw=0)
    ax.text(a + 0.7, y + hh / 2 + 0.02, f"{a:.0f}", va="center", fontsize=6.6, color=S.INK)
    ax.text(b + 0.7, y - hh / 2 - 0.02, f"{b:.0f}", va="center", fontsize=6.6, color=S.INK)
ax.set_yticks(range(len(items))[::-1], [f"{name} ({n})" for name, n, _, _ in items], fontsize=7.2)
ax.tick_params(axis="y", labelcolor=S.INK)
ax.set_xlim(0, 48)
ax.grid(axis="y", visible=False)
ax.grid(axis="x", visible=True)
ax.set_xlabel("Failed runs among the problems that contain this kind of trap (%)")
h = [plt.Rectangle((0, 0), 1, 1, color=S.AGENT), plt.Rectangle((0, 0), 1, 1, color=S.BARE)]
fig.legend(h, ["AgentFloPy", "General coding agent"], loc="upper right", bbox_to_anchor=(0.97, 1.0), ncol=2,
           handlelength=1.0, handleheight=0.8, columnspacing=1.2)
ax.set_title("Kind of silent trap (number of test problems)", loc="left", x=-0.58, fontsize=8)
print(S.save(fig, "fig_errors"))
