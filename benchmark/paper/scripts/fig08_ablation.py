"""Fig. 8: where the gain comes from (held-out tasks, n = 164; numbers of results/ablation.md, corrected keys)."""
import matplotlib.pyplot as plt

import figstyle as S

S.setup()
N = 164
# toolkit x final check: (toolkit, no check), (toolkit, check), (no toolkit, no check), (no toolkit, check)
TWO = {"Opus 5.5": (160, 160, 152, 156), "Sonnet 5.5": (134, 142, 109, 126), "Haiku 5.5": (134, 144, 112, 127)}
# pooled Sonnet + Haiku (328 task runs; full agent 286 right): net change, Holm-adjusted p, without toolkit?
ARMS = [("General coding agent (no toolkit)", -65, "<0.001", True),
        ("Final check only (no toolkit)", -33, "<0.001", True),
        ("Skill text hidden", -20, "0.083", False),
        ("Final check not enforced", -18, "0.119", False),
        ("Independent estimator off", -7, "1", False),
        ("Statements not required", -6, "1", False),
        ("Request trace off", -3, "1", False),
        ("Physics / placement checks off", -2, "1", False),
        ("Convergence reruns off", +8, "1", False)]

fig = plt.figure(figsize=(S.W2, 74 * S.MM))
gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 1.75, 1.75], wspace=0.12, left=0.06, right=0.985, top=0.84, bottom=0.2)
for j, (name, (t0, t1, b0, b1)) in enumerate(TWO.items()):
    ax = fig.add_subplot(gs[0, j])
    ax.plot([0, 1], [b0, b1], "-o", color=S.BARE, lw=1.8, ms=5, mec="white", mew=0.8, zorder=3)
    ax.plot([0, 1], [t0, t1], "-o", color=S.AGENT, lw=1.8, ms=5, mec="white", mew=0.8, zorder=4)
    if name.startswith("Opus"):                    # that cell is a replay of logged checks, not a live arm
        ax.plot([0], [t0], "o", ms=5, mfc="white", mec=S.AGENT, mew=1.2, zorder=5)
    for x, y, va, dy in ((0, t0, "bottom", 2.2), (1, t1, "bottom", 2.2), (0, b0, "top", -2.6), (1, b1, "top", -2.6)):
        if name.startswith("Opus") and y in (t0, t1) and va == "bottom" and x == 0:
            pass
        ax.text(x, y + dy, str(y), ha="center", va=va, fontsize=7, color=S.INK)
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylim(100, 170)
    ax.set_yticks([100, 120, 140, 160], )
    ax.set_xticks([0, 1], ["not\nenforced", "enforced"])
    ax.set_title(name, loc="center", fontweight="normal", fontsize=8)
    if j == 0:
        ax.set_ylabel("Right answers (of 164)")
    else:
        ax.tick_params(labelleft=False)
    if j == 1:
        ax.set_xlabel("Final check")
fig.text(0.06, 0.955, "(a) Toolkit and final check", fontsize=8.5, fontweight="bold", va="center")
h = [plt.Line2D([], [], color=S.AGENT, marker="o", lw=1.8, ms=5), plt.Line2D([], [], color=S.BARE, marker="o", lw=1.8, ms=5)]
fig.axes[0].legend(h, ["with toolkit", "without toolkit"], loc="lower left", bbox_to_anchor=(-0.02, -0.01),
                   handlelength=1.6, borderaxespad=0.2)

ax = fig.add_subplot(gs[0, 4])
ys = list(range(len(ARMS)))[::-1]
for y, (lab, net, p, notool) in zip(ys, ARMS):
    ax.barh(y, net, 0.5, color=S.BARE if notool else S.AGENT, lw=0)
    star = " *" if p == "<0.001" else ""
    ax.text(net - 1.2 if net < 0 else net + 1.2, y, f"{net:+d}{star}", ha="right" if net < 0 else "left", va="center",
            fontsize=7, color=S.INK)
ax.set_yticks(ys, [a[0] for a in ARMS])
ax.tick_params(axis="y", labelsize=7, labelcolor=S.INK, pad=3)
ax.axvline(0, color=S.INK2, lw=0.7)
ax.set_xlim(-82, 16)
ax.set_xticks([-60, -40, -20, 0])
ax.grid(axis="y", visible=False)
ax.grid(axis="x", visible=True)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Change in right answers against the full agent\n(Sonnet 5.5 + Haiku 5.5, 328 task runs; * Holm p < 0.001)", fontsize=7.5)
fig.text(0.535, 0.955, "(b) One part removed at a time", fontsize=8.5, fontweight="bold", va="center")
print(S.save(fig, "fig08_ablation"))
