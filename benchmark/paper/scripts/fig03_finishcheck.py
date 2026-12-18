"""Fig. 3: the mandatory final check (drawn by code). Check names as in Table 2 of the manuscript.

Redrawn 2026-12-14: the figure shows the loop and the two outcomes (2026-12-15: the session is drawn as steps 3 to 5
of Fig. 1 and a failed check returns to step 3 with the words of Fig. 1, so that the two figures agree); the eight checks appear only by name, in their two
kinds (seven deterministic tests, one independent estimate), because Table 2 describes them.
"""
from matplotlib.patches import Circle

import figstyle as S

S.setup()
fig, ax = S.canvas(S.W2, 66 * S.MM, xmax=190)
GREEN, GREEN_E = S.AQUA, "#8fd3bb"

# ------------------------------------------------------------------ the session: steps 3 to 5 as in Fig. 1
SX0, SX1, SY0, SY1 = 2, 38, 19, 58
S.box(ax, SX0, SY0, SX1 - SX0, SY1 - SY0, fc=S.BLUE_T, ec="#a9c8ee", r=1.6)
S.label(ax, (SX0 + SX1) / 2, SY1 - 4.6, "LLM session", fs=7.6, weight="bold", color=S.INK)
CXS, YS = 10.5, [45.0, 35.5, 26.0]
for n, name, y in zip("345", ["Write the model", "Run and check", "Read the answer"], YS):
    ax.add_patch(Circle((CXS, y), 2.7, fc=S.INK, ec="none", zorder=4))
    S.label(ax, CXS, y - 0.1, n, fs=7.2, weight="bold", color="white")
    S.label(ax, CXS + 4.6, y, name, ha="left", fs=6.6, color=S.INK)
for y0, y1 in zip(YS[:-1], YS[1:]):
    S.arrow(ax, (CXS, y0 - 2.7), (CXS, y1 + 2.7))
S.arrow(ax, (SX1, YS[2]), (45, YS[2]))

# ------------------------------------------------------------------ the final check
PX0, PX1, PY0, PY1 = 45, 139, 12, 62
S.box(ax, PX0, PY0, PX1 - PX0, PY1 - PY0, fc=S.AQUA_T, ec=GREEN_E, r=1.8)
ax.add_patch(Circle((PX0 + 6.2, PY1 - 6.4), 3.0, fc=GREEN, ec="none", zorder=4))
S.label(ax, PX0 + 6.2, PY1 - 6.5, "6", fs=7.6, weight="bold", color="white")
S.label(ax, PX0 + 11.4, PY1 - 6.4, "Mandatory final check", ha="left", fs=8.2, weight="bold", color=S.INK)
S.label(ax, PX1 - 3, PY1 - 6.4, "eight checks (Table 2)", ha="right", fs=6.3, color=S.INK2)

CW, CH, GAP = 20.5, 7.0, 2.0
X0 = PX0 + 3.0
S.label(ax, X0, PY1 - 13.6, "Seven deterministic tests", ha="left", fs=6.6, weight="bold", color=S.INK2)
rows = [["Answer complete", "Simulation sound", "Request trace", "Convergence"], ["Physics", "Placement", "Provenance"]]
for r, names in enumerate(rows):
    y = PY1 - 23.4 - r * (CH + GAP)
    for c, name in enumerate(names):
        S.box(ax, X0 + c * (CW + GAP), y, CW, CH, name, fc="white", ec=GREEN_E, fs=6.3, r=0.9)
S.label(ax, X0, PY0 + 12.2, "One independent estimate", ha="left", fs=6.6, weight="bold", color=S.INK2)
S.box(ax, X0, PY0 + 2.6, 4 * CW + 3 * GAP, CH, "a second LLM estimates each answer from the request alone", fc="white", ec=GREEN_E, fs=6.3, r=0.9)

# ------------------------------------------------------------------ the two outcomes
RX0, RW = 151, 37
S.box(ax, RX0, 43, RW, 17, fc="white", ec=GREEN, lw=1.0, r=1.6)
S.label(ax, RX0 + RW / 2, 55.4, "The session ends", fs=7.4, weight="bold", color=S.INK)
S.label(ax, RX0 + RW / 2, 48.4, "model, answer, and report\nof the check are delivered", fs=6.2, color=S.INK2)
S.arrow(ax, (PX1, 51.5), (RX0, 51.5))
S.label(ax, (PX1 + RX0) / 2, 55.6, "no failure,\nno flag", fs=6.0, color=S.INK2)

S.box(ax, RX0, 14, RW, 17, fc=S.ORANGE_T, ec="#f2b79e", r=1.6)
S.label(ax, RX0 + RW / 2, 26.4, "The session is blocked", fs=7.4, weight="bold", color=S.INK)
S.label(ax, RX0 + RW / 2, 19.4, "a failure must be corrected;\na flag, corrected or justified", fs=6.2, color=S.INK2)
S.arrow(ax, (PX1, 22.5), (RX0, 22.5))
S.label(ax, (PX1 + RX0) / 2, 26.6, "failure\nor flag", fs=6.0, color=S.INK2)

# after two blocks the session is released
S.arrow(ax, (RX0 + RW - 8, 31), (RX0 + RW - 8, 43), ls=(0, (3, 2)))
S.label(ax, RX0 + RW - 10, 37, "after two blocks", ha="right", fs=6.0, style="italic", color=S.INK2)

# the return to step 3, drawn and worded as in Fig. 1
DASH = (0, (3, 2))
ax.plot([RX0 + 10, RX0 + 10, 5.0, 5.0], [14, 6, 6, YS[0]], color=S.INK2, lw=0.9, ls=DASH, zorder=4)
S.arrow(ax, (5.0, YS[0]), (CXS - 2.7, YS[0]))
S.label(ax, (38 + RX0 + 10) / 2, 8.6, "a check fails: fix and run again", fs=6.3, style="italic", color=S.INK2)
print(S.save(fig, "fig03_finishcheck"))
