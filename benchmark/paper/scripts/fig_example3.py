"""Case figure - a five-year drought in the published USGS Paradox Valley model (task PPV03 and its six pilot runs).

    python paper/scripts/fig_example3.py        (reads paper/data/example3_drought.json and example3_series.json)

(a) monthly flow of the Dolores River at the upstream gage, which the scenario sets: scenario 1 (average years) and
    the drought; lines = the Opus 5.5 agent run (the runs its answer was read from), dots = USGS's archived output;
(b) monthly net TDS flux from groundwater to the streams, the same way;
(c) monthly TDS concentration of the river at the downstream gage near Bedrock, the same way;
(d) the five requested values: deviation of each of the six runs from the USGS value, in tolerances.
Each monthly value is drawn at the middle of its time step.
"""
from __future__ import annotations

import datetime as dt
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
from matplotlib.lines import Line2D

import figstyle as S

T0 = dt.datetime(1987, 10, 1)
GREY = "#8a8985"
SHADE = "#f4f3ef"


def main() -> None:
    S.setup()
    P = json.loads((S.DATA / "example3_drought.json").read_text())
    R = json.loads((S.DATA / "example3_series.json").read_text())["series"]
    ag1, ag5 = R["opus_agent_reported"]["scenario1"], R["opus_agent_reported"]["drought"]
    us1, us5 = R["usgs_archive_622"]["scenario1"], R["usgs_archive_622"]["drought"]
    cmp_ = P["scenario1_against_drought_2021_2025_means"]["opus_agent_reported"]
    t = np.array(ag1["time_d"])
    assert np.array_equal(t, np.array(us5["time_d"]))
    tm = t - 0.5 * np.diff(np.r_[0.0, t])                         # middle of each time step
    dts = np.array([T0 + dt.timedelta(days=float(x)) for x in tm])
    day = lambda y, m, d: (dt.datetime(y, m, d) - T0).days
    d0, d1, dscn = dt.datetime(2017, 1, 1), dt.datetime(2026, 1, 1), dt.datetime(2021, 1, 1)
    win = t > day(2016, 12, 1)
    scn = t > day(2021, 1, 1) + 0.5                               # the 60 monthly steps of 2021-2025
    tail = t > day(2020, 11, 1)                                   # the drought is drawn from the last common month
    assert scn.sum() == 60

    fig = plt.figure(figsize=(S.W2, 110 * S.MM))
    LX0, LW = 0.074, 0.420                                        # the left column, in figure fractions
    YT = 0.957                                                    # base line of the two top titles
    axa = fig.add_axes([LX0, 0.702, LW, 0.162])
    axb = fig.add_axes([LX0, 0.388, LW, 0.218], sharex=axa)
    axc = fig.add_axes([LX0, 0.058, LW, 0.236], sharex=axa)

    def draw(ax, key, scale):
        ax.axvspan(dscn, d1, color=SHADE, lw=0, zorder=0)
        ax.plot(dts[scn], np.array(us1[key])[scn] * scale, "o", ms=2.5, mfc="white", mec=S.INK2, mew=0.5, zorder=3)
        ax.plot(dts[scn], np.array(us5[key])[scn] * scale, "o", ms=2.5, mfc=S.INK, mec=S.INK, mew=0.3, zorder=4)
        ax.plot(dts[win], np.array(ag1[key])[win] * scale, color=GREY, lw=1.0, zorder=5)
        ax.plot(dts[tail], np.array(ag5[key])[tail] * scale, color=S.AGENT, lw=1.1, zorder=6)
        ax.set_xlim(d0, d1)
        ax.xaxis.set_major_locator(mdates.YearLocator(1))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))

    def means(ax, y, txt):
        ax.text(dt.datetime(2023, 7, 2), y, txt, fontsize=6.2, color=S.INK2, ha="center", va="center")

    plain = mticker.FuncFormatter(lambda v, _: f"{v:,.0f}")

    # ------------------------------------------------------------------ (a) what the drought sets: the river inflow
    draw(axa, "flow_upstream_gage_m3_d", 1e-3)
    axa.set_yscale("log")
    axa.set_ylim(5, 11000)
    axa.set_yticks([10, 100, 1000])
    axa.yaxis.set_major_formatter(plain)
    axa.yaxis.set_minor_locator(mticker.NullLocator())
    axa.set_ylabel("10³ m³/d")
    axa.tick_params(labelbottom=False)
    q = cmp_["flow_upstream_gage_m3_d"]
    means(axa, 6100, f"mean 2021–2025: {q['scenario1'] / 1e3:,.0f} → {q['drought'] / 1e3:,.1f}")
    fig.text(LX0, YT, "(a) Prescribed river inflow at the upstream gage, monthly", fontsize=8.5, fontweight="bold", ha="left", va="baseline")
    h = [Line2D([], [], color=GREY, lw=1.0, marker="o", ms=2.5, mfc="white", mec=S.INK2, mew=0.5, label="no drought (average years)"),
         Line2D([], [], color=S.AGENT, lw=1.1, marker="o", ms=2.5, mfc=S.INK, mec=S.INK, mew=0.3, label="drought from December 2020"),
         Line2D([], [], color=S.INK2, lw=1.0, label="lines: run of the agent (Opus 5.5)"),
         Line2D([], [], marker="o", ls="", ms=2.5, mfc=S.INK2, mec=S.INK2, label="dots: values of the USGS")]
    axa.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.012, 1.02), fontsize=6.2, ncol=2, handlelength=2.0, labelspacing=0.25,
               columnspacing=1.2, borderaxespad=0.0, handletextpad=0.5)

    # ------------------------------------------------------------------ (b) TDS from groundwater to the streams
    draw(axb, "to_streams_kg_d", 1e-3)
    axb.set_ylim(-12, 352)
    axb.set_yticks([0, 100, 200, 300])
    axb.set_ylabel("t/d")
    axb.tick_params(labelbottom=False)
    q = cmp_["to_streams_kg_d"]
    means(axb, 326, f"mean 2021–2025: {q['scenario1'] / 1e3:.1f} → {q['drought'] / 1e3:.1f} t/d")
    S.panel(axb, "b", "TDS from groundwater to the streams, monthly")

    # ------------------------------------------------------------------ (c) river TDS near Bedrock
    draw(axc, "river_tds_mg_l", 1.0)
    axc.set_ylim(0, 14500)
    axc.set_yticks([0, 2500, 5000, 7500, 10000])
    axc.yaxis.set_major_formatter(plain)
    axc.set_ylabel("mg/L")
    q = cmp_["river_tds_mg_l"]
    means(axc, 13300, f"mean 2021–2025: {q['scenario1']:,.0f} → {q['drought']:,.0f} mg/L")
    S.panel(axc, "c", "River TDS at the downstream gage, monthly")

    # ------------------------------------------------------------------ (d) the five values in the six runs
    RX0, RX1, DX = 0.556, 0.990, 0.186                             # the right column; DX = room for the labels
    axd = fig.add_axes([RX0 + DX, 0.086, RX1 - RX0 - DX, 0.719])
    XT = -DX / (RX1 - RX0 - DX)                                    # x of the key labels, axes fraction
    names = {"tds_to_streams_kg_per_d": ("TDS to the\nstreams", "{:,.0f} kg/d"), "tds_to_et_kg_per_d": ("TDS to evapo-\ntranspiration", "{:,.0f} kg/d"),
             "change_tds_to_streams_pct": ("change against\nscenario 1", "+{:.2f} %"),
             "river_tds_near_bedrock_mg_per_l": ("river TDS at the\ndownstream gage", "{:,.0f} mg/L"),
             "river_flow_near_bedrock_m3_per_d": ("river flow at the\ndownstream gage", "{:,.0f} m³/d")}
    llms = [("opus", "Opus 5.5"), ("sonnet55", "Sonnet 5.5"), ("haiku55", "Haiku 5.5")]
    run = {(r["llm"], r["arm"]): r for r in P["runs"]}
    XNO, XB, XMAX = 25.0, 8.0, 80.0                                           # the 'no answer' marks and the left edge of their band
    ypos, ylab, y = [], [], 0.0
    for ki, k in enumerate(P["keys"]):
        y_top = y
        for lid, lname in llms:
            for arm, off, col in (("agent", -0.22, S.AGENT), ("bare", 0.22, S.BARE)):
                r = run[(lid, arm)]
                if r["answer"] is None:
                    axd.plot(XNO, y + off, "x", ms=3.6, mec=col, mew=1.2, zorder=5)
                else:
                    axd.plot(r["deviation_in_tolerances"][k["name"]], y + off, "o", ms=4.1, mfc=col, mec="white", mew=0.5, zorder=5)
            ypos.append(y)
            ylab.append(lname)
            y += 1.0
        axd.plot([k["reference_run_shift_in_tolerances"]] * 2, [y_top - 0.46, y - 0.54], color=S.INK, lw=1.0, zorder=3)
        title, fmt = names[k["name"]]
        yc = (y_top + y - 1) / 2
        axd.text(XT, yc + 0.33, title, transform=axd.get_yaxis_transform(), fontsize=6.3, color=S.INK2, ha="left", va="bottom", linespacing=1.12)
        axd.text(XT, yc + 0.47, fmt.format(k["reference_usgs_archive"]), transform=axd.get_yaxis_transform(), fontsize=6.3, color=S.INK,
                 ha="left", va="top")
        if ki < len(P["keys"]) - 1:
            axd.plot([XT, 1.0], [y - 0.25, y - 0.25], transform=axd.get_yaxis_transform(), color=S.GRID, lw=0.6, clip_on=False, zorder=1)
        y += 0.5
    YTOP, YH = -1.8, -1.20
    axd.set_xscale("log")
    axd.set_xlim(4e-5, XMAX)
    axd.set_ylim(y - 0.95, YTOP)
    axd.set_yticks(ypos)
    axd.set_yticklabels(ylab, fontsize=6.3)
    axd.grid(False)
    axd.plot([1.0, 1.0], [y - 0.95, -0.72], color=S.INK2, lw=0.8, ls=(0, (4, 2)), zorder=2)
    axd.axvspan(XB, XMAX, color=SHADE, lw=0, zorder=0)
    axd.set_xticks([1e-4, 1e-3, 1e-2, 0.1, 1, 10])
    axd.set_xticklabels(["10⁻⁴", "10⁻³", "0.01", "0.1", "1", "10"], fontsize=6.8)
    axd.xaxis.set_minor_locator(mticker.NullLocator())
    axd.text(0.84, YH, "tolerance", fontsize=6.2, color=S.INK2, ha="right", va="center")
    axd.text(1.0, YH, "no answer\nin 120 min", transform=axd.get_yaxis_transform(), fontsize=6.0, color=S.INK2, ha="right", va="center",
             linespacing=1.1)
    axd.text(XT, YH, "USGS value", transform=axd.get_yaxis_transform(), fontsize=6.3, color=S.INK, ha="left", va="center")
    axd.set_xlabel("Deviation from the USGS value, in units of the tolerance (log scale)\n"
                   "← left: closer to the USGS value          right of 1: outside the tolerance →", fontsize=7.0, x=(1.0 + XT) / 2,
                   linespacing=1.5)
    fig.text(RX0, YT, "(d) The five requested values in the six runs", fontsize=8.5, fontweight="bold", ha="left", va="baseline")
    kw = dict(fontsize=6.2, handletextpad=0.15, columnspacing=1.2, borderaxespad=0.0, loc="lower left")
    h = [Line2D([], [], marker="o", ls="", ms=4.1, mfc=S.AGENT, mec="white", mew=0.5, label="AgentFloPy"),
         Line2D([], [], marker="o", ls="", ms=4.1, mfc=S.BARE, mec="white", mew=0.5, label="general coding agent")]
    fig.add_artist(fig.legend(handles=h, bbox_to_anchor=(RX0 - 0.006, 0.882), ncol=2, **kw))
    h = [Line2D([], [], marker="|", ls="", ms=7, mec=S.INK, mew=1.0, label="benchmark's reference run (MODFLOW 6.8.1)")]
    fig.legend(handles=h, bbox_to_anchor=(RX0 - 0.006, 0.840), ncol=1, **kw)
    bb = fig.get_tightbbox(fig.canvas.get_renderer())
    print("content extent (mm): x %.1f to %.1f, y %.1f to %.1f" % (bb.x0 / S.MM, bb.x1 / S.MM, bb.y0 / S.MM, bb.y1 / S.MM))
    print(S.save(fig, "fig_case_drought"))


if __name__ == "__main__":
    main()
