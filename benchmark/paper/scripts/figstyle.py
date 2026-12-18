"""Shared style of the paper figures (matplotlib).

Colours: a three-colour categorical set checked with the dataviz palette validator on the paper surface
(lightness band, chroma, colour-blind separation of neighbours, contrast):  blue, orange, aqua.
Colour follows the entity in every figure:   blue = AgentFloPy,   orange = the general coding agent (same LLM, no toolkit).
Text is never drawn in a series colour.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

PAPER = Path(__file__).resolve().parents[1]
FIG = PAPER / "figures"
DATA = PAPER / "data"

SURFACE = "#ffffff"          # journal page
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
AGENT, BARE = BLUE, ORANGE
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#8a8985"
GRID = "#e4e3df"
BOX = "#f4f3ef"              # neutral fill of diagram boxes
BLUE_T, ORANGE_T, AQUA_T = "#e6f0fb", "#fdebe3", "#e1f5ee"   # tints for diagram groups

MM = 1 / 25.4
W1, W2 = 90 * MM, 190 * MM   # single and double column widths (Elsevier)

LLM = {"opus": "Opus 5.5", "sonnet55": "Sonnet 5.5", "haiku55": "Haiku 5.5"}


def setup() -> None:
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
        "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
        "axes.edgecolor": "#bdbcb7", "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "xtick.major.size": 0, "ytick.major.size": 0, "lines.linewidth": 1.6, "lines.markersize": 5,
        "legend.frameon": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE, "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.04,
        "pdf.fonttype": 42, "axes.titleweight": "bold", "axes.titlelocation": "left",
    })


def save(fig, name: str) -> Path:
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.png")
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)
    return FIG / f"{name}.png"


def panel(ax, letter: str, title: str = "") -> None:
    ax.set_title(f"({letter}) {title}" if title else f"({letter})")


# ------------------------------------------------------------------ diagram helpers
def canvas(w: float, h: float, xmax: float = 100.0, ymax: float | None = None):
    """A figure with one invisible axis in 'diagram units' (x 0..xmax, y 0..ymax, same scale)."""
    ymax = xmax * h / w if ymax is None else ymax
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)
    return fig, ax


def box(ax, x, y, w, h, text="", fc=BOX, ec="#bdbcb7", lw=0.7, fs=7.5, weight="normal", color=INK, r=1.2,
        va="center", ha="center", pad=1.2, ls="-", z=2):
    """A rounded box with its lower-left corner at (x, y); text centred (or top-left with va='top', ha='left')."""
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, ls=ls, zorder=z)
    ax.add_patch(p)
    if text:
        tx = x + w / 2 if ha == "center" else x + pad
        ty = y + h / 2 if va == "center" else y + h - pad
        ax.text(tx, ty, text, ha=ha, va=va, fontsize=fs, fontweight=weight, color=color, zorder=z + 1, linespacing=1.25)
    return p


def arrow(ax, p0, p1, color=INK2, lw=0.9, style="-|>", rad=0.0, ls="-", z=4, ms=7):
    a = FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, lw=lw, color=color, linestyle=ls,
                        connectionstyle=f"arc3,rad={rad}", zorder=z, shrinkA=0, shrinkB=0)
    ax.add_patch(a)
    return a


def label(ax, x, y, text, fs=7, color=INK2, ha="center", va="center", weight="normal", style="normal", rot=0, z=5):
    return ax.text(x, y, text, fontsize=fs, color=color, ha=ha, va=va, fontweight=weight, fontstyle=style,
                   rotation=rot, zorder=z, linespacing=1.25)
