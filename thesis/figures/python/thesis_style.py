"""Shared look for every thesis figure. Change something here once and every figure follows.

Sizes follow the APS two-column layout: one column = 3.375 in (8.6 cm).
Labels are typeset by LaTeX in Computer Modern so they match the paper exactly
(set USE_TEX = False if LaTeX is not installed; a close look-alike font is used instead).
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

USE_TEX = True
COL_W = 3.375                      # inches, single column

# ---- colour palette ------------------------------------------------------------
PUMP = "#5B3CC4"                   # violet pump (407 nm)
SPDC = "#C0392B"                   # near-IR pairs (red by convention)
FIBER = "#E0A526"
INK = "#1B1B1F"
GREY = "#6B6F76"
LIGHT = "#EEF1F5"
# data series: crystal normal / rotated (SPDC off) / removed, and spectra
NORMAL, ROTATED, REMOVED = "#1F5FBF", "#E8743B", "#14A38B"
SERIES = [NORMAL, ROTATED, REMOVED, "#8E4DB5"]
# one colour per data set, used in every Results figure
A_INIT, A_REPK = "#9A9DA3", "#4A4E57"
SETCOL = {"A_initial": A_INIT, "A_repeaked": A_REPK, "B_normal": NORMAL, "B_rotated": ROTATED, "B_removed": REMOVED}
SETNAME = {"A_initial": "A, Initial", "A_repeaked": "A, Re-peaked", "B_normal": "B, Normal",
           "B_rotated": "B, Rotated", "B_removed": "B, Removed"}
DASHES = ["-", "--", "-.", ":"]


def apply():
    mpl.rcParams.update({
        "text.usetex": USE_TEX,
        "text.latex.preamble": r"\usepackage{amsmath}",
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman", "CMU Serif", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "axes.linewidth": 0.6, "axes.edgecolor": INK,
        "lines.linewidth": 1.1, "lines.markersize": 3.2,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
        "legend.frameon": False, "legend.handlelength": 2.0,
        "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.015,
        "pdf.fonttype": 42, "svg.fonttype": "none",
    })


def panel_label(ax, text, x=0.03, y=0.95, **kw):
    ax.text(x, y, rf"\textbf{{({text})}}" if USE_TEX else f"({text})", transform=ax.transAxes,
            ha="left", va="top", fontsize=8, **kw)


def glow(ax, xs, ys, color, lw=1.6, layers=4, spread=2.6, alpha=0.10, z=2):
    """Draw a line with a soft halo, used for laser beams and photons."""
    for k in range(layers, 0, -1):
        ax.plot(xs, ys, color=color, lw=lw + spread * k, alpha=alpha, solid_capstyle="round", zorder=z)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", zorder=z + 0.1)


def note(ax, text, xy, xytext, **kw):
    """Annotation with a thin curved arrow."""
    ax.annotate(text, xy=xy, xytext=xytext, fontsize=kw.pop("fontsize", 6.3), color=kw.pop("color", INK),
                ha=kw.pop("ha", "left"), va=kw.pop("va", "center"),
                arrowprops=dict(arrowstyle="-|>", lw=0.5, color=GREY, mutation_scale=5,
                                connectionstyle=kw.pop("conn", "arc3,rad=-0.2"), shrinkA=1, shrinkB=1.5), **kw)


def save(fig, name, outdir=".."):
    """Write PDF (used by LaTeX) and SVG (opens in Inkscape) side by side."""
    import os
    for ext in ("pdf", "svg"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"))
    plt.close(fig)
