"""Fig. 1: experimental setup, top view, single column.
Positions live in LAYOUT and labels in LABELS, so moving or renaming a part is a one-line edit.
Output: ../setup.pdf and ../setup.svg.     Run:  python3 fig_setup.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Polygon, PathPatch, Circle
from matplotlib.path import Path
from matplotlib.transforms import Affine2D
import thesis_style as S

S.apply()

W, H = 100.0, 64.0
Y_TOP, Y_AX = 57.0, 36.0
LAYOUT = {
    "laser": (71.0, Y_TOP),   # output face of the laser
    "nd": (55.0, Y_TOP),
    "m1": (7.0, Y_TOP),
    "m2": (7.0, Y_AX),
    "lens": (15.0, Y_AX),
    "ph": (22.0, Y_AX),
    "bbo": (29.0, Y_AX),
    "bp": (37.0, Y_AX),
    "dm": (45.0, Y_AX),
    "pv": (53.0, Y_AX),
    "fc1": (86.0, Y_AX + 8.0),
    "fc2": (86.0, Y_AX - 8.0),
}
LABELS = {"nd": "ND", "m1": "M", "m2": "M", "lens": "L", "ph": r"P$_\mathrm{H}$", "bbo": r"$\beta$-BBO",
          "bp": "BP", "dm": "DM", "pv": r"P$_\mathrm{V}$"}
FIBER_BLUE = "#2E6FD0"     # jacket colour of the PM patch cables
OPTIC = "#DCE4EC"
EDGE = dict(ec=S.INK, lw=0.55)
FS = 6.4

fig = plt.figure(figsize=(S.COL_W, S.COL_W * H / W))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")


def rot(c, deg):
    return Affine2D().rotate_deg_around(c[0], c[1], deg) + ax.transData


def plate(c, h=7.0, t=1.0, fc=OPTIC, deg=0):
    ax.add_patch(Rectangle((c[0] - t / 2, c[1] - h / 2), t, h, transform=rot(c, deg), fc=fc, zorder=5, **EDGE))


def mirror(c, deg):
    h, t = 7.0, 1.4
    ax.add_patch(Rectangle((c[0], c[1] - h / 2), 0.55 * t, h, transform=rot(c, deg), fc=OPTIC, zorder=5, **EDGE))
    ax.add_patch(Rectangle((c[0] + 0.55 * t, c[1] - h / 2), 0.45 * t, h, transform=rot(c, deg), fc=S.INK,
                           ec=S.INK, lw=0.55, zorder=5))


def lens(c, h=7.4):
    th = np.linspace(-1, 1, 40)
    curve = [(c[0] + 0.4 + 1.3 * np.sqrt(1 - s * s), c[1] + s * h / 2) for s in th]
    ax.add_patch(Polygon([(c[0] - 0.5, c[1] - h / 2)] + curve + [(c[0] - 0.5, c[1] + h / 2)], closed=True,
                         fc=OPTIC, zorder=5, **EDGE))


def collimator(c, deg):
    ax.add_patch(Rectangle((c[0], c[1] - 1.6), 5.0, 3.2, transform=rot(c, deg), fc="#9AA3AD", zorder=5, **EDGE))
    ax.add_patch(Rectangle((c[0] - 0.7, c[1] - 1.2), 0.7, 2.4, transform=rot(c, deg), fc=OPTIC, zorder=5, **EDGE))
    return ax.transData.inverted().transform(rot(c, deg).transform((c[0] + 5.0, c[1])))


def label(key, dy=5.4):
    x, y = LAYOUT[key]
    x += {"bbo": 1.8, "ph": -0.9}.get(key, 0)
    ax.text(x, y + dy, LABELS[key], fontsize=FS, ha="center", va="bottom" if dy > 0 else "top")


def spcm(x0, y0, w=17.0, h=7.0, name="SPCM"):
    """Detector module: dark housing, fibre input on the right, BNC output on the left."""
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.9", fc="#2F343B",
                                ec=S.INK, lw=0.6, zorder=5))
    ax.add_patch(FancyBboxPatch((x0 + 0.8, y0 + h - 1.6), w - 1.6, 0.8, boxstyle="round,pad=0,rounding_size=0.3",
                                fc="#4A515B", lw=0, zorder=6))
    ax.add_patch(Rectangle((x0 + w, y0 + h / 2 - 0.9), 1.3, 1.8, fc="#B8BEC6", ec=S.INK, lw=0.5, zorder=6))
    ax.add_patch(Rectangle((x0 - 1.3, y0 + h / 2 - 0.8), 1.3, 1.6, fc="#C9A227", ec=S.INK, lw=0.5, zorder=6))
    ax.add_patch(Circle((x0 + 2.0, y0 + 1.6), 0.55, fc="#56D364", lw=0, zorder=6))
    ax.text(x0 + w / 2 + 0.8, y0 + h / 2 - 0.4, name, fontsize=FS, color="white", ha="center", va="center", zorder=7)


def scope(x0, y0, w=27.0, h=17.0):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=1.0", fc="#D9DDE2",
                                ec=S.INK, lw=0.6, zorder=5))
    sx0, sy0, sw, sh = x0 + 1.4, y0 + 2.6, w * 0.62, h - 4.2
    ax.add_patch(Rectangle((sx0, sy0), sw, sh, fc="#10151C", ec=S.INK, lw=0.5, zorder=6))
    for gx in np.linspace(sx0, sx0 + sw, 7)[1:-1]:
        ax.plot([gx, gx], [sy0, sy0 + sh], color="#2A3340", lw=0.3, zorder=6)
    for gy in np.linspace(sy0, sy0 + sh, 5)[1:-1]:
        ax.plot([sx0, sx0 + sw], [gy, gy], color="#2A3340", lw=0.3, zorder=6)
    # two traces: a Ch1 pulse train and a Ch3 trigger pulse
    tt = np.linspace(0, 1, 400)
    p1 = sum(np.exp(-((tt - c) / 0.018) ** 2) for c in (0.22, 0.61, 0.83))
    p3 = np.exp(-((tt - 0.5) / 0.02) ** 2)
    ax.plot(sx0 + tt * sw, sy0 + sh * (0.62 + 0.28 * p1), color="#F2C14E", lw=0.7, zorder=7)
    ax.plot(sx0 + tt * sw, sy0 + sh * (0.14 + 0.28 * p3), color="#4FC3F7", lw=0.7, zorder=7)
    for i, yy in enumerate(np.linspace(y0 + 4.0, y0 + h - 3.2, 3)):
        ax.add_patch(Circle((x0 + w - 4.5, yy), 1.05, fc="#7C838C", ec=S.INK, lw=0.4, zorder=6))
    ax.text(x0 + w / 2 - 3.5, y0 + 1.1, "Oscilloscope", fontsize=FS - 0.6, ha="center", va="center", zorder=7)
    return (x0 + w, y0 + h * 0.68), (x0 + w, y0 + h * 0.30)


L = LAYOUT
# ---------------- enclosures --------------------------------------------------------
# Enclosure 1: everything from the laser to the vertical polarizer (L-shaped); Enclosure 2: collection.
enc1 = [(2.0, 25.0), (59.5, 25.0), (59.5, 48.0), (98.0, 48.0), (98.0, 62.5), (2.0, 62.5)]
ax.add_patch(Polygon(enc1, closed=True, fc="none", ec="0.5", lw=0.6, ls=(0, (3, 2)), joinstyle="round", zorder=0))
ax.add_patch(Polygon([(59.5, 25.0), (98.0, 25.0), (98.0, 48.0), (59.5, 48.0)], closed=True, fc="#F7F3F2",
                     ec="none", zorder=0))
ax.plot([59.5, 98.0, 98.0, 59.5], [48.0, 48.0, 25.0, 25.0], color="0.5", lw=0.6, ls=(0, (3, 2)), zorder=0)
ax.plot([59.5, 59.5], [25.0, 48.0], color="#8A6E4B", lw=1.6, zorder=1)          # fabric divider
ax.text(3.0, 26.0, "Enclosure 1", fontsize=5.8, color="0.4", ha="left", va="bottom")
ax.text(61.0, 26.0, "Enclosure 2", fontsize=5.8, color="0.4", ha="left", va="bottom")
ax.text(60.3, 46.8, "Fabric\ndivider", fontsize=5.2, color="#7A5F38", ha="left", va="top", linespacing=1.0)
# cardboard baffle holding the bandpass filter in its single aperture
for y0, y1 in ((26.5, Y_AX - 4.2), (Y_AX + 4.2, 44.0)):
    ax.add_patch(Rectangle((L["bp"][0] - 0.5, y0), 1.0, y1 - y0, fc="#B08D5A", ec="#7A5F38", lw=0.4, zorder=4))
ax.text(L["bp"][0] - 1.0, 26.8, "Cardboard\nbaffle", fontsize=5.2, color="#7A5F38", ha="right", va="bottom",
        linespacing=1.0)

# ---------------- beams ----------------------------------------------------------------
S.glow(ax, [L["laser"][0], L["m1"][0], L["m2"][0], L["lens"][0]], [Y_TOP, Y_TOP, Y_AX, Y_AX], S.PUMP,
       lw=1.4, layers=4, spread=1.3, alpha=0.09)
ax.add_patch(Polygon([(L["lens"][0] + 1.0, Y_AX + 0.75), L["bbo"], (L["lens"][0] + 1.0, Y_AX - 0.75)],
                     fc=S.PUMP, lw=0, zorder=2))
ax.add_patch(Polygon([L["bbo"], (L["dm"][0], Y_AX + 0.7), (L["dm"][0], Y_AX - 0.7)], fc=S.PUMP, alpha=0.35,
                     lw=0, zorder=2))
ax.plot([L["dm"][0], L["dm"][0]], [Y_AX, 26.0], color=S.PUMP, lw=1.0, alpha=0.4, zorder=2)   # residual pump to wall
ax.add_patch(Polygon([L["bbo"], L["fc1"], L["fc2"]], fc=S.SPDC, alpha=0.09, lw=0, zorder=1))
for fc in ("fc1", "fc2"):
    S.glow(ax, [L["bbo"][0], L[fc][0] - 0.7], [Y_AX, L[fc][1]], S.SPDC, lw=0.8, layers=3, spread=1.1, alpha=0.10)

# ---------------- laser and optics -------------------------------------------------------
ax.add_patch(FancyBboxPatch((L["laser"][0], Y_TOP - 3.8), 24.0, 7.6, boxstyle="round,pad=0,rounding_size=1.0",
                            fc="#E9E4FA", zorder=5, **EDGE))
ax.add_patch(Rectangle((L["laser"][0] - 1.0, Y_TOP - 1.2), 1.0, 2.4, fc="#5A5F66", ec=S.INK, lw=0.5, zorder=5))
ax.text(L["laser"][0] + 12.0, Y_TOP, "CW laser\n408 nm", fontsize=FS, linespacing=1.0, ha="center", va="center", zorder=6)
plate(L["nd"], h=7.5, t=1.2, fc="#8C939B")
mirror(L["m1"], 135)
mirror(L["m2"], 225)
lens(L["lens"])
plate(L["ph"])
ax.add_patch(Rectangle((L["bbo"][0] - 1.5, Y_AX - 1.5), 3.0, 3.0, fc="#EBCFA8", zorder=5, **EDGE))
plate(L["bp"], h=8.2, fc="#E8B8B0")
plate(L["dm"], h=7.5, t=0.9, fc="#D9C8EA", deg=-45)
plate(L["pv"])
for k in ("nd", "lens", "ph", "bbo", "dm", "pv"):
    label(k)
label("bp", dy=8.6)
label("m1", dy=5.0)
label("m2", dy=-5.0)

# ---------------- collimators, fibres, detectors, scope ----------------------------------
ang = np.degrees(np.arctan2(L["fc1"][1] - Y_AX, L["fc1"][0] - L["bbo"][0]))
r1 = collimator(L["fc1"], ang)
r2 = collimator(L["fc2"], -ang)
ax.text(L["fc1"][0] + 2.5, L["fc1"][1] + 2.6, "FC", fontsize=FS, ha="center", va="bottom")
ax.text(L["fc2"][0] + 2.5, L["fc2"][1] - 2.6, "FC", fontsize=FS, ha="center", va="top")

spcm(62.0, 12.0, name="SPCM 1")
spcm(62.0, 2.0, name="SPCM 3")
c1, c3 = scope(16.0, 2.0)


def cable(p0, p1, c0, c1, color, lw):
    ax.add_patch(PathPatch(Path([p0, c0, c1, p1], [Path.MOVETO] + [Path.CURVE4] * 3), fc="none", ec=color,
                           lw=lw, zorder=4, capstyle="round"))


cable(tuple(r2), (80.3, 15.5), (93.5, r2[1] - 5), (92.0, 15.5), FIBER_BLUE, 1.1)
cable(tuple(r1), (80.3, 5.5), (99.3, r1[1] + 2), (99.3, 5.5), FIBER_BLUE, 1.1)
cable(c1, (60.7, 15.5), (c1[0] + 8, c1[1]), (52, 15.5), S.INK, 0.6)
cable(c3, (60.7, 5.5), (c3[0] + 8, c3[1]), (52, 5.5), S.INK, 0.6)
ax.text(50.0, 16.3, "Ch1", fontsize=5.6, ha="center", va="bottom")
ax.text(50.0, 6.3, "Ch3", fontsize=5.6, ha="center", va="bottom")

ax.text(0.4, 24.3, r"\textbf{(a)}", fontsize=8, ha="left", va="top", zorder=20)
S.save(fig, "setup")
