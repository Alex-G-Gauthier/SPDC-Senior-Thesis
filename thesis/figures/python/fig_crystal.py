"""Fig.: the beta-BBO crystal (illustration, not to scale in thickness).
Pump (horizontally polarized, extraordinary) enters along z; the optic axis is cut at 29.2 deg to z in the
horizontal plane; the pairs leave on a cone, both vertically polarized (ordinary).
Run:  python3 fig_crystal.py  ->  ../crystal.pdf/.svg
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse, FancyArrowPatch, Arc
import thesis_style as S

S.apply()
fig, ax = plt.subplots(figsize=(S.COL_W, 1.6))
fig.subplots_adjust(0, 0, 1, 1)
ax.set_xlim(0, 112); ax.set_ylim(0, 50); ax.set_aspect("equal"); ax.axis("off")


def arrow(p0, p1, c, lw=1.2, ms=7, st="-|>", ls="-", z=5, a=1.0):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=st, mutation_scale=ms, color=c, lw=lw, ls=ls,
                                 shrinkA=0, shrinkB=0, zorder=z, alpha=a))


# crystal slab: front face (x 36-42 skew), depth drawn as offset
X0, Y0, H, Wd, dx, dy = 38, 9, 30, 4.5, 6, 5
front = [(X0, Y0), (X0 + Wd, Y0), (X0 + Wd, Y0 + H), (X0, Y0 + H)]
top = [(X0, Y0 + H), (X0 + Wd, Y0 + H), (X0 + Wd + dx, Y0 + H + dy), (X0 + dx, Y0 + H + dy)]
side = [(X0 + Wd, Y0), (X0 + Wd + dx, Y0 + dy), (X0 + Wd + dx, Y0 + H + dy), (X0 + Wd, Y0 + H)]
for poly, fc in ((side, "#BFD9E8"), (top, "#D8EAF3"), (front, "#A9CBE0")):
    ax.add_patch(Polygon(poly, closed=True, fc=fc, ec="#3B6E8F", lw=0.8, alpha=0.9, zorder=3))
cx, cy = X0 + Wd / 2 + dx / 2, Y0 + H / 2 + dy / 2
# pump
S.glow(ax, [3, cx], [cy, cy], S.PUMP, lw=1.8, z=2)
arrow((3, cy), (X0 - 1, cy), S.PUMP, lw=1.6, ms=8, z=6)
ax.text(8, cy + 3.2, "Pump, 407 nm", fontsize=6.5, color=S.PUMP, ha="left", va="bottom")
arrow((19, cy - 4.5), (27, cy - 4.5), S.PUMP, lw=0.8, ms=4.5, st="<|-|>")
ax.text(23, cy - 6.3, "H Polarized", fontsize=5.8, color=S.PUMP, ha="center", va="top")
# optic axis (in the horizontal plane, drawn foreshortened)
th = np.radians(29.2)
L = 24
arrow((cx - 2, cy), (cx - 2 + L * np.cos(th), cy - L * np.sin(th) * 0.55), "#1B4F72", lw=0.9, ms=5, ls=(0, (3, 1.5)), z=7)
ax.text(cx + 15, cy - 14.5, "Optic Axis", fontsize=5.8, color="#1B4F72", ha="left", va="center")
ax.add_patch(Arc((cx - 2, cy), 26, 26 * 0.55 * 1.6, theta1=-np.degrees(np.arctan(0.55 * np.tan(th))) - 2, theta2=0,
                 lw=0.6, color="#1B4F72", zorder=7))
ax.text(cx + 12.0, cy - 2.4, r"$29.2^\circ$", fontsize=5.8, color="#1B4F72", ha="left", va="center")
# cone
xe, rc = 90, 13.5
for s in (1, -1):
    ax.plot([cx + 1, xe], [cy, cy + s * rc], color=S.SPDC, lw=0.9, alpha=0.8, zorder=2)
ax.fill([cx + 1, xe, xe], [cy, cy + rc, cy - rc], color=S.SPDC, alpha=0.08, lw=0, zorder=1)
ax.add_patch(Ellipse((xe, cy), 5.5, 2 * rc, fc="none", ec=S.SPDC, lw=1.0, zorder=3))
S.glow(ax, [cx, 92], [cy, cy], S.PUMP, lw=1.0, z=2, alpha=0.06)
for yy in (cy + rc, cy - rc):
    arrow((xe + 4.5, yy - 2.6), (xe + 4.5, yy + 2.6), S.SPDC, lw=0.8, ms=4.5, st="<|-|>")
ax.text(xe - 4, cy + rc + 2.5, "Signal", fontsize=6, color=S.SPDC, ha="right", va="bottom")
ax.text(xe - 4, cy - rc - 2.5, "Idler", fontsize=6, color=S.SPDC, ha="right", va="top")
ax.text(xe + 8.5, cy, "Pairs,\n814 nm,\nV Polarized", fontsize=5.8, color=S.SPDC, ha="left", va="center",
        linespacing=1.0)
ax.text(X0 + 2, Y0 - 1.5, r"$\beta$-BBO" + "\n" + r"$5\times5\times1$ mm", fontsize=6.3, ha="center", va="top",
        linespacing=1.05)
S.save(fig, "crystal")
