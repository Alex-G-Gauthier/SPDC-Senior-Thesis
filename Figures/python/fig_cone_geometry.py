"""Fig.: how the cone angle is measured (perspective sketch, angle exaggerated).
Run:  python3 fig_cone_geometry.py  ->  ../cone_geometry.pdf/.svg
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Arc, FancyArrowPatch, Ellipse
import thesis_style as S

S.apply()
HALF = 8.0                      # drawn half-angle (deg), exaggerated for legibility
X0 = 12.0                       # crystal position
PLANES = [(50.0, 1), (82.0, 2)] # (z position, index)
XE = 95.0                       # end of drawn cone
ECC = 0.28                      # ring width / ring height (perspective)
W, H = 100.0, 34.0

fig = plt.figure(figsize=(S.COL_W, S.COL_W * H / W))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(-19.5, 14.5); ax.set_aspect("equal"); ax.axis("off")
t = np.tan(np.radians(HALF))
r_end = (XE - X0) * t

# cone body (light) and edges
ax.add_patch(Polygon([(X0, 0), (XE, r_end), (XE, -r_end)], fc=S.SPDC, alpha=0.07, lw=0, zorder=1))
for s in (1, -1):
    S.glow(ax, [X0, XE], [0, s * r_end], S.SPDC, lw=0.9, layers=3, spread=1.2, alpha=0.10, z=3)
ax.add_patch(Ellipse((XE, 0), 2 * ECC * r_end, 2 * r_end, fc=S.SPDC, alpha=0.10, ec=S.SPDC, lw=0.7, zorder=2))

# pump
S.glow(ax, [1, 97], [0, 0], S.PUMP, lw=1.3, layers=4, spread=1.3, alpha=0.09, z=4)
ax.add_patch(FancyArrowPatch((95, 0), (99, 0), arrowstyle="-|>", mutation_scale=7, color=S.PUMP, lw=1.3, zorder=5))
ax.text(1.5, 0.9, "Pump", fontsize=6.5, color=S.PUMP, ha="left", va="bottom")

# crystal (small slab drawn in perspective)
ax.add_patch(Polygon([(X0 - 1.0, -4.0), (X0 + 1.0, -3.0), (X0 + 1.0, 4.6), (X0 - 1.0, 3.6)], closed=True,
                     fc="#EBCFA8", ec=S.INK, lw=0.6, zorder=5))
ax.text(X0 - 2.2, -4.6, r"$\beta$-BBO", fontsize=6.5, ha="right", va="top")

# measurement planes: ring, two count maxima, separation D
for z, k in PLANES:
    r = (z - X0) * t
    ring_w = 2 * ECC * r
    ax.add_patch(Arc((z, 0), ring_w, 2 * r, theta1=90, theta2=270, lw=0.7, color=S.SPDC, zorder=3))
    ax.add_patch(Arc((z, 0), ring_w, 2 * r, theta1=-90, theta2=90, lw=0.7, color=S.SPDC, ls=(0, (2, 1.5)),
                     zorder=3))
    ax.plot([z, z], [r, -r], "o", ms=3.0, mfc="white", mec=S.INK, mew=0.8, zorder=6)
    ax.add_patch(FancyArrowPatch((z + 3.2, r), (z + 3.2, -r), arrowstyle="<|-|>", mutation_scale=5, lw=0.6,
                                 color=S.INK, shrinkA=0, shrinkB=0, zorder=6))
    ax.text(z + 4.0, r * 0.45, rf"$D_{k}$", fontsize=7, ha="left", va="center")
    # distance from crystal
    yd = -12.0 - 5.0 * (k - 1)
    ax.plot([z, z], [-r - 0.8, yd - 0.8], color="0.6", lw=0.4, ls=":", zorder=1)
    ax.add_patch(FancyArrowPatch((X0, yd), (z, yd), arrowstyle="<|-|>", mutation_scale=5, lw=0.55, color=S.INK,
                                 shrinkA=0, shrinkB=0))
    ax.text((X0 + z) / 2, yd + 0.4, rf"$z_{k}$", fontsize=7, ha="center", va="bottom")
ax.plot([X0, X0], [-6.5, -17.8], color="0.6", lw=0.4, ls=":", zorder=1)

# half angle
ax.add_patch(Arc((X0, 0), 40, 40, theta1=-HALF, theta2=0, lw=0.6, color=S.INK, zorder=5))
ax.text(X0 + 20.8, -1.6, r"$\theta_{\mathrm{out}}$", fontsize=7, ha="left", va="center")

S.save(fig, "cone_geometry")
