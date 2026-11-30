"""Fig. 2: SPDC energy diagram (a) and momentum conservation (b).
Energies are drawn to scale in eV.  |g> ground state (top of the filled valence band),
|v1>, |v2> virtual levels, |e> excited states (conduction band, never reached).
Run:  python3 fig_spdc_physics.py   ->  ../spdc_physics.pdf/.svg
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Arc, Rectangle
import thesis_style as S

S.apply()
HC = 1239.84                 # eV nm
LAM_P = 407.2                # nm, warmed pump (Results)
E_P = HC / LAM_P             # 3.04 eV
E_S = E_P / 2                # 1.52 eV
E_GAP = 6.5                  # eV, BBO absorption edge near 190 nm
VIOLET, RED = S.PUMP, S.SPDC

fig = plt.figure(figsize=(S.COL_W, 3.55))
ax = fig.add_axes([0.12, 0.43, 0.86, 0.56])
axk = fig.add_axes([0.02, 0.0, 0.96, 0.37])


def arrow(a, p0, p1, color, lw=1.8, ms=9, style="-|>"):
    a.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, color=color, lw=lw,
                                shrinkA=0, shrinkB=0, zorder=5))


# ---------------- (a) energy diagram ------------------------------------------------
XL, XR = 0.0, 10.0
for k in range(14):        # bands fade away from the gap
    ax.add_patch(Rectangle((XL, E_GAP + 1.4 * k / 14), XR, 1.4 / 14, fc="#C9D3E6", alpha=0.8 - 0.05 * k, ec="none"))
    ax.add_patch(Rectangle((XL, -1.0 * (k + 1) / 14), XR, 1.0 / 14, fc="#B9C4D6", alpha=0.9 - 0.05 * k, ec="none"))
ax.plot([XL, XR], [E_GAP, E_GAP], color=S.INK, lw=0.8)
ax.plot([XL, XR], [0, 0], color=S.INK, lw=1.0)
ax.text(0.25, E_GAP + 0.7, r"Conduction Band, $|e\rangle$", fontsize=6.6, ha="left", va="center", color="0.25")
ax.text(0.25, -0.5, r"Valence Band, Ground State $|g\rangle$", fontsize=6.6, ha="left", va="center", color="0.25")

# virtual levels
x0v, x1v = 3.9, 7.6
for E, lab in ((E_P, r"$|v_1\rangle$"), (E_S, r"$|v_2\rangle$")):
    ax.plot([x0v, x1v], [E, E], color="0.35", lw=0.9, ls=(0, (4, 2)))
    ax.text(x1v + 0.15, E, lab, fontsize=7.5, ha="left", va="center")
ax.text(x1v + 0.95, (E_P + E_S) / 2, "Virtual\nLevels", fontsize=6, color="0.35", ha="left", va="center",
        linespacing=1.0)

# transitions
xp, xs, xi = 3.9, 5.4, 6.9
arrow(ax, (xp, 0), (xp, E_P), VIOLET, lw=2.4)
arrow(ax, (xs, E_P), (xs, E_S), RED)
arrow(ax, (xi, E_S), (xi, 0), RED)
ax.text(xp - 0.18, E_P / 2, r"$\hbar\omega_p$" + "\n" + rf"{E_P:.2f} eV", fontsize=6.8, color=VIOLET, ha="right",
        va="center", linespacing=1.15)
ax.text(xs + 0.18, (E_P + E_S) / 2, r"$\hbar\omega_s$" + "\n" + rf"{E_S:.2f} eV", fontsize=6.8, color=RED,
        ha="left", va="center", linespacing=1.15)
ax.text(xi + 0.18, E_S / 2, r"$\hbar\omega_i$" + "\n" + rf"{E_S:.2f} eV", fontsize=6.8, color=RED, ha="left",
        va="center", linespacing=1.15)

# band gap
xb = 1.2
arrow(ax, (xb, 0.05), (xb, E_GAP - 0.05), "0.35", lw=0.6, ms=5, style="<|-|>")
ax.text(xb + 0.2, 4.7, r"$E_g \approx 6.5$ eV", fontsize=6.6, color="0.3", ha="left", va="center")
ax.text(9.85, 5.3, r"$\hbar\omega_p = \hbar\omega_s + \hbar\omega_i$", fontsize=7.2, ha="right", va="center")

ax.set_xlim(XL, XR)
ax.set_ylim(-1.0, E_GAP + 1.4)
ax.set_xticks([])
ax.set_yticks([0, 1, 2, 3, 4, 5, 6])
ax.minorticks_off()
ax.tick_params(which="both", right=False, top=False)
for side in ("top", "right", "bottom"):
    ax.spines[side].set_visible(False)
ax.set_ylabel(r"Energy (eV)")
S.panel_label(ax, "a", x=-0.12, y=1.0)

# ---------------- (b) momentum conservation (angle exaggerated) ---------------------
L, h = 7.0, 1.45
X0 = 1.3
ang = np.degrees(np.arctan2(h, L / 2))
# mirror-image pair (another azimuth on the cone), faint
for p0, p1 in (((X0, 0), (X0 + L / 2, -h)), ((X0 + L / 2, -h), (X0 + L, 0))):
    axk.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=7, color=RED, lw=0.9, alpha=0.35,
                                  ls=(0, (3, 2)), shrinkA=0, shrinkB=0, zorder=3))
arrow(axk, (X0, 0), (X0 + L, 0), VIOLET, lw=2.2, ms=10)
arrow(axk, (X0, 0), (X0 + L / 2, h), RED, lw=1.6, ms=9)
arrow(axk, (X0 + L / 2, h), (X0 + L, 0), RED, lw=1.6, ms=9)
axk.add_patch(Arc((X0, 0), 4.4, 4.4, theta1=0, theta2=ang, lw=0.9, color=S.INK, zorder=6))
am = np.radians(ang / 2)
axk.text(X0 + 2.45 * np.cos(am), 2.45 * np.sin(am), r"$\theta_{\mathrm{in}}$", fontsize=9, ha="left", va="center")
axk.text(X0 + 0.72 * L, -0.12, r"$\mathbf{k}_p$ (Pump)", ha="center", va="top", fontsize=7.5, color=VIOLET)
axk.text(X0 + L / 4 - 0.2, h / 2 + 0.2, r"$\mathbf{k}_s$ (Signal)", ha="right", va="bottom", fontsize=7.5, color=RED)
axk.text(X0 + 3 * L / 4 + 0.2, h / 2 + 0.2, r"$\mathbf{k}_i$ (Idler)", ha="left", va="bottom", fontsize=7.5,
         color=RED)
axk.text(X0 + L / 2, -h - 0.25, "Another Pair, Rotated About the Pump", fontsize=6, color=RED, alpha=0.7,
         ha="center", va="top")
axk.text(X0 + L + 0.35, -0.75, r"$\mathbf{k}_p = \mathbf{k}_s + \mathbf{k}_i$", fontsize=8, ha="left",
         va="center")
axk.set_xlim(0, 11.6)
axk.set_ylim(-2.15, 2.0)
axk.set_aspect("equal")
axk.axis("off")
axk.text(0.0, 2.0, r"\textbf{(b)}" if S.USE_TEX else "(b)", fontsize=8, ha="left", va="top")

S.save(fig, "spdc_physics")
