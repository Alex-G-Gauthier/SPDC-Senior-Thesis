"""Fig.: measured pump spectrum.  Data: data/pump_spectrum_grating*.csv
(a) the same laser measured with three gratings: the peak moves, the laser does not
(b) high-resolution detail showing the longitudinal-mode comb
Run:  python3 fig_pump_spectrum.py   ->  ../pump_spectrum.pdf/.svg
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
import thesis_style as S

S.apply()
GRATINGS = ["300", "1200", "1800"]
ADOPTED, UNC = 407.2, 0.3


def load(g):
    x, y = np.loadtxt(f"data/pump_spectrum_grating{g}.csv", delimiter=",", comments="#", skiprows=2, unpack=True)
    y = y - np.median(y)
    return x, y / y.max()


fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(S.COL_W, 3.0), gridspec_kw={"hspace": 0.55})

# (a) overlay -----------------------------------------------------------------------
ax1.axvspan(ADOPTED - UNC, ADOPTED + UNC, color=S.PUMP, alpha=0.12, lw=0, zorder=0)
NAMES = {"300": "300 gr/mm, Cold", "1200": "1200, Warm", "1800": "1800, Warm"}
for k, g in enumerate(GRATINGS):
    x, y = load(g)
    ax1.plot(x, y, color=S.SERIES[k], ls=S.DASHES[k], lw=0.95, zorder=3, label=NAMES[g])
ax1.axvline(408.0, color=S.INK, lw=0.6, ls=(0, (1, 1.6)))
ax1.text(408.08, 1.30, "Label\n408 nm", fontsize=5.8, ha="left", va="center", linespacing=1.0)
ax1.text(ADOPTED, 1.42, "Adopted\n" + rf"${ADOPTED}\pm{UNC}$ nm", fontsize=5.8, ha="center", va="center",
         color=S.PUMP, linespacing=1.0, bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
ax1.legend(loc="upper left", fontsize=5.6, ncol=3, handlelength=1.6, columnspacing=0.8,
           borderaxespad=0.25, handletextpad=0.4)
ax1.set_xlim(404.6, 409.4)
ax1.set_ylim(-0.03, 2.0)
ax1.set_yticks([0, 0.5, 1.0, 1.5])
ax1.set_xlabel(r"Wavelength (nm)")
ax1.set_ylabel(r"Norm. Intensity")
S.panel_label(ax1, "a", x=0.03, y=0.72)

# (b) high-resolution detail ---------------------------------------------------------
x, y = load("1800")
m = (x > 406.3) & (x < 407.7)
ax2.fill_between(x[m], 0, y[m], color=S.SERIES[2], alpha=0.15, lw=0)
ax2.plot(x[m], y[m], color=S.SERIES[2], lw=0.9)
p, _ = find_peaks(y, height=0.08, distance=2)
p = p[(x[p] > 406.3) & (x[p] < 407.7)]
for xi, yi in zip(x[p], y[p]):
    ax2.plot([xi, xi], [yi + 0.05, yi + 0.13], color=S.INK, lw=0.6)
span = x[p].max() - x[p].min()
ax2.annotate("", xy=(x[p].min(), 1.2), xytext=(x[p].max(), 1.2),
             arrowprops=dict(arrowstyle="<|-|>", lw=0.5, mutation_scale=5, color=S.INK, shrinkA=0, shrinkB=0))
ax2.text(x[p].mean(), 1.25, rf"{len(p)} Longitudinal Modes Within {span:.2f} nm", fontsize=6, ha="center",
         va="bottom")
ax2.set_xlim(406.35, 407.65)
ax2.set_ylim(0, 1.5)
ax2.set_yticks([0, 0.5, 1.0])
ax2.set_xlabel(r"Wavelength (nm), 1800 gr/mm Grating")
ax2.set_ylabel(r"Norm. Intensity")
S.panel_label(ax2, "b", x=0.03, y=0.95)

S.save(fig, "pump_spectrum")
print(f"modes {len(p)}, span {span:.3f}, spacing {span/(len(p)-1):.3f}")
