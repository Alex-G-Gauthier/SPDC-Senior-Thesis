"""Fig.: signal--idler cross-correlation, every data set.
(a) the full +/-2.5 us record window, 50 ns bins, all five data sets (offset vertically)
(b) zoom on +/-30 ns, 3 ns bins, configuration B with the crystal normal and rotated
Data: data/results_crosscorr_full.csv (export_more.py), data/results_crosscorr.csv (export_results_data.py)
Run:  python3 fig_crosscorr.py  ->  ../crosscorr.pdf/.svg
"""
import numpy as np
import matplotlib.pyplot as plt
import thesis_style as S

S.apply()
f = np.genfromtxt("data/results_crosscorr_full.csv", delimiter=",", names=True)
z = np.genfromtxt("data/results_crosscorr.csv", delimiter=",", names=True)
SETS = [(k, S.SETNAME[k], S.SETCOL[k]) for k in S.SETCOL]
OFF = 2.6

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(S.COL_W, 3.55), gridspec_kw={"hspace": 0.38,
                                                                            "height_ratios": [1.65, 1]})
# (a) full window -------------------------------------------------------------------------
t = f["tau_ns"] / 1000.0
step = t[1] - t[0]
edges = np.r_[t - step / 2, t[-1] + step / 2]
offs, o_prev, e_prev = [], 0.0, None
for key, lab, col in SETS[::-1]:
    e_med = np.median(f[f"err_{key}"])
    o = 0.0 if e_prev is None else o_prev + 2.6 * (e_med + e_prev) + 0.95
    offs.append(o)
    o_prev, e_prev = o, e_med
    g, e = f[f"g2_{key}"], f[f"err_{key}"]
    ax1.axhline(1 + o, color=col, lw=0.5, ls=(0, (1, 1.5)), zorder=1)
    ax1.stairs(g + e + o, edges, baseline=g - e + o, fill=True, color=col, alpha=0.16, lw=0, zorder=2)
    ax1.stairs(g + o, edges, color=col, lw=0.8, zorder=3)
    ax1.text(2.6, 1 + o, lab + "\n" + rf"$\sigma\approx{e_med:.2f}$", fontsize=5.9, color=col, ha="left",
             va="center", linespacing=1.05)
ax1.axvline(0, color=S.SPDC, lw=0.5, ls=(0, (4, 2)), zorder=0)
ax1.set_xlim(-2.5, 2.5)
ax1.set_ylim(-1.3, offs[-1] + 3.0)
ax1.set_yticks([1 + o for o in offs])
ax1.set_yticklabels(["1"] * 5)
ax1.set_xlabel(r"Delay $\tau = t_1 - t_3$ ($\mu$s), 50 ns Bins")
ax1.set_ylabel(r"$g^{(2)}_{si}(\tau)$, Offset")
S.panel_label(ax1, "a", x=-0.17, y=1.0)

# (b) zoom --------------------------------------------------------------------------------
tau = z["tau_ns"]
ax2.axhline(1, color=S.GREY, lw=0.7, ls=(0, (1, 1.5)), zorder=1)
ax2.axhline(2, color=S.SPDC, lw=0.7, ls=(0, (5, 2)), zorder=1)
for key, col, mk, lab, dx in (("B_normal", S.NORMAL, "o", "B, Normal", -0.35),
                               ("B_rotated", S.ROTATED, "s", "B, Rotated (SPDC Off)", 0.35)):
    ax2.errorbar(tau + dx, z[f"g2_{key}"], yerr=z[f"err_{key}"], fmt=mk, ms=3.2, mfc=col, mec="white", mew=0.35,
                 ecolor=col, elinewidth=0.7, label=lab, zorder=3)
ax2.text(-29, 2.06, "Classical Limit", fontsize=6, color=S.SPDC, ha="left", va="bottom")
ax2.set_xlim(-30, 30)
ax2.set_ylim(0, 3.9)
ax2.set_xlabel(r"Delay $\tau$ (ns), 3 ns Bins")
ax2.set_ylabel(r"$g^{(2)}_{si}(\tau)$")
ax2.legend(loc="upper left", ncol=2, columnspacing=0.8, fontsize=5.8, handletextpad=0.3, borderaxespad=0.25)
S.panel_label(ax2, "b", x=-0.17, y=1.0)
fig.subplots_adjust(left=0.17, right=0.80, top=0.98, bottom=0.08)
S.save(fig, "crosscorr")
