"""Fig.: coincidence histograms, the standard SPDC plot.
(a) Crystal normal and (b) crystal rotated (SPDC off): channel-1 detections per 1 ns bin after each channel-3
    trigger, configuration B, with the chance level and the 3 ns window at the measured channel delay.
(c) Observed vs chance coincidences in that window for every data set.
Data: data/results_coinc_hist.csv, data/results_coinc_limits.csv  (export_coinc.py, coinc_limits.py)
Run:  python3 fig_coinc.py  ->  ../coincidences.pdf/.svg
"""
import csv
import numpy as np
import matplotlib.pyplot as plt
import thesis_style as S

S.apply()
TAU0, HALF = 2.13, 1.5
h = np.genfromtxt("data/results_coinc_hist.csv", delimiter=",", names=True)
lim = [r for r in csv.DictReader(open("data/results_coinc_limits.csv")) if r["set"] in S.SETCOL]
t = h["tau_ns"]; edges = np.r_[t - 0.5, t[-1] + 0.5]

fig = plt.figure(figsize=(S.COL_W, 4.2))
gs = fig.add_gridspec(3, 1, height_ratios=[1, 1, 1.15], hspace=0.12, left=0.14, right=0.97, top=0.97, bottom=0.075)
axa = fig.add_subplot(gs[0]); axb = fig.add_subplot(gs[1], sharex=axa)
gs.update(hspace=0.12)
for ax, key, title in ((axa, "B_normal", "Crystal Normal"), (axb, "B_rotated", r"Rotated $90^\circ$, SPDC Off")):
    c = S.SETCOL[key]
    cnt, lam = h[f"counts_{key}"], h[f"chance_{key}"][0]
    ax.axvspan(TAU0 - HALF, TAU0 + HALF, color=S.SPDC, alpha=0.10, lw=0, zorder=0)
    for xv in (TAU0 - HALF, TAU0 + HALF):
        ax.axvline(xv, color=S.SPDC, lw=0.8, ls=(0, (2, 1.2)), zorder=5)
    ax.bar(t, cnt, width=1.0, color=c, alpha=0.75, lw=0, zorder=2)
    ax.axhline(lam, color=S.INK, lw=0.9, ls=(0, (4, 2)), zorder=3)
    ax.text(29.5, lam + 0.25, f"Chance Level, {lam:.1f} per ns", fontsize=6, ha="right", va="bottom", zorder=4,
            bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
    ax.text(-29.3, 7.6, title, fontsize=6.8, ha="left", va="top", color=c,
            bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
    ax.set_ylim(0, 8.3); ax.set_yticks([0, 2, 4, 6, 8]); ax.set_xlim(-30, 30)
    ax.set_ylabel("Counts per ns")
axa.text(TAU0 + HALF + 0.6, 7.6, "Window at the\nExpected Pair Delay", fontsize=6, color=S.SPDC, ha="left", va="top",
         linespacing=1.0,
         bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85))
plt.setp(axa.get_xticklabels(), visible=False)
axb.set_xlabel(r"Delay Between Detections $\tau = t_1 - t_3$ (ns)")
S.panel_label(axa, "a", x=-0.13, y=1.06); S.panel_label(axb, "b", x=-0.13, y=1.06)

# (c) ------------------------------------------------------------------------------
gs2 = fig.add_gridspec(3, 1, height_ratios=[1, 1, 1.15], hspace=0.62, left=0.14, right=0.97, top=0.97, bottom=0.075)
axc = fig.add_subplot(gs2[2])
for i, r in enumerate(lim):
    c, n, b = S.SETCOL[r["set"]], int(r["observed"]), float(r["chance"])
    axc.bar(i, b, width=0.6, color=c, alpha=0.25, lw=0.8, edgecolor=c, zorder=1)
    lo, hi = (0 if n == 0 else n - np.sqrt(n)), n + np.sqrt(max(n, 1))
    axc.errorbar(i, n, yerr=[[n - lo], [hi - n]], fmt="o", ms=4.2, mfc=c, mec="white", mew=0.5, ecolor=c,
                 elinewidth=0.9, capsize=1.8, zorder=3)
axc.errorbar([], [], yerr=[], fmt="o", ms=4.2, color=S.INK, label=r"Observed ($\pm\sqrt{N}$)")
axc.bar([0], [0], color="0.5", alpha=0.3, edgecolor="0.5", label="Expected by Chance")
axc.set_xticks(range(len(lim)))
axc.set_xticklabels([S.SETNAME[r["set"]].replace(", ", "\n") for r in lim], fontsize=6.5, linespacing=1.0)
axc.tick_params(axis="x", length=0)
axc.set_ylim(0, 14); axc.set_yticks([0, 4, 8, 12])
axc.set_ylabel("Counts in Window")
axc.legend(loc="upper left", fontsize=6, borderaxespad=0.3, handlelength=1.3, labelspacing=0.25)
S.panel_label(axc, "c", x=-0.13, y=1.12)
S.save(fig, "coincidences")
