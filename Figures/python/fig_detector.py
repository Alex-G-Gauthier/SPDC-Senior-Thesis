"""Fig.: what the detection chain does.
(a) trigger-averaged Ch3 pulse (reflection) and the crosstalk it induces on Ch1 (x50)
(b) Ch1 inter-arrival histogram vs the Poisson expectation
Data: data/results_waveforms.csv, data/results_autocorr.csv.   Run:  python3 fig_detector.py
"""
import numpy as np
import matplotlib.pyplot as plt
import thesis_style as S

S.apply()
w = np.loadtxt("data/results_waveforms.csv", delimiter=",", skiprows=1)
a = np.loadtxt("data/results_autocorr.csv", delimiter=",", skiprows=1)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(S.COL_W, 3.3), gridspec_kw={"hspace": 0.48})

# (a) pulse shape --------------------------------------------------------------------
t, v3, v1 = w.T
ax1.fill_between(t, 0, v3, color=S.NORMAL, alpha=0.13, lw=0)
ax1.plot(t, v3, color=S.NORMAL, lw=1.1, label="Ch3 Pulse (Average)")
ax1.plot(t, 50 * v1, color=S.ROTATED, lw=0.9, ls="--", label=r"Ch1 Crosstalk $\times 50$")
ax1.axhline(1.0, color=S.GREY, lw=0.6, ls=(0, (1, 1.5)))
ax1.text(58, 1.06, "1.0 V Threshold", fontsize=6, color=S.GREY, ha="right", va="bottom")
k = np.argmin(np.abs(t - 20.0))
S.note(ax1, "Reflection", xy=(t[k], v3[k]), xytext=(31, 0.75), conn="arc3,rad=0.3", fontsize=6.1)
ax1.set_xlim(-12, 60)
ax1.set_ylim(-0.6, 2.75)
ax1.set_xlabel(r"Time After Trigger (ns)")
ax1.set_ylabel(r"Voltage (V)")
ax1.legend(loc="upper right", fontsize=6, handlelength=1.8, borderaxespad=0.3)
S.panel_label(ax1, "a")

# (b) Ch1 inter-arrival histogram ------------------------------------------------------
lo, hi, pairs, exp_, g, e = a.T
w_ = hi - lo
dens, edens, pdens = pairs / w_, np.sqrt(np.maximum(pairs, 1)) / w_, exp_ / w_
ax2.axvspan(1, 23, color="0.90", lw=0, zorder=0)
ax2.text(4.8, 0.014, "Dead\nTime", fontsize=6, color="0.35", ha="center", va="bottom", linespacing=1.0)
ax2.axvspan(23, 100, color="#FDEBD9", lw=0, zorder=0)
ax2.text(48, 0.014, "After-\npulsing", fontsize=6, color="#A0521E", ha="center", va="bottom", linespacing=1.0)
edges = np.r_[lo, hi[-1]]
edges[0] = 1.0
ax2.stairs(pdens, edges, color=S.GREY, lw=0.9, ls="--", zorder=2, label="Poisson Expectation")
ax2.stairs(dens, edges, color=S.NORMAL, lw=0, fill=True, alpha=0.18, zorder=1)
ax2.stairs(dens, edges, color=S.NORMAL, lw=1.0, zorder=3, label="Observed")
ok = pairs > 0
cen = np.sqrt(np.maximum(lo, 1) * hi)
ax2.errorbar(cen[ok], dens[ok], yerr=edens[ok], fmt="none", ecolor=S.NORMAL, elinewidth=0.6, zorder=4)
ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.set_xlim(1, 4500)
ax2.set_ylim(0.01, 30)
ax2.set_xlabel(r"Time Between Two Ch1 Detections (ns)")
ax2.set_ylabel(r"Pairs per ns")
ax2.legend(loc="upper right", fontsize=6, handlelength=1.8, borderaxespad=0.3)
S.panel_label(ax2, "b", x=0.04, y=0.95)
S.save(fig, "detector")
