"""Fig.: the rotation control.  Singles rates of both detectors in configuration B with the crystal
normal, rotated by 90 deg (SPDC switched off), and removed.  Bars are inverse-variance weighted means
of all runs; dots are the individual runs.
Data: data/results_singles_by_run.csv (export_more.py).   Run:  python3 fig_origin.py -> ../origin.pdf/.svg
"""
import csv
import numpy as np
import matplotlib.pyplot as plt
import thesis_style as S

S.apply()
rows = list(csv.DictReader(open("data/results_singles_by_run.csv")))
CONDS = ["B_normal", "B_rotated", "B_removed"]
LABS = ["Crystal\nNormal", "Rotated $90^\\circ$\n(SPDC Off)", "Crystal\nRemoved"]

fig, ax = plt.subplots(figsize=(S.COL_W, 2.35))
W = 0.36
means = {}
for gi, key in enumerate(CONDS):
    rr = [r for r in rows if r["set"] == key]
    for j, (ch, hatch) in enumerate((("R1", None), ("R3", "////"))):
        v = np.array([float(r[f"{ch}_cps"]) for r in rr]) / 1e3
        e = np.array([float(r[f"{ch}_err"]) for r in rr]) / 1e3
        w = 1 / e**2
        m, em = np.sum(w * v) / np.sum(w), 1 / np.sqrt(np.sum(w))
        means[(key, ch)] = (m, em)
        x = gi + (j - 0.5) * W
        ax.bar(x, m, W * 0.9, color=S.SETCOL[key], alpha=0.85 if j == 0 else 0.35, hatch=hatch,
               edgecolor=S.SETCOL[key], lw=0.6, zorder=2)
        ax.errorbar(x, m, yerr=em, fmt="none", ecolor=S.INK, elinewidth=0.7, capsize=1.6, zorder=3)
        ax.plot(x + np.linspace(-0.08, 0.08, len(v)) if len(v) > 1 else [x], v, "o", ms=2.2, mfc="white",
                mec=S.INK, mew=0.5, zorder=4)
# legend proxies
ax.bar([0], [0], color="0.4", label="Ch1 Singles")
ax.bar([0], [0], color="0.4", alpha=0.35, hatch="////", edgecolor="0.4", label="Ch3 Singles (Trigger)")
ax.plot([], [], "o", ms=2.2, mfc="white", mec=S.INK, mew=0.5, label="Individual Runs")
m0, m1 = means[("B_normal", "R1")][0], means[("B_rotated", "R1")][0]
ax.annotate("", xy=(1 - W / 2, 25.0), xytext=(-W / 2, 25.0),
            arrowprops=dict(arrowstyle="-|>", lw=0.7, color=S.GREY, mutation_scale=6))
ax.text(0.5 - W / 2, 25.6, "SPDC Switched Off: No Drop in Counts", fontsize=6.4, ha="center", va="bottom")
ax.set_xticks(range(3))
ax.set_xticklabels(LABS, fontsize=6.8, linespacing=1.05)
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, 29)
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel(r"Singles Rate (kcounts/s)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=6, borderaxespad=0.2, handlelength=1.3, columnspacing=0.9, frameon=False)
S.save(fig, "origin")
for k, v in means.items():
    print(k, np.round(v, 2))
