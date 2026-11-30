"""Fig.: one bandpass filter for two photons.
(a) Measured transmission of the Thorlabs FBH810-10 (typical data, data/filter_FBH810-10_thorlabs.csv) for one
    photon, and the probability that BOTH photons of a pair pass, versus signal wavelength, at the warm pump
    (407.2 nm).  Example pairs above.  (b) Width of the band in which both pass, versus pump wavelength.
Run:  python3 fig_filter.py  ->  ../filter_acceptance.pdf/.svg  (+ data/filter_acceptance.csv)
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
import thesis_style as S

S.apply()
LP, LP_UNC = 407.2, 0.3
d = np.loadtxt("data/filter_FBH810-10_thorlabs.csv", delimiter=",", skiprows=1)
lam, T = d[:, 0], d[:, 1]
_p = PchipInterpolator(lam, T)
Tf = lambda x: np.clip(np.where((x >= lam[0]) & (x <= lam[-1]), _p(x), 0.0), 0, 100)
partner = lambda ls, lp: 1 / (1 / lp - 1 / ls)


def joint_band(lp):
    ls = np.linspace(780, 850, 7001)
    return np.trapezoid(Tf(ls) / 100 * Tf(partner(ls, lp)) / 100, ls)


fig, (ax, axb) = plt.subplots(2, 1, figsize=(S.COL_W, 3.7), gridspec_kw={"height_ratios": [1.7, 1], "hspace": 0.45})
# (a) -------------------------------------------------------------------------------
x = np.linspace(798, 832, 1400)
both = Tf(x) * Tf(partner(x, LP)) / 100
ax.fill_between(x, Tf(x), color="0.88", lw=0, zorder=1)
ax.plot(x, Tf(x), color=S.INK, lw=1.0, zorder=3, label="One Photon")
m = (lam > 798) & (lam < 832)
ax.plot(lam[m], T[m], "o", ms=1.8, color=S.INK, zorder=4)
ax.fill_between(x, both, color=S.SPDC, alpha=0.35, lw=0, zorder=2)
ax.plot(x, both, color=S.SPDC, lw=1.1, zorder=3, label="Both Photons")
c0 = 2 * LP
ax.axvline(c0, color=S.PUMP, lw=0.8, ls=(0, (4, 2)), zorder=2)
ax.text(c0 + 0.3, 106, r"$2\lambda_p$", color=S.PUMP, fontsize=6.8, ha="left", va="center")
S.note(ax, f"Only {joint_band(LP):.1f} nm\nof Pairs Pass", xy=(815.6, 22), xytext=(820.5, 30), fontsize=6.3,
       conn="arc3,rad=-0.2")
# example pairs
for y, ls, lab in ((158, 813.9, "Both Pass"), (142, 810.0, "Idler Blocked"), (126, 805.6, "Idler Blocked")):
    li = partner(ls, LP)
    ok = [Tf(ls) > 50, Tf(li) > 50]
    ax.plot([ls, li], [y, y], color="0.6", lw=0.6, zorder=2)
    for xx, k in zip((ls, li), ok):
        ax.plot(xx, y, "o", ms=3.8, mfc=S.SPDC if k else "white", mec=S.SPDC, mew=0.9, zorder=4)
    ax.text(831.5, y, lab, fontsize=6.2, ha="right", va="center", color=S.SPDC if all(ok) else "0.4")
ax.text(799, 158, "Example Pairs", fontsize=6.2, ha="left", va="center")
ax.text(799, 140, "Filled: Passes\nOpen: Blocked", fontsize=5.6, ha="left", va="center", color="0.35",
        linespacing=1.0)
ax.axhline(112, color="0.82", lw=0.5)
ax.set_xlim(798, 832); ax.set_ylim(0, 168); ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xlabel(r"Wavelength (nm)")
ax.set_ylabel(r"Transmission (\%)", y=0.33)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.62), fontsize=5.9, handlelength=1.4, borderaxespad=0.2,
          labelspacing=0.25, frameon=False)
S.panel_label(ax, "a", x=-0.15, y=1.02)

# (b) -------------------------------------------------------------------------------
lps = np.linspace(404.5, 409.0, 181)
jb = np.array([joint_band(p) for p in lps])
axb.axvspan(LP - LP_UNC, LP + LP_UNC, color=S.PUMP, alpha=0.14, lw=0)
axb.plot(lps, jb, color=S.SPDC, lw=1.2)
for lp, lab, xy in ((405.9, "Cold Laser: ", (406.0, 7.0)), (LP, "Warm Laser (Data): ", (407.3, 3.3)),
                    (408.0, "Label: ", (408.1, 0.55))):
    v = joint_band(lp)
    axb.plot(lp, v, "o", ms=3.6, mfc="white", mec=S.SPDC, mew=0.9, zorder=4)
    axb.text(*xy, f"{lab}{v:.1f} nm", fontsize=6, ha="left", va="bottom")
axb.set_xlim(404.5, 409.0); axb.set_ylim(0, 11); axb.set_yticks([0, 5, 10])
axb.set_xlabel(r"Pump Wavelength (nm)")
axb.set_ylabel(r"Pairs Passed (nm)")
S.panel_label(axb, "b", x=-0.15, y=1.13)
fig.subplots_adjust(left=0.15, right=0.97, top=0.97, bottom=0.1)
S.save(fig, "filter_acceptance")
np.savetxt("data/filter_acceptance.csv", np.column_stack([lps, jb]), delimiter=",", fmt="%.4f",
           header="pump_nm,band_both_pass_nm", comments="")
print([round(joint_band(p), 2) for p in (405.9, 407.0, 407.2, 408.0)])
