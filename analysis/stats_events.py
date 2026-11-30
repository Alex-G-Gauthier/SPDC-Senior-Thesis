import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from math import sqrt, exp, lgamma, log
from common import *
setup_rc()
R = {}
groups = {g: load_group(g) for g in GROUPS}

# ---- 1. counts-per-window statistics of Ch1 (Fano factor, Poisson test) ----
R["counts"] = {}
for g in ("A_before", "A_realigned", "B_on", "B_off", "B_nocrystal"):
    n = np.array([c[2].size for c in groups[g]])
    m, v = n.mean(), n.var(ddof=1); N = n.size
    F = v / m; eF = sqrt(2 / (N - 1)) * F + 0  # approx std error for Poisson-like
    obs = np.bincount(n, minlength=4)[:4]
    exp_ = np.array([N * exp(-m + k * log(m) - lgamma(k + 1)) for k in range(4)])
    R["counts"][g] = dict(N=int(N), mean=m, var=v, fano=F, fano_err=sqrt((F**2) * 2 / N + F / N / m) if m > 0 else None,
                          obs=obs.tolist(), poisson=exp_.round(2).tolist())

# ---- 2. Ch1 autocorrelation g2_11(tau) from pulse pairs inside one 5 us record ----
def g2_auto(caps, edges):
    seps = []
    for _, _, dt in caps:
        d = dt[np.abs(dt) < 2495]
        if d.size > 1:
            d = np.sort(d)
            for i in range(d.size):
                seps.extend(d[i + 1:] - d[i])
    seps = np.array(seps)
    n = np.array([c[2][np.abs(c[2]) < 2495].size for c in caps]); N = len(caps); Tw = 4990.0
    lam = n.mean() / Tw                                      # pulses per ns
    h, _ = np.histogram(seps, edges)
    cen = 0.5 * (edges[1:] + edges[:-1]); w = np.diff(edges)
    expct = N * lam**2 * (Tw - cen) * w                       # uniform Poisson pairs at separation tau
    return cen, h, expct, seps

edges = np.concatenate([np.arange(0, 100, 10), np.arange(100, 1000, 100), np.arange(1000, 4991, 500)])
R["g2_11"] = {}
auto = {}
for g in ("B_on", "B_off", "A_before"):
    cen, h, e, seps = g2_auto(groups[g], edges)
    auto[g] = (cen, h, e)
    early = seps < 50; mid = (seps >= 50) & (seps < 1000)
    R["g2_11"][g] = dict(pairs=int(seps.size), min_sep_ns=float(seps.min()) if seps.size else None,
                         n_below_30ns=int((seps < 30).sum()),
                         g2_30_1000=float(h[(cen > 30) & (cen < 1000)].sum() / e[(cen > 30) & (cen < 1000)].sum()),
                         g2_1000_5000=float(h[cen > 1000].sum() / e[cen > 1000].sum()),
                         err_30_1000=float(sqrt(h[(cen > 30) & (cen < 1000)].sum()) / e[(cen > 30) & (cen < 1000)].sum()),
                         err_1000_5000=float(sqrt(h[cen > 1000].sum()) / e[cen > 1000].sum()))
# combined B (on+off+nocrystal) for best statistics
allB = groups["B_on"] + groups["B_off"] + groups["B_nocrystal"]
cen, h, e, seps = g2_auto(allB, edges); auto["B_all"] = (cen, h, e)
fine = np.arange(0, 200.1, 5); cf, hf, ef, _ = g2_auto(allB, fine)
R["g2_11"]["B_all"] = dict(pairs=int(seps.size), min_sep_ns=float(seps.min()),
    first_bins=[(float(a), int(b), float(c)) for a, b, c in zip(cf[:12], hf[:12], ef[:12])])

# ---- 3. stability: Ch1 rate vs time ----
R["stability"] = {}
fig, ax = plt.subplots(figsize=(PAGE_W, 2.3))
style(ax)
for g, col, lab, mk in (("B_on", C["on"], "Crystal normal (SPDC allowed)", "o"), ("B_off", C["off"], "Crystal rotated 90° (SPDC off)", "s"),
                        ("B_nocrystal", C["nox"], "Crystal removed", "^")):
    caps = groups[g]; t = np.array([c[0] for c in caps]); n = np.array([c[2].size for c in caps])
    order = np.argsort(t); t, n = t[order], n[order]
    blk = 2500
    for i in range(0, len(t) - blk // 2, blk):
        tt = t[i:i + blk]; nn = n[i:i + blk]
        r = nn.sum() / (nn.size * W_NS * 1e-9) / 1e3; er = sqrt(nn.sum()) / (nn.size * W_NS * 1e-9) / 1e3
        x = (tt.mean() - 1795671600) / 60  # minutes since 21:40 local Nov 25
        ax.errorbar(x, r, yerr=er, fmt=mk, ms=4, color=col, ecolor=col, elinewidth=0.8, capsize=0, label=lab if i == 0 else None)
    R["stability"][g] = dict(rate_kcps=float(n.sum() / (n.size * W_NS * 1e-9) / 1e3))
ax.set_xlabel("Time since start of first trial (min), 25-26 Nov"); ax.set_ylabel("Ch1 singles (kcps)")
ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(); fig.savefig("figures/fig_ch1_stability.pdf"); fig.savefig("figures/fig_ch1_stability.png", dpi=200)
# linear drift fit over all B data
caps = sorted(groups["B_on"] + groups["B_off"], key=lambda c: c[0])
t = np.array([c[0] for c in caps]); n = np.array([c[2].size for c in caps])
bt = []; br = []
for i in range(0, len(t), 2500):
    bt.append(t[i:i+2500].mean()); br.append(n[i:i+2500].sum() / (len(n[i:i+2500]) * W_NS * 1e-9))
p = np.polyfit((np.array(bt) - bt[0]) / 3600, br, 1)
R["stability"]["drift_cps_per_hour"] = float(p[0]); R["stability"]["span_hours"] = float((bt[-1] - bt[0]) / 3600)

# ---- 4. Ch1 autocorrelation figure ----
fig, ax = plt.subplots(figsize=(COL_W, 2.5)); style(ax)
cen, h, e = auto["B_all"]
g = h / e; eg = np.sqrt(np.maximum(h, 1)) / e
ax.errorbar(cen, g, yerr=eg, fmt="o", ms=4, color=C["on"], ecolor=C["on"], elinewidth=0.8, label="Ch1 pairs, configuration B")
ax.axhline(1, color=C["ink2"], ls="--", lw=0.8, label="Uncorrelated (Poisson) level")
ax.axvspan(0, 23, color="#e4e4e4", label="Detector dead time")
ax.set_xscale("symlog", linthresh=100); ax.set_xlim(0, 5000); ax.set_ylim(0, max(2.0, np.nanmax(g + eg) * 1.1))
ax.set_xlabel("Separation τ between two Ch1 detections (ns)"); ax.set_ylabel("g$^{(2)}_{11}$(τ)")
ax.legend(frameon=False, loc="upper right")
fig.tight_layout(); fig.savefig("figures/fig_ch1_autocorrelation.pdf"); fig.savefig("figures/fig_ch1_autocorrelation.png", dpi=200)

json.dump(R, open("results_events.json", "w"), indent=1, default=float)
print(json.dumps(R, indent=1, default=float)[:4000])
