import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from math import sqrt
from common import *
setup_rc()
R = {}
G = {g: load_group(g) for g in ("A_before", "A_realigned", "B_on", "B_off", "B_nocrystal", "B_Tsplit")}
EDGE = 2495.0

def dts(caps):
    return np.concatenate([c[2][np.abs(c[2]) < EDGE] for c in caps]) if caps else np.empty(0)

# ---- afterpulse probability from Ch1 pairs (all B data) ----
allB = G["B_on"] + G["B_off"] + G["B_nocrystal"]
seps = []; npulses = 0
for _, _, dt in allB:
    d = np.sort(dt[np.abs(dt) < EDGE]); npulses += d.size
    for i in range(d.size):
        s = d[i + 1:] - d[i]; seps.extend(s[s < 1000])
seps = np.array(seps); N = len(allB); lam = npulses / N / (2 * EDGE)
def exp_pairs(a, b):  # expected uncorrelated pairs with separation in [a,b)
    return N * lam**2 * ((2 * EDGE) * (b - a) - (b**2 - a**2) / 2)
for a, b in ((20, 100), (20, 1000)):
    obs = int(((seps >= a) & (seps < b)).sum()); e = exp_pairs(a, b)
    R[f"afterpulse_{a}_{b}ns"] = dict(observed_pairs=obs, expected_random=e, excess=obs - e,
        prob_per_pulse=(obs - e) / npulses, err=sqrt(obs) / npulses)
R["ch1_pulses_B"] = npulses; R["dead_time_ns_min_sep"] = float(seps.min())

# ---- drift-corrected singles regression: rate = a + b*t + c_off*[off] + c_nox*[nox] ----
rows = []
for g, i_off, i_nox in (("B_on", 0, 0), ("B_off", 1, 0), ("B_nocrystal", 0, 1)):
    caps = sorted(G[g], key=lambda c: c[0])
    for i in range(0, len(caps), 1250):
        blk = caps[i:i + 1250]
        if len(blk) < 400: continue
        k = sum(c[2].size for c in blk); T = len(blk) * 5e-6
        rows.append((np.mean([c[0] for c in blk]), k / T, sqrt(k) / T, i_off, i_nox))
rows = np.array(rows); t0 = rows[:, 0].min()
X = np.column_stack([np.ones(len(rows)), (rows[:, 0] - t0) / 3600, rows[:, 3], rows[:, 4]])
Wt = 1 / rows[:, 2] ** 2
A = X.T @ (X * Wt[:, None]); bvec = X.T @ (rows[:, 1] * Wt)
coef = np.linalg.solve(A, bvec); cov = np.linalg.inv(A)
res = rows[:, 1] - X @ coef; chi2 = float((res**2 * Wt).sum()); dof = len(rows) - 4
scale = max(1.0, chi2 / dof)
err = np.sqrt(np.diag(cov) * scale)
R["drift_regression"] = dict(rate_at_start=coef[0], drift_per_hour=coef[1], off_minus_on=coef[2], nocrystal_minus_on=coef[3],
                             err=err.tolist(), chi2_dof=chi2 / dof, blocks=len(rows))

# ---- cross-correlation: per configuration ----
def xstats(caps, w):
    d = dts(caps); N = len(caps); lam = d.size / (2 * EDGE)
    k = int((np.abs(d) <= w / 2).sum()); mu = lam * w
    return d, N, lam, k, mu
R["cross"] = {}
for g in ("A_before", "A_realigned", "B_on", "B_off", "B_nocrystal"):
    d, N, lam, k, mu = xstats(G[g], 3.0)
    # flatness: chi2 of 100 bins of 50 ns across window
    h, _ = np.histogram(d, np.arange(-EDGE, EDGE + 0.1, 49.9)); ex = h.mean()
    chi2 = float(((h - ex) ** 2 / ex).sum()); dof = h.size - 1
    from math import erf
    # 95% Feldman-Cousins-like simple upper limit: (k - mu) + 1.645*sqrt(k+mu) rough, floor at 0
    ul = max(0.0, (k - mu)) + 1.645 * sqrt(max(k, 1) + mu)
    R["cross"][g] = dict(triggers=N, ch1_in_window=int(d.size), random_per_3ns=mu, observed_3ns=k,
                         g2_0=k / mu if mu else None, g2_0_err=sqrt(max(k, 1)) / mu if mu else None,
                         flat_chi2=chi2, flat_dof=dof, true_coinc_UL95=ul, heralding_UL95=ul / N)
# on-off (B), per trigger, own random levels
def excess(caps, w):
    d, N, lam, k, mu = xstats(caps, w); return (k - mu) / N, sqrt(max(k, 1)) / N, k, mu, N
for w in (3.0, 10.0):
    a = excess(G["B_on"], w); b = excess(G["B_off"], w)
    x = a[0] - b[0]; e = sqrt(a[1]**2 + b[1]**2)
    R[f"on_minus_off_{w:g}ns"] = dict(excess_per_trigger=x, err=e, sigma=x / e, UL95_per_trigger=max(x, 0) + 1.645 * e)

# ---- T-split timing calibration ----
d = dts(G["B_Tsplit"]); m = np.abs(d - 2.1) < 2
from scipy.optimize import curve_fit
h, ed = np.histogram(d[m], np.arange(0.5, 3.75, 0.025)); cc = 0.5 * (ed[1:] + ed[:-1])
gfun = lambda x, A, mu, s: A * np.exp(-0.5 * ((x - mu) / s) ** 2)
p, cv = curve_fit(gfun, cc, h, p0=[h.max(), 2.1, 0.1])
R["Tsplit"] = dict(triggers=len(G["B_Tsplit"]), matched=int(m.sum()), mean_ns=float(np.mean(d[m])), std_ns=float(np.std(d[m])),
                   fit_mu=p[1], fit_sigma=abs(p[2]), fit_fwhm=2.3548 * abs(p[2]), fit_mu_err=float(np.sqrt(cv[1, 1])))

# ---- figure: cross-correlation on vs off vs no crystal, plus config A ----
fig, axs = plt.subplots(1, 2, figsize=(PAGE_W, 2.5), gridspec_kw={"width_ratios": [1.3, 1]})
for ax in axs: style(ax)
ax = axs[0]
for g, col, lab, ls in (("B_on", C["on"], "Crystal normal", "-"), ("B_off", C["off"], "Rotated 90° (control)", "--")):
    d = dts(G[g]); lam = d.size / (2 * EDGE)
    b = np.arange(-30, 30.01, 1.0); h, _ = np.histogram(d, b)
    ax.step(b[:-1] + 0.5, h / lam, where="mid", color=col, ls=ls, lw=1.4, label=lab)
ax.axhline(1, color=C["ink2"], lw=0.8, ls=":", label="Uncorrelated level"); ax.axhline(2, color=C["ink2"], lw=0.8, ls="-.", label="Classical bound")
ax.set_xlim(-30, 30); ax.set_ylim(0, 5.2)
ax.set_xlabel("Delay τ = t$_1$ − t$_3$ (ns)"); ax.set_ylabel("g$^{(2)}_{si}$(τ), 1 ns bins")
ax.set_title("(a) Configuration B", fontsize=8, loc="left")
ax.legend(frameon=False, ncol=2, loc="upper center")
ax = axs[1]
d = dts(G["B_Tsplit"]); b = np.arange(0.5, 3.75, 0.05); h, _ = np.histogram(d, b)
ax.bar(b[:-1] + 0.025, h, width=0.045, color=C["nox"], label="Same pulse on both channels")
xs = np.linspace(0.5, 3.7, 400); 
ax.set_xlabel("Delay τ (ns)"); ax.set_ylabel("Counts per 50 ps")
ax.set_title(f"(b) Timing test: RMS {1e3*np.std(d[m]):.0f} ps", fontsize=8, loc="left")
fig.tight_layout(); fig.savefig("figures/fig_crosscorr.pdf"); fig.savefig("figures/fig_crosscorr.png", dpi=200)

json.dump(R, open("results_cross.json", "w"), indent=1, default=float)
print(json.dumps(R, indent=1, default=float))
