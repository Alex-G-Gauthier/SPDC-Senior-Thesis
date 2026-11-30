#!/usr/bin/env python3
"""
analyze_g2.py - signal-idler cross-correlation g2_si(tau) from spdc_capture.py runs.

Each trigger is a Ch3 (idler) detection at t=0; events.csv lists every Ch1 (signal)
detection in the +/-2.5 us record as dt = t(Ch1) - t(Ch3).  For uncorrelated light the
dt distribution is flat; its level per bin defines g2 = 1.  So

    g2_si(tau) = N(tau) / N_acc,   N_acc = mean counts per bin far (> FAR_NS) from the peak

Classical bound (Cauchy-Schwarz, with thermal-like marginals g2_ss, g2_ii <= 2):
    g2_si(0) <= 2   ->  g2_si(0) > 2 (by several sigma) = non-classical correlation.
Sub/super-Poissonian statistics need an autocorrelation (HBT) measurement, not this.

Usage:  python analyze_g2.py trial1 trial2 trial3 trial4  [--bin 0.25] [--win 3]
Outputs: g2_results.txt and g2_si.png in the current folder.
"""
import argparse, csv, os, sys
from math import exp, factorial, sqrt
import numpy as np

def poisson_tail(n, mu):
    """P(X >= n) for X ~ Poisson(mu), safe for large n."""
    from math import exp, lgamma, log
    if n <= 0:
        return 1.0
    if mu <= 0:
        return 0.0
    if n > mu + 40 * (mu ** 0.5) + 40:
        return 0.0
    return max(0.0, 1.0 - sum(exp(-mu + i * log(mu) - lgamma(i + 1)) for i in range(n)))


FAR_NS, SEARCH_NS, HALF_WINDOW_NS = 100.0, 100.0, 2500.0

def load(folder):
    rows = list(csv.reader(open(os.path.join(folder, "events.csv"))))[1:]
    dt, ok = [], 0
    for r in rows:
        if r[3] == "0":
            continue
        ok += 1
        if r[5]:
            dt += [float(x) for x in r[5].split()]
    return np.array(dt), ok

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folders", nargs="+")
    ap.add_argument("--bin", type=float, default=0.25, help="bin width [ns]")
    ap.add_argument("--win", type=float, default=3.0, help="coincidence window width [ns]")
    ap.add_argument("--out", default=".")
    a = ap.parse_args()

    lines, all_dt, n_trig = [], [], 0
    for f in a.folders:
        dt, n = load(f)
        all_dt.append(dt); n_trig += n
        lines.append(f"{f}: {n} triggers, {dt.size} Ch1 detections "
                     f"(Ch1 ~ {dt.size / max(n, 1) / (2 * HALF_WINDOW_NS * 1e-9):.0f} counts/s)")
    dt = np.concatenate(all_dt) if all_dt else np.empty(0)
    edge = HALF_WINDOW_NS - 5
    dt = dt[np.abs(dt) < edge]

    # locate peak: best sliding window within +/-SEARCH_NS of zero
    near = np.sort(dt[np.abs(dt) <= SEARCH_NS])
    lam = dt.size / (2 * edge)                       # random counts per ns of delay
    if near.size:
        j = np.searchsorted(near, near + a.win); c = j - np.arange(near.size); k = int(c.argmax())
        peak_t, n_peak = float(np.median(near[k:j[k]])), int(c[k])
    else:
        peak_t, n_peak = 0.0, 0
    mu = lam * a.win
    p_loc = poisson_tail(n_peak, mu)
    p_glob = min(1.0, p_loc * 2 * SEARCH_NS / a.win)
    significant = p_glob < 1e-3 and n_peak >= 5
    centre = peak_t if significant else 0.0

    # g2(tau) histogram, normalised by the flat far-from-peak level
    edges = np.arange(-edge, edge + a.bin / 2, a.bin)
    h, _ = np.histogram(dt, edges); cen = 0.5 * (edges[:-1] + edges[1:])
    far = np.abs(cen - centre) > FAR_NS
    n_acc = h[far].mean() if far.any() else np.nan
    g2 = h / n_acc
    # g2 in the coincidence window around the peak (or around 0)
    inwin = np.abs(dt - centre) <= a.win / 2
    N_c = int(inwin.sum()); N_acc_w = lam * a.win
    g2_w = N_c / N_acc_w if N_acc_w > 0 else np.nan
    g2_w_err = sqrt(max(N_c, 1)) / N_acc_w if N_acc_w > 0 else np.nan
    sig_classical = (g2_w - 2) / g2_w_err if g2_w_err > 0 else 0

    lines += ["", f"TOTAL: {n_trig} triggers, {dt.size} Ch1 detections in window",
              f"Random (accidental) level: {lam:.4f} counts per ns of delay  ->  {N_acc_w:.3f} per {a.win:g} ns window",
              f"Best {a.win:g} ns cluster within +/-{SEARCH_NS:g} ns: {n_peak} counts at dt = {peak_t:+.2f} ns "
              f"(chance of a cluster this large anywhere nearby ~{p_glob:.2g})"]
    if significant:
        tp = N_c - N_acc_w
        lines += ["RESULT: SIGNIFICANT coincidence peak.",
                  f"  Peak centre (cable/fiber delay offset): {centre:+.2f} ns",
                  f"  True coincidences in window: {tp:.1f}   accidentals: {N_acc_w:.2f}",
                  f"  Heralding ratio (true coincidences per idler trigger): {tp / n_trig:.2e}",
                  f"  CAR (coincidence-to-accidental ratio): {tp / N_acc_w:.1f}",
                  f"  g2_si(0) over the {a.win:g} ns window: {g2_w:.1f} +/- {g2_w_err:.1f}",
                  f"  Peak-bin g2_si: {g2[np.argmin(np.abs(cen - centre))]:.1f}"]
        try:
            from scipy.optimize import curve_fit
            m = np.abs(cen - centre) < 10
            gfun = lambda x, A, mu0, s, B: A * np.exp(-0.5 * ((x - mu0) / s) ** 2) + B
            p, cov = curve_fit(gfun, cen[m], h[m], p0=[h[m].max(), centre, 0.4, n_acc],
                               sigma=np.sqrt(np.maximum(h[m], 1)), maxfev=20000)
            e = np.sqrt(np.diag(cov))
            lines.append(f"  Gaussian fit: centre {p[1]:+.3f} +/- {e[1]:.3f} ns, sigma {abs(p[2]):.3f} ns, "
                         f"FWHM {2.3548 * abs(p[2]):.3f} ns (detector timing jitter)")
            fit = p
        except Exception as ex:
            lines.append(f"  (Gaussian fit skipped: {ex})"); fit = None
        if g2_w - 2 > 3 * g2_w_err:
            lines.append(f"  g2_si(0) exceeds the classical bound of 2 by {sig_classical:.1f} sigma: "
                         "NON-CLASSICAL signal-idler correlations (Cauchy-Schwarz violation).")
        elif g2_w > 2:
            lines.append("  g2_si(0) is above 2 but not yet by 3 sigma: more data needed to claim non-classicality.")
        else:
            lines.append("  g2_si(0) does not exceed the classical bound of 2.")
    else:
        fit = None
        ul = (N_c + 2 * sqrt(max(N_c, 1))) / N_acc_w if N_acc_w > 0 else np.nan
        lines += ["RESULT: NO significant coincidence peak - counts near zero are consistent with random arrivals.",
                  f"  g2_si around 0 (+/-{a.win / 2:g} ns): {g2_w:.2f} +/- {g2_w_err:.2f}  (about 1 = uncorrelated; "
                  f"rough upper value ~{ul:.1f})"]
    lines += ["", "Interpretation guide:",
              "  g2_si(0) = 1        uncorrelated (random, Poissonian coincidences)",
              "  1 < g2_si(0) <= 2   classically allowed correlation",
              "  g2_si(0) > 2        non-classical (photon pairs); SPDC typically gives >> 2",
              "  Sub-/super-Poissonian (antibunching/bunching) needs an autocorrelation (HBT) measurement."]
    txt = "\n".join(lines); print(txt)
    open(os.path.join(a.out, "g2_results.txt"), "w").write(txt + "\n")

    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
        b50 = np.arange(-edge, edge + 25, 50); h50, _ = np.histogram(dt, b50)
        ax[0].bar(b50[:-1] + 25, h50 / (lam * 50), width=50, color="#4a7ab5", edgecolor="white", lw=0.3)
        ax[0].axhline(1, color="r", ls="--", label="g2 = 1 (uncorrelated)")
        ax[0].axvline(0, color="k", lw=0.8)
        ax[0].set(xlim=(-edge, edge), xlabel="Delay τ = t(Ch1) − t(Ch3)  [ns]",
                  ylabel="g2_si(τ)  (50 ns bins)", title=f"Whole window, {n_trig:,} idler triggers")
        ax[0].legend(fontsize=8)
        zc = centre; m = np.abs(cen - zc) < 25
        ax[1].bar(cen[m], g2[m], width=a.bin, color="#4a7ab5")
        ax[1].axhline(1, color="r", ls="--", label="g2 = 1 (uncorrelated)")
        ax[1].axhline(2, color="orange", ls=":", label="classical bound g2 = 2")
        if fit is not None:
            xf = np.linspace(zc - 25, zc + 25, 600)
            ax[1].plot(xf, (fit[0] * np.exp(-0.5 * ((xf - fit[1]) / fit[2]) ** 2) + fit[3]) / n_acc,
                       "k-", lw=1, label=f"Gaussian fit, FWHM {2.3548 * abs(fit[2]):.2f} ns")
        ax[1].set(xlim=(zc - 25, zc + 25), xlabel="Delay τ  [ns]", ylabel=f"g2_si(τ)  ({a.bin:g} ns bins)",
                  title=("Coincidence peak" if significant else "No significant peak") + " (zoom ±25 ns)")
        ax[1].legend(fontsize=8)
        fig.tight_layout(); fig.savefig(os.path.join(a.out, "g2_si.png"), dpi=150)
        print("Saved", os.path.join(a.out, "g2_si.png"))
    except ImportError:
        pass

if __name__ == "__main__":
    main()
