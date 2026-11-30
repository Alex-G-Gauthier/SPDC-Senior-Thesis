"""Export the data behind every Results figure into small CSV files (figures/python/data/).

Reads the pulse cache written by Senior_Thesis/Data_Type1_BBO/analysis/extract_pulses.py
(one .npz per run: columns file, channel, edge time [ns, trigger = 0], amplitude [V], width [ns], >1 V flag).
Run once:  python3 export_results_data.py <path-to-analysis/cache>
"""
import os, sys
import numpy as np

CACHE = sys.argv[1] if len(sys.argv) > 1 else "../../../Data_Type1_BBO/analysis/cache"
OUT = "data"
GROUPS = {
    "A_initial": ["A2_run10k", "A3_run30min"],
    "A_repeaked": ["A4_run30min_realigned"],
    "B_normal": ["B_trial1", "B_trial2", "B_trial3", "B_trial4"],
    "B_rotated": ["B_off1", "B_off2", "B_off3"],
    "B_removed": ["B_nocrystal"],
    "B_split": ["B_Tsplit"],
}
EDGE = 2495.0          # usable half-window (ns)


def load(names):
    """Return per-record lists of Ch1 times relative to the Ch3 trigger edge, PC times, and mean waveforms."""
    recs, pct, a1, a3, nf = [], [], 0, 0, 0
    for n in names:
        z = np.load(os.path.join(CACHE, n + ".npz"))
        p = z["pulses"]; k = int(z["n_files"]); pc = z["pc_time"][:k]
        fid, ch, t, amp, wid, hi = p.T
        big = hi == 1
        for f in range(k):
            m = fid == f
            t3 = t[m & big & (ch == 3)]
            trig = t3[np.argmin(np.abs(t3))] if t3.size else 0.0
            recs.append(t[m & big & (ch == 1)] - trig)
        pct.append(pc); a1 = a1 + z["avg1"] * k; a3 = a3 + z["avg3"] * k; nf += k
    return recs, np.concatenate(pct), a1 / nf, a3 / nf


D = {g: load(v) for g, v in GROUPS.items()}
os.makedirs(OUT, exist_ok=True)

# --- cross-correlation, configuration B, 3 ns bins --------------------------------
bins = np.arange(-31.5, 31.51, 3.0)      # 3 ns bins, the same width as the coincidence window
cols = [0.5 * (bins[1:] + bins[:-1])]
hdr = ["tau_ns"]
for g in ("B_normal", "B_rotated"):
    recs = D[g][0]
    d = np.concatenate([r[np.abs(r) < EDGE] for r in recs]); lam = d.size / (2 * EDGE)   # Ch1 per ns per trigger x N
    h, _ = np.histogram(d, bins)
    w = np.diff(bins)
    cols += [h / (lam * w), np.sqrt(np.maximum(h, 1)) / (lam * w)]; hdr += [f"g2_{g}", f"err_{g}"]
np.savetxt(f"{OUT}/results_crosscorr.csv", np.column_stack(cols), delimiter=",", fmt="%.5f", header=",".join(hdr), comments="")

# --- coincidence summary in +-1.5 ns --------------------------------------------------
for g in ("A_initial", "A_repeaked", "B_normal", "B_rotated", "B_removed"):
    recs = D[g][0]; d = np.concatenate([r[np.abs(r) < EDGE] for r in recs]); lam = d.size / (2 * EDGE)
    k = int((np.abs(d) <= 1.5).sum()); mu = lam * 3.0
    print(f"{g:11s} triggers {len(recs):7d}  observed {k:3d}  accidental {mu:6.2f}  g2(0) {k/mu if mu else 0:4.2f}")

# --- Ch1 autocorrelation (all configuration-B data) -----------------------------------
recs = D["B_normal"][0] + D["B_rotated"][0] + D["B_removed"][0]
seps = []
for r in recs:
    x = np.sort(r[np.abs(r) < EDGE])
    for i in range(x.size):
        seps.extend(x[i + 1:] - x[i])
seps = np.array(seps); seps = seps[seps > 1.0]   # drop double-located edges of one pulse
N = len(recs); Tw = 4990.0
lam = np.mean([r[np.abs(r) < EDGE].size for r in recs]) / Tw
edges = np.concatenate([np.arange(0, 100, 10), np.arange(100, 1000, 100), np.arange(1000, 4991, 500)])
h, _ = np.histogram(seps, edges); cen = 0.5 * (edges[1:] + edges[:-1]); w = np.diff(edges)
e = N * lam ** 2 * (Tw - cen) * w
np.savetxt(f"{OUT}/results_autocorr.csv", np.column_stack([edges[:-1], edges[1:], h, e, h / e, np.sqrt(np.maximum(h, 1)) / e]),
           delimiter=",", fmt="%.5f", header="bin_lo_ns,bin_hi_ns,pairs,expected,g2_11,err", comments="")
print(f"autocorr: {seps.size} pairs, min separation {seps.min():.1f} ns, g2(1-5us) = {h[cen>1000].sum()/e[cen>1000].sum():.3f}")

# --- singles stability, blocks of 2500 records -----------------------------------------
rows = []
t0 = min(D[g][1].min() for g in ("B_normal", "B_rotated", "B_removed"))
for code, g in enumerate(("B_normal", "B_rotated", "B_removed")):
    recs, pc = D[g][0], D[g][1]
    n = np.array([r.size for r in recs]); o = np.argsort(pc); pc, n = pc[o], n[o]
    for i in range(0, len(n) - 1250, 2500):
        nn = n[i:i + 2500]; T = nn.size * 5e-6
        rows.append((code, (pc[i:i + 2500].mean() - t0) / 60, nn.sum() / T / 1e3, np.sqrt(nn.sum()) / T / 1e3))
np.savetxt(f"{OUT}/results_stability.csv", np.array(rows), delimiter=",", fmt=["%d", "%.2f", "%.4f", "%.4f"],
           header="condition(0=normal;1=rotated;2=removed),minutes,ch1_kcps,err_kcps", comments="")

# --- trigger-averaged waveforms (configuration B, normal) -------------------------------
_, _, a1, a3 = D["B_normal"]
t = np.arange(a3.size) * 0.25 - 2500
a1 = a1 - np.median(a1[:4000]); a3 = a3 - np.median(a3[:4000])
m = (t > -20) & (t < 60)
np.savetxt(f"{OUT}/results_waveforms.csv", np.column_stack([t[m], a3[m], a1[m]]), delimiter=",", fmt="%.5f",
           header="t_ns,ch3_V,ch1_V", comments="")
print("exported to", OUT)
