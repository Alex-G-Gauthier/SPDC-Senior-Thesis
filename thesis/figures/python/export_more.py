"""Export the full-window cross-correlation of every data set and the singles rate of every run.
Run:  python3 export_more.py <path-to-analysis/cache>   (fast; complements export_results_data.py)"""
import os, sys
import numpy as np
CACHE = sys.argv[1] if len(sys.argv) > 1 else "../../../Data_Type1_BBO/analysis/cache"
SETS = {"A_initial": ["A2_run10k", "A3_run30min"], "A_repeaked": ["A4_run30min_realigned"],
        "B_normal": ["B_trial1", "B_trial2", "B_trial3", "B_trial4"], "B_rotated": ["B_off1", "B_off2", "B_off3"],
        "B_removed": ["B_nocrystal"]}
EDGE = 2495.0


def ch1_delays(name):
    z = np.load(os.path.join(CACHE, name + ".npz")); p = z["pulses"]; k = int(z["n_files"])
    fid, ch, t, amp, wid, hi = p.T; big = hi == 1
    out = []
    for f in range(k):
        m = fid == f; t3 = t[m & big & (ch == 3)]
        trig = t3[np.argmin(np.abs(t3))] if t3.size else 0.0
        out.append(t[m & big & (ch == 1)] - trig)
    return out, k, t, ch, big


# full-window cross-correlation, 50 ns bins
bins = np.arange(-2475, 2475.1, 50.0)
cols, hdr = [0.5 * (bins[1:] + bins[:-1])], ["tau_ns"]
runs = []
for s, names in SETS.items():
    recs = []
    for n in names:
        r, k, t, ch, big = ch1_delays(n); recs += r
        r1 = sum(x.size for x in r) / (k * 4.98e-6)
        late = big & (ch == 3) & (t > 1000) & (t < 2490); r3 = late.sum() / (k * 1.49e-6)
        runs.append((s, n, k, r1, np.sqrt(sum(x.size for x in r)) / (k * 4.98e-6), r3, np.sqrt(max(late.sum(), 1)) / (k * 1.49e-6)))
    d = np.concatenate([x[np.abs(x) < EDGE] for x in recs]); lam = d.size / (2 * EDGE)
    h, _ = np.histogram(d, bins); w = np.diff(bins)
    cols += [h / (lam * w), np.sqrt(np.maximum(h, 1)) / (lam * w)]; hdr += [f"g2_{s}", f"err_{s}"]
np.savetxt("data/results_crosscorr_full.csv", np.column_stack(cols), delimiter=",", fmt="%.5f", header=",".join(hdr), comments="")
with open("data/results_singles_by_run.csv", "w") as f:
    f.write("set,run,records,R1_cps,R1_err,R3_cps,R3_err\n")
    for r in runs:
        f.write(f"{r[0]},{r[1]},{r[2]},{r[3]:.1f},{r[4]:.1f},{r[5]:.1f},{r[6]:.1f}\n")
print(open("data/results_singles_by_run.csv").read())
