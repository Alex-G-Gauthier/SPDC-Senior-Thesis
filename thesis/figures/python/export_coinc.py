"""Export raw coincidence counts (not normalized) for the coincidence-histogram figure.
data/results_coinc_hist.csv : 1 ns bins over +/-50 ns, counts and chance level per bin, B normal and B rotated
data/results_coinc_window.csv : observed and chance coincidences in +/-1.5 ns for every data set
Run:  python3 export_coinc.py <path-to-analysis/cache>
"""
import sys, numpy as np
sys.argv = sys.argv[:2]
import importlib.util
spec = importlib.util.spec_from_file_location("E", "export_results_data.py")
src = open("export_results_data.py").read().split("D = {g: load(v)")[0]
ns = {}
exec(compile(src, "export_results_data.py", "exec"), ns)
D = {g: ns["load"](v) for g, v in ns["GROUPS"].items() if g != "B_split"}
EDGE = ns["EDGE"]
bins = np.arange(-50.0, 50.01, 1.0)
cols, hdr = [0.5 * (bins[1:] + bins[:-1])], ["tau_ns"]
rows = []
for g, (recs, *_ ) in D.items():
    d = np.concatenate([r[np.abs(r) < EDGE] for r in recs]); lam = d.size / (2 * EDGE)
    k = int((np.abs(d) <= 1.5).sum()); mu = lam * 3.0
    k2 = int((np.abs(d - 2.13) <= 1.5).sum())
    rows.append((g, len(recs), k, mu, k2))
    if g in ("B_normal", "B_rotated"):
        h, _ = np.histogram(d, bins)
        cols += [h, np.full(h.size, lam * 1.0)]; hdr += [f"counts_{g}", f"chance_{g}"]
np.savetxt("data/results_coinc_hist.csv", np.column_stack(cols), delimiter=",", fmt="%.4f", header=",".join(hdr), comments="")
with open("data/results_coinc_window.csv", "w") as f:
    f.write("set,triggers,observed_at_0,chance,observed_at_2.13ns\n")
    for g, n, k, mu, k2 in rows:
        f.write(f"{g},{n},{k},{mu:.3f},{k2}\n")
print(rows)
