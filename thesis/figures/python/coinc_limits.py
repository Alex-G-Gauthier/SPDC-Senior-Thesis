"""Coincidences in a 3 ns window centred on the measured channel delay tau0 = 2.13 ns.
g2(tau0) = observed / chance;  eta_95 = (Poisson 95% upper limit on observed - chance) / triggers.
Combined limit: B normal minus B rotated (Gaussian, one-sided 95%).
Input  data/results_coinc_window.csv  ->  output data/results_coinc_limits.csv
"""
import csv, numpy as np
from scipy.stats import chi2
rows = list(csv.DictReader(open("data/results_coinc_window.csv")))
up = lambda n: chi2.ppf(0.95, 2 * (n + 1)) / 2          # classical 95% Poisson upper limit
out = []
for r in rows:
    N, n, b = int(r["triggers"]), int(r["observed_at_2.13ns"]), float(r["chance"])
    g, eg = n / b, np.sqrt(max(n, 1)) / b
    eta = max(up(n) - b, 0) / N
    out.append((r["set"], N, n, b, g, eg, eta))
    print(f'{r["set"]:11s} N={N:6d} obs={n} chance={b:.2f} g2={g:.1f}+-{eg:.1f} eta95={eta:.1e}')
d = {o[0]: o for o in out}
e = lambda k: (d[k][2] - d[k][3]) / d[k][1]
s = lambda k: np.sqrt(max(d[k][2], 1)) / d[k][1]
x, sx = e("B_normal") - e("B_rotated"), np.hypot(s("B_normal"), s("B_rotated"))
print(f"excess per trigger {x:.2e} +- {sx:.2e}; eta95 < {x + 1.645 * sx:.2e}")
with open("data/results_coinc_limits.csv", "w") as f:
    f.write("set,triggers,observed,chance,g2,g2_err,eta95\n")
    for o in out:
        f.write("%s,%d,%d,%.3f,%.3f,%.3f,%.3e\n" % o)
    f.write(f"combined_normal_minus_rotated,,,,{x:.3e},{sx:.3e},{x + 1.645 * sx:.3e}\n")
