import csv, os, json
import numpy as np
BASE = os.path.dirname(os.path.abspath(__file__)) + "/.."
RUNS = {
    "A1_test": "test_20261123_2255", "A2_run10k": "run10k_20261123_2300",
    "A3_run30min": "run30min_20261123_2315", "A4_run30min_realigned": "run30min_20261124_0018",
    "B_trial1": "aligned_20261125/trial1", "B_trial2": "aligned_20261125/trial2",
    "B_trial3": "aligned_20261125/trial3", "B_trial4": "aligned_20261125/trial4",
    "B_rot_check": "aligned_20261125/rotated90", "B_off1": "aligned_20261125/off_rotated90",
    "B_off2": "aligned_20261125/off2", "B_off3": "aligned_20261125/off3",
    "B_Tsplit": "aligned_20261125/test_Tsplit", "B_nocrystal": "aligned_20261125/test_nocrystal"}
GROUPS = {
    "A_before":   ["A2_run10k", "A3_run30min"],
    "A_realigned":["A4_run30min_realigned"],
    "B_on":       ["B_trial1", "B_trial2", "B_trial3", "B_trial4"],
    "B_off":      ["B_off1", "B_off2", "B_off3"],
    "B_nocrystal":["B_nocrystal"],
    "B_Tsplit":   ["B_Tsplit"]}
W_NS = 5000.0
C = {"on": "#257de0", "off": "#f47230", "nox": "#00b894", "ink": "#191919", "ink2": "#666666", "grid": "#dddddd"}

def load_run(name):
    rows = [r for r in list(csv.reader(open(os.path.join(BASE, RUNS[name], "events.csv"))))[1:] if len(r) > 5]
    caps = []
    for r in rows:
        if r[3] == "0":
            continue
        dt = np.array([float(x) for x in r[5].split()]) if r[5] else np.empty(0)
        caps.append((float(r[1]), int(r[3]), dt))
    return caps

def load_group(g):
    out = []
    for n in GROUPS[g]:
        out += load_run(n)
    return out

def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(C["ink2"]); ax.spines["bottom"].set_color(C["ink2"])
    ax.tick_params(colors=C["ink2"], labelcolor=C["ink"])
    ax.grid(True, color=C["grid"], lw=0.5); ax.set_axisbelow(True)

def setup_rc():
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "dejavuserif",
                         "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 6.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.linewidth": 0.6, "lines.linewidth": 1.2, "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
COL_W, PAGE_W = 3.4, 7.0
