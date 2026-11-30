"""
extract_pulses.py - pull every pulse out of every saved waveform (all runs) into compact files.

For each run folder it writes analysis/cache/<name>.npz with, per detected pulse:
  file index, channel (1 or 3), edge time [ns] (interpolated at THR_HI), peak amplitude [V],
  width [ns] at half of that pulse's peak, and whether it also crossed THR_LO only (small pulse).
It also stores the trigger-aligned average waveform of each channel (for crosstalk/pulse shape),
per-file baseline noise, and the PC timestamp of each capture.
Usage:  python extract_pulses.py            (all runs)
        python extract_pulses.py --limit 50 (quick test)
"""
import argparse, glob, os, sys, time
import numpy as np
from multiprocessing import Pool

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # Data_Type1_BBO
RUNS = {
    "A1_test": "test_20261123_2255",
    "A2_run10k": "run10k_20261123_2300",
    "A3_run30min": "run30min_20261123_2315",
    "A4_run30min_realigned": "run30min_20261124_0018",
    "B_trial1": "aligned_20261125/trial1", "B_trial2": "aligned_20261125/trial2",
    "B_trial3": "aligned_20261125/trial3", "B_trial4": "aligned_20261125/trial4",
    "B_rot_check": "aligned_20261125/rotated90",
    "B_off1": "aligned_20261125/off_rotated90", "B_off2": "aligned_20261125/off2", "B_off3": "aligned_20261125/off3",
    "B_Tsplit": "aligned_20261125/test_Tsplit", "B_nocrystal": "aligned_20261125/test_nocrystal",
}
THR_HI, THR_LO = 1.0, 0.3

def volts(c, p):
    return (c.astype(np.float32) - p[9]) * p[7] + p[8]

def pulses(v, p, ch):
    dt_ns = p[4] * 1e9; t0_ns = (0 - p[6]) * p[4] * 1e9 + p[5] * 1e9
    out = []
    for thr, flag in ((THR_LO, 0),):
        above = v >= thr
        idx = np.flatnonzero(~above[:-1] & above[1:]) + 1
        for i in idx:
            seg = v[i:i + 80]                    # 20 ns after the crossing
            if seg.size == 0:
                continue
            k = int(np.argmax(seg)); amp = float(seg[k])
            hi = amp >= THR_HI
            # edge time at THR_HI if reached, else at THR_LO
            lev = THR_HI if hi else THR_LO
            j0 = i
            while j0 < v.size - 1 and v[j0] < lev:
                j0 += 1
            a, b = v[j0 - 1], v[j0]
            frac = (lev - a) / (b - a) if b > a else 0.0
            t_ns = t0_ns + (j0 - 1 + frac) * dt_ns
            half = amp / 2
            w = np.flatnonzero(v[max(i - 20, 0):i + 120] >= half)
            width = (w[-1] - w[0] + 1) * dt_ns if w.size else 0.0
            out.append((ch, t_ns, amp, width, 1 if hi else 0))
    return out

def work(args):
    k, f = args
    try:
        d = np.load(f)
    except Exception:
        return k, [], None, None, None, None
    p1, p3 = d["pre1"], d["pre3"]
    v1, v3 = volts(d["ch1"], p1), volts(d["ch3"], p3)
    res = pulses(v1, p1, 1) + pulses(v3, p3, 3)
    noise = (float(np.std(v1[:2000])), float(np.std(v3[:2000])))
    return k, res, v1, v3, noise, float(d["pc_time"]) if "pc_time" in d.files else np.nan

def run(name, folder, limit, pool):
    fs = sorted(glob.glob(os.path.join(BASE, folder, "waveforms", "*", "*.npz")))
    if limit:
        fs = fs[:limit]
    rows, s1, s3, n_avg, noise, pct = [], None, None, 0, [], []
    t = time.time()
    for k, res, v1, v3, nz, pc in pool.imap(work, list(enumerate(fs)), chunksize=32):
        for r in res:
            rows.append((k,) + r)
        if v1 is not None:
            s1 = v1.astype(np.float64) if s1 is None else s1 + v1
            s3 = v3.astype(np.float64) if s3 is None else s3 + v3
            n_avg += 1; noise.append(nz); pct.append(pc)
    arr = np.array(rows, dtype=np.float64) if rows else np.zeros((0, 6))
    os.makedirs(os.path.join(BASE, "analysis", "cache"), exist_ok=True)
    np.savez_compressed(os.path.join(BASE, "analysis", "cache", name + ".npz"),
                        pulses=arr, avg1=s1 / max(n_avg, 1), avg3=s3 / max(n_avg, 1),
                        n_files=n_avg, noise=np.array(noise), pc_time=np.array(pct))
    print(f"{name}: {n_avg} files, {len(rows)} pulses, {time.time() - t:.0f} s", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    with Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
        for name, folder in RUNS.items():
            if a.only and a.only != name:
                continue
            run(name, folder, a.limit, pool)
    print("ALL DONE", flush=True)
