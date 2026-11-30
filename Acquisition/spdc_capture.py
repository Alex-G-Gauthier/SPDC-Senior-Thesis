#!/usr/bin/env python3
"""
spdc_capture.py - Triggered dual-channel capture from a Keysight/Agilent DSO6104A
for SPDC coincidence work (Type-I BBO, 408 nm CW pump, 2x SPCM-AQRH-14-FC).

  Ch1 = signal SPCM  (~100-200 kcps)
  Ch3 = idler SPCM   (~100-300 Hz) -> trigger: edge, rising, 1.0 V, sweep NORMAL

For each trigger it:
  1. arms the scope with :DIGitize (blocks until Ch3 fires),
  2. pulls Ch1 and Ch3 as 8-bit raw records (4 GSa/s -> 0.25 ns/sample),
  3. saves the waveforms (one file per trigger, 1000 files per subfolder),
  4. finds every rising edge on both channels (linear-interpolated at the
     threshold) and appends Ch1 - Ch3 time differences to events.csv.

At the end (or with --analyze-only) it builds the Delta-t histogram from
events.csv. The coincidence peak shows up as a sharp spike on a flat
accidental background.

Quick start (on the PC cabled to the scope):
    pip install pyvisa numpy matplotlib        # plus Keysight IO Libraries Suite (or NI-VISA)
    python spdc_capture.py --list
    python spdc_capture.py --resource "USB0::0x0957::...::INSTR" --points 20000 --captures 100000 --out D:/spdc/run1
Test without the scope:
    python spdc_capture.py --simulate --points 20000 --captures 2000 --out ./sim_run
"""

import argparse
import csv
import os
import queue
import sys
import threading
import time

import numpy as np

TARGET_SRATE = 4.0e9          # 4 GSa/s: needs only ONE channel on per pair (1/2 and 3/4)
VALID_POINTS = [2000, 5000, 10000, 20000, 50000, 100000, 200000,
                500000, 1000000, 2000000]
PEAK_SEARCH_NS = 100.0     # a real coincidence peak must lie within this of zero
PRE_FIELDS = ["format", "type", "points", "count", "xinc", "xorig", "xref",
              "yinc", "yorig", "yref"]


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def parse_preamble(text):
    vals = [float(v) for v in text.strip().split(",")[:10]]
    return dict(zip(PRE_FIELDS, vals))


def pre_to_array(p):
    return np.array([p[k] for k in PRE_FIELDS], dtype=np.float64)


def rising_edges(codes, pre, threshold_v):
    """Rising-edge times (s) at threshold_v, interpolated between samples."""
    thr_code = (threshold_v - pre["yorig"]) / pre["yinc"] + pre["yref"]
    c = codes.astype(np.float32)
    above = c >= thr_code
    idx = np.flatnonzero(~above[:-1] & above[1:]) + 1
    if idx.size == 0:
        return np.empty(0)
    lo, hi = c[idx - 1], c[idx]
    frac = (thr_code - lo) / np.where(hi > lo, hi - lo, 1.0)
    return ((idx - 1 + frac) - pre["xref"]) * pre["xinc"] + pre["xorig"]


def to_volts(codes, pre):
    return (codes.astype(np.float32) - pre["yref"]) * pre["yinc"] + pre["yorig"]


def to_time(n, pre):
    return (np.arange(n) - pre["xref"]) * pre["xinc"] + pre["xorig"]


def get_rm(backend=""):
    """Keysight/NI VISA if installed, otherwise the pure-Python pyvisa-py backend."""
    import pyvisa
    if backend:
        return pyvisa.ResourceManager(backend)
    try:
        return pyvisa.ResourceManager()
    except (OSError, ValueError):
        return pyvisa.ResourceManager("@py")


def find_usb_scope(rm):
    """First Keysight/Agilent (vendor 0x0957) USB instrument, or None."""
    for r in rm.list_resources():
        if r.upper().startswith("USB") and "0X0957" in r.upper():
            return r
    return None


def normalize_resource(r, rm=None):
    """'auto' -> the USB-connected Keysight scope; a bare IP -> TCPIP resource."""
    r = r.strip().strip('"')
    if r.lower() == "auto":
        found = find_usb_scope(rm or get_rm())
        if not found:
            sys.exit("No Keysight/Agilent scope found on USB. Check: scope powered on, cable in the "
                     "square USB port on the BACK of the scope, Keysight IO Libraries Suite installed, "
                     "and the scope visible in Keysight Connection Expert.")
        print("Found scope:", found)
        return found
    if "::" not in r:
        return f"TCPIP0::{r}::inst0::INSTR"
    return r


# ----------------------------------------------------------------------------
# real instrument
# ----------------------------------------------------------------------------
class DSO6000:
    def __init__(self, resource, timeout_s, backend=""):
        self.rm = get_rm(backend)
        self.inst = self.rm.open_resource(normalize_resource(resource, self.rm))
        self.inst.timeout = int(timeout_s * 1000)
        self.inst.read_termination = "\n"
        self.inst.write_termination = "\n"
        self.inst.chunk_size = 4 * 1024 * 1024
        self.idn = self.inst.query("*IDN?").strip()

    def w(self, cmd):
        self.inst.write(cmd)

    def q(self, cmd):
        return self.inst.query(cmd).strip()

    def check_errors(self):
        errs = []
        for _ in range(20):
            e = self.q(":SYSTem:ERRor?")
            if e.startswith("+0") or e.startswith("0"):
                break
            errs.append(e)
        return errs

    def setup(self, a):
        w = self.w
        w("*CLS")
        w(":STOP")
        # Only Ch1 + Ch3 on -> one channel per interleave pair -> 4 GSa/s
        w(":CHANnel2:DISPlay OFF")
        w(":CHANnel4:DISPlay OFF")
        w(":CHANnel1:DISPlay ON")
        w(":CHANnel3:DISPlay ON")
        if a.configure_inputs:
            for ch in (1, 3):
                w(f":CHANnel{ch}:IMPedance FIFTy")   # AQRH TTL out is specified into 50 ohm
                w(f":CHANnel{ch}:COUPling DC")
                w(f":CHANnel{ch}:BWLimit OFF")
                w(f":CHANnel{ch}:SCALe {a.vscale}")
                w(f":CHANnel{ch}:OFFSet {a.voffset}")
        # Trigger: Ch3 rising edge, NORMAL sweep (AUTO would give untriggered junk)
        w(":TRIGger:MODE EDGE")
        w(":TRIGger:EDGE:SOURce CHANnel3")
        w(":TRIGger:EDGE:SLOPe POSitive")
        w(f":TRIGger:EDGE:LEVel {a.trig_level}")
        w(":TRIGger:SWEep NORMal")
        # Real-time, no averaging / hi-res
        w(":ACQuire:MODE RTIMe")
        w(":ACQuire:TYPE NORMal")
        # Window = points / 4 GSa/s, trigger at the pre-trigger fraction
        window = a.points / TARGET_SRATE
        w(":TIMebase:MODE MAIN")
        w(":TIMebase:REFerence CENTer")
        w(f":TIMebase:RANGe {window:.6e}")
        w(f":TIMebase:POSition {(0.5 - a.pretrig) * window:.6e}")
        # Waveform transfer: 8-bit unsigned raw record
        w(":WAVeform:FORMat BYTE")
        w(":WAVeform:UNSigned ON")
        w(":WAVeform:POINts:MODE RAW")
        w(f":WAVeform:POINts {a.points}")
        errs = self.check_errors()
        if errs:
            print("Scope reported during setup:", *errs, sep="\n  ")

    def acquire(self, channels=(1, 3)):
        # :DIGitize arms, waits for the trigger, completes, and stops.
        self.inst.query(":DIGitize CHANnel1,CHANnel3;*OPC?")
        out = {}
        for ch in channels:
            self.w(f":WAVeform:SOURce CHANnel{ch}")
            pre = parse_preamble(self.q(":WAVeform:PREamble?"))
            data = self.inst.query_binary_values(
                ":WAVeform:DATA?", datatype="B", container=np.array,
                header_fmt="ieee", expect_termination=True)
            out[ch] = (data.astype(np.uint8), pre)
        return out

    def sample_rate(self):
        return float(self.q(":ACQuire:SRATe?"))

    def set_points(self, p):
        self.w(f":WAVeform:POINts {p}")

    def recover(self):
        try:
            self.inst.clear()
        except Exception:
            pass

    def close(self):
        try:
            self.w(":RUN")
            self.inst.close()
        except Exception:
            pass


# ----------------------------------------------------------------------------
# simulated instrument (for testing the pipeline without hardware)
# ----------------------------------------------------------------------------
class FakeScope:
    idn = "SIMULATED,DSO6104A,0,0"

    def __init__(self, a):
        self.a = a
        self.rng = np.random.default_rng(1)
        self.n = a.points
        self.delay = 14.3e-9       # true coincidence delay (Ch1 after Ch3)
        self.jitter = 0.45e-9      # combined detector jitter (rms)
        self.herald_eff = 0.12     # P(signal photon detected | idler detected)
        self.ch1_rate = 150e3

    def setup(self, a):
        pass

    def sample_rate(self):
        return TARGET_SRATE

    def set_points(self, p):
        self.n = p

    def recover(self):
        pass

    def close(self):
        pass

    def _trace(self, times, pre):
        t = to_time(self.n, pre)
        v = np.zeros(self.n, dtype=np.float32) + self.rng.normal(0, 0.02, self.n)
        for t0 in times:      # ~10 ns, 2.5 V pulse with ~1 ns edges
            with np.errstate(over="ignore"):
                v += 2.5 * (1 / (1 + np.exp(-(t - t0) / 0.25e-9))) * (1 / (1 + np.exp((t - t0 - 10e-9) / 0.4e-9)))
        codes = np.clip(np.round((v - pre["yorig"]) / pre["yinc"] + pre["yref"]), 0, 255)
        return codes.astype(np.uint8)

    def acquire(self, channels=(1, 3)):
        time.sleep(0.002)
        dt = 1 / TARGET_SRATE
        W = self.n * dt
        x0 = -self.a.pretrig * W + self.rng.uniform(0, dt)
        pre = dict(format=0, type=0, points=self.n, count=1, xinc=dt, xorig=x0,
                   xref=0, yinc=4.0 / 250, yorig=self.a.voffset, yref=128)
        k = self.rng.poisson(self.ch1_rate * W)
        t1 = list(self.rng.uniform(x0, x0 + W, k))
        if self.rng.random() < self.herald_eff:
            t1.append(self.delay + self.rng.normal(0, self.jitter))
        return {1: (self._trace(t1, pre), pre), 3: (self._trace([0.0], pre), pre)}


# ----------------------------------------------------------------------------
# saving + analysis worker (runs beside the VISA loop)
# ----------------------------------------------------------------------------
class Writer(threading.Thread):
    def __init__(self, a, events_path, start_index):
        super().__init__(daemon=True)
        self.a = a
        self.q = queue.Queue(maxsize=64)
        self.events_fh = open(events_path, "a", newline="")
        self.events = csv.writer(self.events_fh)
        if start_index == 0:
            self.events.writerow(["capture", "pc_time", "ch3_trigger_t_s",
                                  "n_ch3_edges", "n_ch1_edges", "ch1_minus_ch3_ns"])
        self.n_done = 0
        self.ch1_edges_total = 0
        self.error = None

    def run(self):
        while True:
            item = self.q.get()
            if item is None:
                break
            try:
                self.handle(*item)
            except Exception as e:          # keep the run alive; report
                self.error = e
                print(f"\n[writer] capture {item[0]}: {e!r}")
            self.q.task_done()
        self.events_fh.close()

    def handle(self, idx, pc_time, wf):
        a = self.a
        c1, p1 = wf[1]
        c3, p3 = wf[3]

        if a.format != "none":
            sub = os.path.join(a.out, "waveforms", f"{idx // 1000:05d}")
            os.makedirs(sub, exist_ok=True)
            base = os.path.join(sub, f"cap_{idx:06d}")
            if a.format == "npz":
                np.savez_compressed(base + ".npz", ch1=c1, ch3=c3,
                                    pre1=pre_to_array(p1), pre3=pre_to_array(p3),
                                    pc_time=pc_time)
            elif a.format == "bin":
                with open(base + ".bin", "wb") as f:
                    f.write(pre_to_array(p1).tobytes()); f.write(c1.tobytes())
                    f.write(pre_to_array(p3).tobytes()); f.write(c3.tobytes())
            elif a.format == "csv":
                t = to_time(len(c1), p1)
                np.savetxt(base + ".csv",
                           np.column_stack([t, to_volts(c1, p1), to_volts(c3, p3)]),
                           delimiter=",", fmt=["%.5e", "%.4f", "%.4f"],
                           header="time_s,ch1_V,ch3_V", comments="")

        e1 = rising_edges(c1, p1, a.threshold)
        e3 = rising_edges(c3, p3, a.threshold)
        if e3.size:
            t_trig = e3[np.argmin(np.abs(e3))]        # Ch3 edge nearest t=0 is the trigger
            dts = (e1 - t_trig) * 1e9
            dts_s = " ".join(f"{d:.4f}" for d in dts)
        else:
            t_trig, dts_s = float("nan"), ""
        self.events.writerow([idx, f"{pc_time:.6f}", f"{t_trig:.4e}", e3.size, e1.size, dts_s])
        if idx % 200 == 0:
            self.events_fh.flush()
        self.n_done += 1
        self.ch1_edges_total += e1.size


# ----------------------------------------------------------------------------
# analysis
# ----------------------------------------------------------------------------
def analyze(out_dir, bin_ns, coinc_ns, show=False):
    path = os.path.join(out_dir, "events.csv")
    dts, n_caps, n_bad = [], 0, 0
    with open(path, newline="") as f:
        r = csv.reader(f)
        next(r)
        for row in r:
            n_caps += 1
            if row[3] == "0":
                n_bad += 1
                continue
            if row[5]:
                dts.append(np.array(row[5].split(), dtype=float))
    if n_caps == 0:
        print("No captures in events.csv")
        return
    dt = np.concatenate(dts) if dts else np.empty(0)
    lo, hi = (dt.min(), dt.max()) if dt.size else (-1, 1)
    edges = np.arange(np.floor(lo / bin_ns) * bin_ns, hi + 2 * bin_ns, bin_ns)
    h, edges = np.histogram(dt, bins=edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    np.savetxt(os.path.join(out_dir, "dt_histogram.csv"),
               np.column_stack([centers, h]), delimiter=",",
               fmt=["%.4f", "%d"], header="dt_ns,counts", comments="")

    # Look for the peak only near zero (cable/fiber delays are a few ns, not microseconds),
    # using a sliding coincidence window, and test it against the random (accidental) level.
    from math import exp, factorial
    n_trig = n_caps - n_bad
    span = (dt.max() - dt.min()) if dt.size > 1 else 1.0
    lam = dt.size / max(span, 1.0)                      # random counts per ns of delay
    near = np.sort(dt[np.abs(dt) <= PEAK_SEARCH_NS])
    if near.size:
        j = np.searchsorted(near, near + coinc_ns)
        c = j - np.arange(near.size)
        k = int(c.argmax())
        peak_t = float(np.median(near[k:j[k]]))
        n_c = int(c[k])
    else:
        peak_t, n_c = 0.0, 0
    acc_in_win = lam * coinc_ns
    p_local = 1 - sum(exp(-acc_in_win) * acc_in_win ** i / factorial(i) for i in range(n_c)) if n_c else 1.0
    p_global = min(1.0, p_local * (2 * PEAK_SEARCH_NS) / coinc_ns)
    significant = p_global < 1e-3 and n_c >= 5
    acc_per_bin = lam * bin_ns
    print(f"\nCaptures: {n_caps}  (no Ch3 edge found in {n_bad})")
    print(f"Ch1 pulses in windows: {dt.size}  (random level {lam:.3f} counts per ns of delay)")
    print(f"Best {coinc_ns:g} ns window within +/-{PEAK_SEARCH_NS:g} ns: {n_c} counts at dt = {peak_t:+.2f} ns "
          f"(random expectation {acc_in_win:.2f}; chance of a cluster this big anywhere nearby ~{p_global:.2g})")
    if not significant:
        print("RESULT: NO significant coincidence peak - counts near zero are consistent with random arrivals.")
    else:
        print("RESULT: SIGNIFICANT coincidence peak found.")
    if significant and n_trig:
        print(f"Heralding ratio (true coincidences / triggers): "
              f"{(n_c - acc_in_win) / n_trig:.4f}")
    if significant and acc_in_win > 0:
        print(f"Coincidence-to-accidental ratio: {(n_c - acc_in_win) / acc_in_win:.1f}")

    # Gaussian fit to the peak (+ flat background): centre, sigma, FWHM
    fit = None
    m = np.abs(centers - peak_t) < max(8 * coinc_ns, 10)
    if significant and h[m].sum() >= 5:
        try:
            from scipy.optimize import curve_fit
            g = lambda x, A, mu, s, B: A * np.exp(-0.5 * ((x - mu) / s) ** 2) + B
            p0 = [h[m].max(), peak_t, max(coinc_ns / 4, 0.3), acc_per_bin]
            fit, cov = curve_fit(g, centers[m], h[m], p0=p0,
                                 sigma=np.sqrt(np.maximum(h[m], 1)), maxfev=20000)
            err = np.sqrt(np.diag(cov))
            print(f"Gaussian fit: centre = {fit[1]:+.3f} +/- {err[1]:.3f} ns, "
                  f"sigma = {abs(fit[2]):.3f} ns, FWHM = {2.3548 * abs(fit[2]):.3f} ns")
        except Exception as e:
            print(f"(Gaussian fit skipped: {e})")
            fit = None
    else:
        print("No Gaussian fit (no significant peak).")

    try:
        import matplotlib
        if not show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(12, 4))
        ax[0].step(centers, h, where="mid", lw=0.7)
        ax[0].set(xlabel="t(Ch1) - t(Ch3 trigger)  [ns]", ylabel=f"counts / {bin_ns} ns bin",
                  title="Full window")
        m = np.abs(centers) < PEAK_SEARCH_NS
        ax[1].axhline(acc_per_bin, color="r", ls="--", label="random level")
        ax[1].step(centers[m], h[m], where="mid")
        ax[1].axvspan(peak_t - coinc_ns / 2, peak_t + coinc_ns / 2, alpha=0.15)
        if fit is not None:
            xf = np.linspace(centers[m][0], centers[m][-1], 400)
            ax[1].plot(xf, fit[0] * np.exp(-0.5 * ((xf - fit[1]) / fit[2]) ** 2) + fit[3],
                       "r-", lw=1.2, label=f"Gaussian, FWHM {2.3548 * abs(fit[2]):.2f} ns")
            ax[1].legend()
        ax[1].set(xlabel="dt [ns]", title=("Peak found" if significant else "No significant peak") + f" (+/-{PEAK_SEARCH_NS:g} ns, {n_caps} triggers)")
        ax[1].legend()
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "dt_histogram.png"), dpi=150)
        print(f"Saved {os.path.join(out_dir, 'dt_histogram.png')}")
        if show:
            plt.show()
    except ImportError:
        print("(matplotlib not installed; skipped plot)")


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true", help="list VISA resources and exit")
    ap.add_argument("--resource", help='"auto" (find the USB scope), a VISA address like "USB0::0x0957::...::INSTR", or an IP address')
    ap.add_argument("--backend", default="", help='VISA backend: "" = Keysight/NI VISA, "@py" = pyvisa-py')
    ap.add_argument("--simulate", action="store_true", help="use a fake scope (no hardware)")
    ap.add_argument("--captures", type=int, default=100000)
    ap.add_argument("--points", type=int, default=20000, choices=VALID_POINTS,
                    help="points per channel per capture (window = points x 0.25 ns)")
    ap.add_argument("--pretrig", type=float, default=0.5,
                    help="fraction of the window before the trigger (0.5 = trigger centered)")
    ap.add_argument("--format", default="npz", choices=["npz", "bin", "csv", "none"],
                    help="per-capture waveform file format (none = edge times only)")
    ap.add_argument("--out", default="spdc_run")
    ap.add_argument("--resume", action="store_true", help="continue an interrupted run in --out")
    ap.add_argument("--threshold", type=float, default=1.0, help="edge threshold for analysis [V]")
    ap.add_argument("--trig-level", type=float, default=1.0)
    ap.add_argument("--configure-inputs", action="store_true",
                    help="also set Ch1/Ch3 to 50 ohm, DC, --vscale, --voffset")
    ap.add_argument("--vscale", type=float, default=0.5, help="V/div when --configure-inputs")
    ap.add_argument("--voffset", type=float, default=1.5, help="offset [V] when --configure-inputs")
    ap.add_argument("--timeout", type=float, default=10.0, help="VISA timeout per trigger [s]")
    ap.add_argument("--allow-lower-rate", action="store_true",
                    help="continue even if the scope is not at 4 GSa/s")
    ap.add_argument("--analyze-only", action="store_true")
    ap.add_argument("--bin-ns", type=float, default=0.25)
    ap.add_argument("--coinc-ns", type=float, default=3.0, help="coincidence window width [ns]")
    ap.add_argument("--show", action="store_true", help="show the histogram window at the end")
    a = ap.parse_args()

    if a.list:
        rm = get_rm(a.backend)
        found = [r for r in rm.list_resources() if not r.startswith("ASRL")]
        print("\n".join(found) if found else
              "No USB/GPIB instruments found. (An Ethernet scope won't be listed: use its IP address.)")
        return

    if a.analyze_only:
        analyze(a.out, a.bin_ns, a.coinc_ns, a.show)
        return

    if not a.simulate and not a.resource:
        ap.error("give --resource (find it with --list) or use --simulate")

    os.makedirs(a.out, exist_ok=True)
    events_path = os.path.join(a.out, "events.csv")
    start = 0
    if os.path.exists(events_path):
        if not a.resume:
            sys.exit(f"{events_path} exists. Use --resume to continue it or pick a new --out.")
        with open(events_path) as f:
            start = max(sum(1 for _ in f) - 1, 0)
        print(f"Resuming at capture {start}")

    # disk-space estimate
    per_cap = 2 * a.points * (1 if a.format in ("npz", "bin") else 30 if a.format == "csv" else 0)
    total_gb = per_cap * (a.captures - start) / 1e9
    print(f"Window: {a.points / TARGET_SRATE * 1e6:.3f} us  ({a.points} pts/ch at 4 GSa/s)")
    if a.format != "none":
        note = " (upper bound; npz compression usually cuts this a lot)" if a.format == "npz" else ""
        print(f"Waveform storage: ~{total_gb:.1f} GB{note}")

    scope = FakeScope(a) if a.simulate else DSO6000(a.resource, a.timeout, a.backend)
    print("Connected:", scope.idn)
    scope.setup(a)

    # --- verification capture ---------------------------------------------
    print("Test capture (waiting for a Ch3 trigger)...")
    wf = scope.acquire()
    p = wf[1][1]
    srate = scope.sample_rate()
    print(f"  scope sample rate: {srate / 1e9:.2f} GSa/s, xinc = {p['xinc'] * 1e12:.1f} ps, "
          f"points returned = {len(wf[1][0])}")
    if abs(p["xinc"] - 1 / TARGET_SRATE) > 1e-13 and not a.allow_lower_rate:
        scope.close()
        sys.exit("Not at 4 GSa/s (0.25 ns/sample). Check that Ch2 and Ch4 are OFF, the acquisition "
                 "mode is Normal/Real-time, and try a different --points. "
                 "Use --allow-lower-rate to run anyway.")
    if len(wf[1][0]) != a.points:
        print(f"  NOTE: scope returned {len(wf[1][0])} points instead of {a.points}; "
              "files will contain what the scope returns.")

    writer = Writer(a, events_path, start)
    writer.start()

    t_start = time.time()
    last_print = 0.0
    timeouts = 0
    consecutive = 0
    idx = start
    try:
        while idx < a.captures:
            try:
                wf = scope.acquire()
            except Exception as e:
                timeouts += 1
                consecutive += 1
                print(f"\n[visa] {type(e).__name__}: {e} (retry {consecutive}; total {timeouts})")
                scope.recover()
                if consecutive in (10, 20) and not a.simulate:
                    print("[visa] trying to reopen the USB connection...")
                    try:
                        scope.close()
                        time.sleep(3)
                        scope = DSO6000(a.resource, a.timeout, a.backend)
                        scope.setup(a)
                        print("[visa] reconnected:", scope.idn)
                    except Exception as e2:
                        print(f"[visa] reconnect failed: {e2}")
                if consecutive >= 30:
                    print("\n[visa] Connection lost (30 errors in a row). Stopping and saving what was captured.")
                    print("        Unplug/replug the USB cable (or power-cycle the scope), then rerun with --resume.")
                    break
                time.sleep(1)
                continue
            consecutive = 0
            writer.q.put((idx, time.time(), wf))
            idx += 1
            now = time.time()
            if now - last_print > 2 or idx == a.captures:
                last_print = now
                done = idx - start
                rate = done / (now - t_start)
                eta = (a.captures - idx) / rate if rate else 0
                mean_ch1 = writer.ch1_edges_total / max(writer.n_done, 1)
                print(f"\r{idx}/{a.captures}  {rate:6.1f} cap/s  ETA {eta / 3600:5.2f} h  "
                      f"Ch1 pulses/capture {mean_ch1:5.2f}  queue {writer.q.qsize():2d}",
                      end="", flush=True)
    except KeyboardInterrupt:
        print("\nStopped by user; finishing writes (rerun with --resume to continue).")
    finally:
        writer.q.put(None)
        writer.join()
        scope.close()

    print(f"\nDone: {idx - start} captures in {(time.time() - t_start) / 60:.1f} min")
    analyze(a.out, a.bin_ns, a.coinc_ns, a.show)


if __name__ == "__main__":
    main()
