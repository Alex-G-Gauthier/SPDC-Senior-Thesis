import numpy as np, json, os
from math import sqrt
SRC = {"A_before": [("cache", "A2_run10k"), ("cache", "A3_run30min")],
       "A_realigned": [("cache", "A4_run30min_realigned")],
       "B_on": [("cache", "B_trial1"), ("cache", "B_trial2"), ("cache", "B_trial3"), ("cache", "B_trial4")],
       "B_off": [("cache", "B_off1"), ("cache", "B_off2"), ("cache", "B_off3")],
       "B_nocrystal": [("cache", "B_nocrystal")], "B_Tsplit": [("cache", "B_Tsplit")]}
def load(lst):
    P = []; nf = 0; a1 = a3 = None; noise = []
    for d, n in lst:
        z = np.load(f"{d}/{n}.npz"); p = z["pulses"]
        if p.size: p = p.copy(); p[:, 0] += nf * 0 + (1e6 * len(P))  # unique file ids per source
        P.append(p); k = int(z["n_files"]); nf += k
        a1 = z["avg1"] * k if a1 is None else a1 + z["avg1"] * k
        a3 = z["avg3"] * k if a3 is None else a3 + z["avg3"] * k
        noise.append(z["noise"])
    return np.vstack(P), nf, a1 / nf, a3 / nf, np.vstack(noise)
R = {}
for g, lst in SRC.items():
    if not all(os.path.exists(f"{d}/{n}.npz") for d, n in lst): continue
    P, nf, a1, a3, noise = load(lst)
    fid, ch, t, amp, wid, hi = P.T
    out = {"files": nf}
    for c in (1, 3):
        m = ch == c
        big = m & (hi == 1); small = m & (hi == 0)
        # small crossings that follow a big pulse on the same channel within 40 ns = ringing/reflection
        ring = np.zeros(m.size, bool)
        bt = {}
        for f_, tt in zip(fid[big], t[big]): bt.setdefault(f_, []).append(tt)
        for i in np.flatnonzero(small):
            for tb in bt.get(fid[i], []):
                if 0 < t[i] - tb < 40: ring[i] = True; break
        isolated_small = small & ~ring
        out[f"ch{c}"] = dict(n_big=int(big.sum()), n_ringing=int(ring.sum()), n_small_isolated=int(isolated_small.sum()),
            amp_median=float(np.median(amp[big])) if big.any() else None,
            amp_p5_p95=[float(np.percentile(amp[big], 5)), float(np.percentile(amp[big], 95))] if big.any() else None,
            width_median_ns=float(np.median(wid[big])) if big.any() else None,
            ring_amp_median=float(np.median(amp[ring])) if ring.any() else None,
            ring_delay_median_ns=None)
        if c == 3:
            # Ch3 singles from pulses BEFORE the trigger (cannot be afterpulses of it); window -2490..-30 ns
            # Pre-trigger region is depleted (scope triggers on the first Ch3 edge after arming),
            # so singles are taken from 1.0-2.49 us AFTER the trigger, clear of afterpulses.
            late = big & (t > 1000) & (t < 2490)
            r3 = late.sum() / (nf * 1490e-9)
            dens = late.sum() / 1490.0                       # pulses per ns (summed over files)
            early = big & (t > 25) & (t < 1000)
            ap_excess = early.sum() - dens * 975.0
            out["ch3"] = out.get("ch3", {})
            out["ch3"].update(rate_cps=float(r3), rate_err=float(sqrt(max(late.sum(), 1)) / (nf * 1490e-9)),
                              afterpulse_prob_25_1000ns=float(ap_excess / nf),
                              afterpulse_err=float(sqrt(early.sum() + (975/1490)**2 * late.sum()) / nf))
            h_post, e_post = np.histogram(t[big & (t > 0)], np.concatenate([np.arange(0, 100, 10), np.arange(100, 1000, 100), np.arange(1000, 2491, 249)]))
            out["ch3"]["post_hist"] = dict(edges=e_post.tolist(), counts=h_post.tolist(), baseline_per_ns=float(dens))
            pre = big & (t > -2490) & (t < -30); post = big & (t > 30) & (t < 2490)
            Tw = 2460e-9
            r_pre = pre.sum() / (nf * Tw); r_post = post.sum() / (nf * Tw)
            out["ch3"].update(rate_pre_cps=float(r_pre), rate_pre_err=float(sqrt(max(pre.sum(), 1)) / (nf * Tw)),
                              rate_post_cps=float(r_post), afterpulse_prob=float((post.sum() - pre.sum()) / nf),
                              afterpulse_err=float(sqrt(post.sum() + pre.sum()) / nf),
                              n_pre=int(pre.sum()), n_post=int(post.sum()))
            # where do the post-trigger excess pulses sit?
            hpost, e = np.histogram(t[post], [30, 100, 300, 1000, 2490]); hpre, _ = np.histogram(-t[pre], [30, 100, 300, 1000, 2490])
            out["ch3"]["post_vs_pre_bins_ns"] = dict(edges=e.tolist(), post=hpost.tolist(), pre=hpre.tolist())
            rd = []
            for i in np.flatnonzero(ring):
                rd += [t[i] - tb for tb in bt.get(fid[i], []) if 0 < t[i] - tb < 40]
            out["ch3"]["ring_delay_median_ns"] = float(np.median(rd)) if rd else None
            out["ch3"]["ring_fraction_of_big"] = float(ring.sum() / max(big.sum(), 1))
        else:
            out["ch1"]["rate_cps"] = float(big.sum() / (nf * 4980e-9))
            out["ch1"]["ring_fraction_of_big"] = float(ring.sum() / max(big.sum(), 1))
    # averaged trigger-aligned waveforms: Ch3 pulse shape and Ch1 crosstalk near t=0
    tns = (np.arange(a3.size) - 0) * 0.25 - 2500
    base3 = np.median(a3[:4000]); base1 = np.median(a1[:4000])
    y3 = a3 - base3; i0 = int(np.argmax(y3)); A3 = float(y3[i0])
    half = np.flatnonzero(y3 > A3 / 2); fwhm = (half[-1] - half[0] + 1) * 0.25 if half.size else None
    r10 = np.flatnonzero(y3[:i0] < 0.1 * A3); r90 = np.flatnonzero(y3[:i0] < 0.9 * A3)
    rise = (r90[-1] - r10[-1]) * 0.25 if r10.size and r90.size else None
    y1 = a1 - base1; win = (tns > -5) & (tns < 40)
    j = np.argmax(np.abs(y1[win])); xt_amp = float(y1[win][j]); xt_t = float(tns[win][j])
    # crosstalk noise floor: std of averaged Ch1 far from trigger
    xt_floor = float(np.std(y1[(tns < -500)]))
    out["avg"] = dict(ch3_peak_V=A3, ch3_fwhm_ns=fwhm, ch3_rise_10_90_ns=rise, ch3_peak_time_ns=float(tns[i0]),
                      ch1_crosstalk_peak_V=xt_amp, ch1_crosstalk_time_ns=xt_t, ch1_avg_noise_V=xt_floor,
                      crosstalk_dB=float(20 * np.log10(abs(xt_amp) / A3)) if A3 > 0 else None,
                      noise_rms_ch1_mV=float(np.median(noise[:, 0]) * 1e3), noise_rms_ch3_mV=float(np.median(noise[:, 1]) * 1e3))
    np.savez(f"cache_sample/avg_{g}.npz", t=tns, a1=y1, a3=y3)
    R[g] = out
json.dump(R, open("results_wave.json", "w"), indent=1, default=float)
print(json.dumps(R, indent=1, default=float))
