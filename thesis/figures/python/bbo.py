"""BBO phase-matching model shared by the figures and the text numbers.

Refractive indices: Kato (1986) Sellmeier equations, lambda in micrometres.
All angles in degrees at the interface; internally radians.
"""
import math

THETA_CUT = 29.2          # crystal cut angle (deg), Newlight BTC5100-SHG800(I)-P


def n_o(lam_um):
    L = lam_um ** 2
    return math.sqrt(2.7359 + 0.01878 / (L - 0.01822) - 0.01354 * L)


def n_e(lam_um):
    L = lam_um ** 2
    return math.sqrt(2.3753 + 0.01224 / (L - 0.01667) - 0.01516 * L)


def n_pump(lam_um, theta_rad):
    """Index seen by the extraordinary pump travelling at angle theta to the optic axis."""
    return 1.0 / math.sqrt(math.cos(theta_rad) ** 2 / n_o(lam_um) ** 2 + math.sin(theta_rad) ** 2 / n_e(lam_um) ** 2)


def cone_full_angle(lam_p_nm, tilt_deg=0.0, theta_cut=THETA_CUT):
    """External full opening angle (deg) of the degenerate cone, measured in the tilt plane.
    Returns None if no phase matching (cone has closed)."""
    lp = lam_p_nm / 1000.0
    ls = 2 * lp
    a = math.radians(tilt_deg)
    beta = a / 1.66
    for _ in range(40):                         # refraction of the pump at the entrance face
        beta = math.asin(math.sin(a) / n_pump(lp, math.radians(theta_cut) + beta))
    theta = math.radians(theta_cut) + beta
    c = n_pump(lp, theta) / n_o(ls)            # cos(psi): ratio of pump index to pair index
    if c > 1:
        return None
    psi = math.acos(c)
    up = math.degrees(math.asin(n_o(ls) * math.sin(beta + psi))) - tilt_deg
    dn = math.degrees(math.asin(n_o(ls) * math.sin(beta - psi))) - tilt_deg
    return up - dn


def joint_band(lam_p_nm, lo=805.0, hi=815.0, n=20001):
    """Width (nm) of the signal band for which BOTH photons of a pair fall inside a flat-top
    filter passband [lo, hi]; energy conservation gives lambda_i = 1/(1/lambda_p - 1/lambda_s)."""
    import numpy as np
    ls = np.linspace(lo, hi, n)
    li = 1 / (1 / lam_p_nm - 1 / ls)
    ok = (li >= lo) & (li <= hi)
    return float(ls[ok].max() - ls[ok].min()) if ok.any() else 0.0
